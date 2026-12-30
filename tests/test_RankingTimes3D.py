"""Probabilities written by the ranking of a 3D schedule.

``RankingTimes`` recomputes the GW and galaxy probabilities inside the field
of view of every pointing of a schedule. ``GetSchedule`` gives it the galaxies
returned by the scheduler, which only contain the galaxies above
``minimumProbCutForCatalogue``, while the scheduler normalises the galaxy
probability with the sum over the whole catalogue. The ranking used the sum
over the galaxies it was given instead, so its ``Pgal`` was larger than the
one of the pointing file, by a factor 1.8 for the inputs below.

All tests are network-free.
"""

import copy
from collections import namedtuple

import astropy.units as u
import numpy as np
import pytest
import synthetic_cases as sc
from astropy.coordinates import SkyCoord
from astropy.io import ascii

from tilepy.include.PointingTools import LoadGalaxies
from tilepy.include.RankingObservationTimes import RankingTimes
from tilepy.include.TilingDetermination import PGalinFoV

# Both probabilities are rounded to 4 decimals in the two files
PROB_TOL = 1.5e-4

Schedule = namedtuple("Schedule", "obspar skymap pointings galaxies pointing_file")


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return sc.Inputs(tmp_path_factory.mktemp("synthetic"))


def make_schedule(inputs, out_dir, mangrove=False):
    """Schedule a few pointings, as ``GetSchedule`` does for a 3D sky map."""
    # A strong cut: the galaxies kept hold about half of the probability
    cfg = inputs.config(
        algorithm="3D", minProbcut=0.01, minimumProbCutForCatalogue=0.3, maxRuns=3
    )
    obspar = sc.make_obspar(cfg, inputs.map3d, out_dir, inputs.galaxies)
    obspar.mangrove = mangrove
    skymap = sc._skymap(obspar)
    pointings, galaxies = PGalinFoV(
        skymap, "SYNTH3D", str(inputs.galaxies), obspar, str(out_dir)
    )
    pointing_file = out_dir / "SuggestedPointings_GalProbOptimisation.txt"
    ascii.write(pointings, pointing_file, overwrite=True, fast_writer=False)
    return Schedule(obspar, skymap, pointings, galaxies, pointing_file)


@pytest.fixture(scope="module")
def schedule(inputs, tmp_path_factory):
    return make_schedule(inputs, tmp_path_factory.mktemp("schedule"))


def rank(schedule, out_dir, galaxies=None, obspar=None):
    RankingTimes(
        schedule.obspar if obspar is None else obspar,
        schedule.skymap,
        schedule.galaxies if galaxies is None else galaxies,
        str(out_dir),
        str(schedule.pointing_file),
    )
    return ascii.read(out_dir / "RankingObservationTimes_Complete.txt")


def assert_same_probabilities(schedule, ranked):
    """
    The ranking and the scheduler agree on the pointings that do not overlap
    an earlier one: the scheduler does not count again the pixels and the
    galaxies of the previous pointings, the ranking counts the whole field.
    """
    pointings = schedule.pointings
    coords = SkyCoord(pointings["RA[deg]"], pointings["DEC[deg]"], unit="deg")
    overlap = 2 * schedule.obspar.FOV * u.deg
    compared = 0
    for i in range(len(pointings)):
        if i and coords[i].separation(coords[:i]).min() < overlap:
            continue
        assert ranked["Pgal"][i] == pytest.approx(pointings["Pgal"][i], abs=PROB_TOL)
        assert ranked["Pgw"][i] == pytest.approx(pointings["PGW"][i], abs=PROB_TOL)
        compared += 1
    assert compared >= 2


def test_ranking_pgal_is_the_one_of_the_schedule(inputs, schedule, tmp_path):
    # The galaxies of the scheduler are a small part of the catalogue
    catalogue = schedule.skymap.computeGalaxyProbability(
        LoadGalaxies(str(inputs.galaxies))
    )
    assert len(schedule.galaxies) < 0.1 * len(catalogue)
    assert schedule.galaxies["dp_dV"].sum() < 0.6 * catalogue["dp_dV"].sum()

    ranked = rank(schedule, tmp_path)

    assert len(ranked) == len(schedule.pointings) == 3
    assert np.all(ranked["Pgal"] > 0)
    assert_same_probabilities(schedule, ranked)


def test_ranking_keeps_the_galaxy_weights_of_the_schedule(inputs, tmp_path):
    # Galaxies weighted by their stellar mass
    schedule = make_schedule(inputs, tmp_path, mangrove=True)
    galaxies = schedule.galaxies
    weighted = np.array(galaxies["dp_dV"])
    unweighted = schedule.skymap.computeGalaxyProbability(galaxies.copy())["dp_dV"]
    assert np.any(weighted > unweighted)
    assert np.any(weighted < unweighted)
    assert weighted.sum() == pytest.approx(unweighted.sum())
    assert np.all(np.diff(weighted) <= 0)

    ranked = rank(schedule, tmp_path)

    assert_same_probabilities(schedule, ranked)
    # The catalogue of the caller is left as it was
    assert np.array_equal(np.array(galaxies["dp_dV"]), weighted)


def test_ranking_of_a_catalogue_without_probabilities(inputs, schedule, tmp_path):
    # The whole catalogue, as it is read from the file
    ranked = rank(schedule, tmp_path, galaxies=LoadGalaxies(str(inputs.galaxies)))

    # The probabilities are computed and the cut is applied, as in the scheduler
    assert_same_probabilities(schedule, ranked)


def test_ranking_without_the_catalogue_file(inputs, schedule, tmp_path, caplog):
    # The file of the catalogue is not available: the probabilities are
    # normalised with the galaxies given, here the whole catalogue
    catalogue = schedule.skymap.computeGalaxyProbability(
        LoadGalaxies(str(inputs.galaxies))
    )
    obspar = copy.copy(schedule.obspar)
    obspar.galcatName = "missing.h5"
    with caplog.at_level("WARNING"):
        ranked = rank(schedule, tmp_path, galaxies=catalogue, obspar=obspar)

    assert "missing.h5" in caplog.text
    coords = SkyCoord(catalogue["RAJ2000"], catalogue["DEJ2000"], unit="deg")
    centres = SkyCoord(
        schedule.pointings["RA[deg]"], schedule.pointings["DEC[deg]"], unit="deg"
    )
    for centre, pgal in zip(centres, ranked["Pgal"]):
        in_fov = coords.separation(centre) <= obspar.FOV * u.deg
        expected = catalogue["dp_dV"][in_fov].sum() / catalogue["dp_dV"].sum()
        assert pgal == pytest.approx(expected, abs=PROB_TOL)


def test_schedule_gives_its_normalisation_to_the_ranking(
    inputs, schedule, tmp_path, caplog
):
    catalogue = schedule.skymap.computeGalaxyProbability(
        LoadGalaxies(str(inputs.galaxies))
    )
    assert schedule.galaxies.meta["sum_dP_dV"] == pytest.approx(
        catalogue["dp_dV"].sum(), rel=1e-12
    )

    # The file of the catalogue is not read again: it can be missing
    obspar = copy.copy(schedule.obspar)
    obspar.galcatName = "missing.h5"
    with caplog.at_level("WARNING"):
        ranked = rank(schedule, tmp_path, obspar=obspar)

    assert "missing.h5" not in caplog.text
    assert_same_probabilities(schedule, ranked)


def test_ranking_reads_the_catalogue_without_the_normalisation(schedule, tmp_path):
    # Galaxies with probabilities from elsewhere than the schedulers
    galaxies = schedule.galaxies.copy()
    del galaxies.meta["sum_dP_dV"]

    for name in ("file", "meta"):
        (tmp_path / name).mkdir()
    ranked = rank(schedule, tmp_path / "file", galaxies=galaxies)
    expected = rank(schedule, tmp_path / "meta")

    assert_same_probabilities(schedule, ranked)
    assert list(ranked["Pgal"]) == list(expected["Pgal"])
