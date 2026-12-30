"""Regression checks for scheduler, ranking and map handling.

These cases use synthetic local inputs and exercise the public scheduling paths.
"""

import datetime as dt
import shutil
from unittest.mock import patch
from urllib.error import URLError

import healpy as hp
import numpy as np
import pytest
import synthetic_cases as sc
import tables
from astropy.coordinates import AltAz, SkyCoord
from astropy.io import ascii, fits
from test_MapReaderGaussian import make_obspar as gaussian_parameters
from test_MapReaderLocProb import image_header, localisation_image
from test_MapReaderLocProb import make_obspar as image_parameters

from tilepy.include.MapManagement.MapReader import (
    GaussianMapReader,
    HealpixMapReader,
    LocProbMapReader,
)
from tilepy.include.MaskingTools import FulfillsRequirementGreyObservations
from tilepy.include.ObservationScheduler import GetUniversalSchedule
from tilepy.include.PointingTools import LoadGalaxies, NextWindowTools, Tools


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return sc.Inputs(tmp_path_factory.mktemp("maps"))


def run_campaign(inputs, directory, dimension, sites):
    options = [
        sc.make_obspar(
            inputs.config(algorithm=dimension, **site),
            inputs.map3d if dimension == "3D" else inputs.map2d,
            directory,
            inputs.galaxies,
            sc.NOBS_TIME,
        )
        for site in sites
    ]
    args = (sc._skymap(options[0]), "TEST", sc.NOBS_TIME, None)
    if dimension == "3D":
        return sc.PGalinFoV_NObs(*args, str(inputs.galaxies), options, str(directory))[
            0
        ]
    return sc.PGWinFoV_NObs(*args, options, str(directory))[0]


@pytest.mark.parametrize("dimension", ["2D", "3D"])
def test_each_site_has_its_own_run_limit(inputs, tmp_path, dimension):
    sites = [{**sc.SITE_A, "maxRuns": 4}, {**sc.SITE_B, "maxRuns": 1}]
    table = run_campaign(inputs, tmp_path, dimension, sites)
    assert np.count_nonzero(table["ObsName"] == "SITE-A") == 4
    assert np.count_nonzero(table["ObsName"] == "SITE-B") == 1


@pytest.mark.parametrize("dimension", ["2D", "3D"])
def test_pointings_commit_coverage_in_time_order(inputs, tmp_path, dimension):
    sites = [
        {"name": name, "duration": minutes, "maxRuns": 3}
        for name, minutes in zip("ABC", [60, 30, 10])
    ]
    table = run_campaign(inputs, tmp_path, dimension, sites)
    times = list(table["Time[UTC]"])
    assert len(times) == 9
    assert times == sorted(times)
    assert list(table["ObsName"][:3]) == ["A", "B", "C"]


def test_integrated_scores_visible_centres_in_grey_time(inputs, tmp_path):
    cfg = inputs.config(
        algorithm="3D",
        useGreytime=True,
        minMoonSourceSeparation=30,
        maxMoonSourceSeparation=45,
        minProbcut=0.005,
        maxRuns=1,
    )
    obs = sc.make_obspar(cfg, inputs.map3d, tmp_path, inputs.galaxies, sc.GREY_TIME)
    table, cat = sc.PGalinFoV(
        sc._skymap(obs), "TEST", str(inputs.galaxies), obs, str(tmp_path)
    )
    # A concrete allowed field, checked independently of the 100-centre shortlist.
    coords = SkyCoord(cat["RAJ2000"], cat["DEJ2000"], unit="deg")
    centre = SkyCoord(225.02356545, 10.86213865, unit="deg")
    k = coords.separation(centre).argmin()
    assert FulfillsRequirementGreyObservations(sc.GREY_TIME, cat[[k]], obs)[0]
    assert (
        centre.transform_to(AltAz(obstime=sc.GREY_TIME, location=obs.location)).alt.deg
        > 90 - obs.maxZenith
    )
    score = cat["dp_dV"][coords.separation(centre).deg < obs.FOV].sum()
    full = sc._skymap(obs).computeGalaxyProbability(LoadGalaxies(str(inputs.galaxies)))
    assert score / full["dp_dV"].sum() > obs.minProbcut
    assert len(table) and str(table["Time[UTC]"][0]) == str(sc.GREY_TIME)
    chosen = SkyCoord(table["RA[deg]"], table["DEC[deg]"], unit="deg")
    assert FulfillsRequirementGreyObservations(
        sc.GREY_TIME, cat[[coords.separation(chosen).argmin()]], obs
    )[0]


def test_valid_start_between_minute_samples(inputs, tmp_path):
    obs = sc.make_obspar(inputs.config(lat=49.336, lon=0), inputs.map2d, tmp_path)
    request = dt.datetime(2024, 7, 5, 23, 58, 35, tzinfo=dt.UTC)
    valid = request + dt.timedelta(seconds=70)
    assert Tools.CheckWindow(valid, obs)
    first = NextWindowTools.NextObservationWindow(request, obs)
    assert first and first <= valid


@pytest.mark.parametrize("multi", [False, True])
def test_exposures_respect_veto_intervals(inputs, tmp_path, multi):
    veto = tmp_path / "veto.txt"
    start = sc.OBS_TIME + dt.timedelta(minutes=12)
    stop = sc.OBS_TIME + dt.timedelta(minutes=30)
    veto.write_text(f"{start},{stop}\n")
    sites = [
        sc.make_obspar(inputs.config(name=name, maxRuns=3), inputs.map2d, tmp_path)
        for name in ("A", "B")
    ]
    for site in sites:
        site.vetoWindowsFile = str(veto)
    sm = sc._skymap(sites[0])
    if multi:
        table = sc.PGWinFoV_NObs(sm, "TEST", sc.OBS_TIME, None, sites, str(tmp_path))[0]
    else:
        table = sc.PGWinFoV(sm, "TEST", sites[0], str(tmp_path))[0]
    times = [dt.datetime.fromisoformat(str(t)) for t in table["Time[UTC]"]]
    assert times[0] == sc.OBS_TIME and table["Duration"][0] == 12
    assert not any(start <= t < stop for t in times)
    for t, row in zip(times, table):
        assert t >= stop or t + dt.timedelta(minutes=float(row["Duration"])) <= start


@pytest.mark.parametrize("strategy", ["integrated", "targeted"])
def test_bad_distance_does_not_poison_all_weights(inputs, tmp_path, strategy):
    gal = tmp_path / "nan.h5"
    shutil.copyfile(inputs.galaxies, gal)
    with tables.open_file(str(gal), mode="a") as h5:
        h5.root.catalog.cols.d_L[0] = np.nan
    cfg = inputs.config(algorithm="3D", strategy=strategy, maxRuns=3)
    obs = sc.make_obspar(cfg, inputs.map3d, tmp_path, gal)
    table, cat = sc.PGalinFoV(sc._skymap(obs), "TEST", str(gal), obs, str(tmp_path))
    assert len(table) and np.isfinite(table["Pgal"]).all()
    if "sum_dP_dV" in cat.meta:
        assert np.isfinite(cat.meta["sum_dP_dV"])


def test_mass_weighted_probability_is_bounded(inputs, tmp_path):
    cfg = inputs.config(algorithm="3D", FOV=20, maxRuns=1)
    obs = sc.make_obspar(cfg, inputs.map3d, tmp_path, inputs.galaxies)
    obs.mangrove = True
    table, _ = sc.PGalinFoV(
        sc._skymap(obs), "TEST", str(inputs.galaxies), obs, str(tmp_path)
    )
    assert 0 <= table["Pgal"][0] <= 1


def test_second_round_respects_integrated_cut(inputs, tmp_path):
    t = sc.case_3d_nobs_integrated(inputs, tmp_path, secondRound=True, minProbcut=0.015)
    assert np.all(t["Pgal"][t["Round"] == 2] >= 0.015 - 0.00005)


@pytest.mark.parametrize("check", ["probabilities", "files"])
def test_multi_site_3d_ranking(inputs, tmp_path, check):
    obs = sc._two_sites(
        inputs,
        inputs.map3d,
        tmp_path,
        inputs.galaxies,
        algorithm="3D",
        maxRuns=3,
        doRank=True,
    )
    GetUniversalSchedule(obs)
    rankings = list(tmp_path.rglob("RankingObservationTimes_Complete*.txt"))
    assert rankings
    if check == "files":
        assert len(rankings) == len(obs)
    else:
        for path in rankings:
            assert np.any(ascii.read(path)["Pgal"] > 0)


@pytest.mark.parametrize("scheduler", [sc.case_space_2d, sc.case_space_3d])
def test_no_space_pointing_if_every_step_is_in_saa(inputs, tmp_path, scheduler):
    table = scheduler(inputs, tmp_path, SAAThreshold=100000)
    assert all(table.meta["saa"])
    assert len(table) == 0


def test_no_geomagnetic_file_needed_when_disabled(inputs, tmp_path):
    cfg = inputs.config(**sc._space(inputs, SAAThreshold=0))
    obs = sc.make_obspar(cfg, inputs.map2d, tmp_path, obs_time=sc.SPACE_TIME)
    _, result = sc.PGWinFoV_Space_NObs(
        sc._skymap(obs), "TEST", sc.SPACE_TIME, None, [obs], str(tmp_path)
    )
    assert not any(result["saa"])


@pytest.mark.parametrize("dimension", ["2D", "3D"])
@pytest.mark.parametrize("budget", [1, 2])
def test_exhausted_grid_budget(inputs, tmp_path, dimension, budget):
    cfg = inputs.config(
        **{
            **sc.GRID,
            "algorithm": dimension,
            "maxRuns": budget,
            "doPlot": True,
            "countPrevious": True,
            "minProbcut": 0.002,
        }
    )
    obs = sc.make_obspar(
        cfg,
        inputs.map3d if dimension == "3D" else inputs.map2d,
        tmp_path,
        inputs.galaxies,
    )
    previous = tmp_path / "previous.txt"
    previous.write_text(
        "Time[UTC] RA[deg] DEC[deg] PGW Round ObsName Duration FoV\n"
        '"2024-06-16 02:27:00" 240.0 20.0 0.1 1 SITE-A 15 1.5\n'
        '"2024-06-16 02:42:00" 237.0 18.0 0.1 1 SITE-A 15 1.5\n'
    )
    args = (sc._skymap(obs), "TEST", str(previous))
    if dimension == "3D":
        table = sc.GetBestTiles3D(*args, str(inputs.galaxies), [obs], str(tmp_path))
    else:
        table = sc.GetBestTiles2D(*args, [obs], str(tmp_path))
    assert len(table) == 0
    assert table["RA[deg]"].dtype.kind == "f"
    # Exhaustion must also bypass the orbit lookup and plotting in space.
    if dimension == "3D":
        space, _ = sc.PGalinFoV_Space_NObs(
            args[0],
            "TEST",
            sc.SPACE_TIME,
            str(previous),
            str(inputs.galaxies),
            [obs],
            str(tmp_path),
        )
    else:
        space, _ = sc.PGWinFoV_Space_NObs(
            args[0], "TEST", sc.SPACE_TIME, str(previous), [obs], str(tmp_path)
        )
    assert len(space) == 0


@pytest.mark.parametrize("sides", [0, 4])
def test_grid_3d_removes_previous_pointing(inputs, tmp_path, sides):
    cfg = inputs.config(**sc.GRID, algorithm="3D", minProbcut=0.002, numberSides=sides)
    obs = sc.make_obspar(cfg, inputs.map3d, tmp_path, inputs.galaxies)
    sm = sc._skymap(obs)

    def tiles(previous):
        return sc.GetBestTiles3D(
            sm, "TEST", previous, str(inputs.galaxies), [obs], str(tmp_path)
        )

    best = tiles(None)[0]
    previous = tmp_path / "previous.txt"
    previous.write_text(
        "Time[UTC] RA[deg] DEC[deg] PGW Round ObsName Duration FoV\n"
        f'"2024-06-16 02:27:00" {best["RA[deg]"]} {best["DEC[deg]"]} 0.1 1 GRID 15 1.5\n'
    )
    next_best = tiles(str(previous))[0]
    assert (best["RA[deg]"], best["DEC[deg]"]) != (
        next_best["RA[deg]"],
        next_best["DEC[deg]"],
    )


def test_stale_map_is_not_relabelled(inputs, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with fits.open(inputs.map2d) as hdus:
        hdus[1].header["ORIGIN"] = "LIGO/Virgo/KAGRA"
        hdus[1].header["OBJECT"] = "G-previous"
        hdus.writeto("bayestar.fits.gz")
    obs = sc.make_obspar(inputs.config(), inputs.map2d, tmp_path)
    obs.skymap = (
        "https://gracedb.ligo.org/api/superevents/S-current/files/bayestar.fits.gz"
    )
    with (
        patch(
            "tilepy.include.MapManagement.MapReader.urlretrieve",
            side_effect=URLError("offline"),
        ),
        pytest.raises(OSError),
    ):
        HealpixMapReader(obs)


def test_failed_download_preserves_unrelated_part_file(inputs, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    part = tmp_path / "sky.fits.part"
    part.write_bytes(b"other downloader")
    obs = sc.make_obspar(inputs.config(), inputs.map2d, tmp_path)
    obs.skymap = "https://example.org/sky.fits"
    with (
        patch(
            "tilepy.include.MapManagement.MapReader.urlretrieve",
            side_effect=URLError("offline"),
        ),
        pytest.raises(OSError),
    ):
        HealpixMapReader(obs)
    assert part.exists() and part.read_bytes() == b"other downloader"


@pytest.mark.parametrize("sigma", [-4, np.inf])
def test_gaussian_width_must_be_finite_and_positive(sigma):
    with pytest.raises(ValueError):
        GaussianMapReader(gaussian_parameters(sigma=sigma))


def test_infinite_image_value_is_rejected_or_cleaned(tmp_path):
    image = localisation_image()
    image[4, 4] = np.inf
    path = tmp_path / "locprob.fits"
    fits.HDUList(
        [fits.PrimaryHDU(), fits.ImageHDU(image, header=image_header())]
    ).writeto(path)
    try:
        sky = LocProbMapReader(image_parameters(str(path))).getMap("prob")
    except ValueError:
        return
    assert np.isfinite(sky.data).all()


def test_unseen_pixel_is_excluded_or_rejected(inputs, tmp_path):
    prob = np.full(hp.nside2npix(16), 1.0 / (hp.nside2npix(16) - 1))
    prob[2] = hp.UNSEEN
    path = tmp_path / "missing.fits"
    hp.write_map(str(path), prob, column_names=["PROB"], dtype=float)
    obs = sc.make_obspar(inputs.config(), path, tmp_path)
    try:
        result = sc._skymap(obs).getMap("prob", 16)
    except ValueError:
        return
    assert result.sum() == pytest.approx(1.0)


def test_repeated_ranking_with_the_same_catalogue(inputs, tmp_path):
    from test_RankingTimes3D import make_schedule, rank

    schedule = make_schedule(inputs, tmp_path)
    raw = LoadGalaxies(str(inputs.galaxies))
    first = rank(schedule, tmp_path, raw)
    assert "dp_dV" not in raw.colnames
    second = rank(schedule, tmp_path, raw)
    np.testing.assert_array_equal(first["Pgal"], second["Pgal"])


def test_single_space_config_reaches_space_scheduler(inputs, tmp_path):
    from tilepy.scripts.Tiling_Observations import Tiling_Observations

    obs = sc.make_obspar(
        sc.REPO_ROOT / "examples/config/FollowupParameters_SWIFT.ini",
        inputs.map3d,
        tmp_path,
        inputs.galaxies,
        sc.SPACE_TIME,
    )
    # Stop at dispatch. No real orbit download or mission dataset is needed.
    with patch("tilepy.scripts.Tiling_Observations.GetUniversalSchedule") as universal:
        Tiling_Observations([obs])
    universal.assert_called_once_with([obs])


@pytest.mark.parametrize("dimension", ["2D", "3D"])
def test_space_fields_have_individually_usable_slots(inputs, tmp_path, dimension):
    cfg = inputs.config(
        **sc._space(inputs, algorithm=dimension, duration=90, EarthDown=28)
    )
    obs = sc.make_obspar(
        cfg,
        inputs.map3d if dimension == "3D" else inputs.map2d,
        tmp_path,
        inputs.galaxies,
        sc.SPACE_TIME,
    )
    obs.datasetDir = str(sc.REPO_ROOT / "dataset")
    sky = sc._skymap(obs)
    if dimension == "3D":
        table, result = sc.PGalinFoV_Space_NObs(
            sky, "TEST", sc.SPACE_TIME, None, str(inputs.galaxies), [obs], str(tmp_path)
        )
    else:
        table, result = sc.PGWinFoV_Space_NObs(
            sky, "TEST", sc.SPACE_TIME, None, [obs], str(tmp_path)
        )
    # Over this full orbit no centre is visible for the entire 90 minutes.
    assert len(table) > 0
    assert any(result["saa"]) and not all(result["saa"])
    seen = set()
    for row in table:
        t = dt.datetime.fromisoformat(row["Time[UTC]"])
        i = result["SatTimes"].index(t)
        assert not any(result["saa"][i : i + 2])
        assert (
            t + dt.timedelta(minutes=float(row["Duration"]))
            == result["SatTimes"][i + 1]
        )
        pix = hp.ang2pix(
            result["reducedNside"],
            row["RA[deg]"],
            row["DEC[deg]"],
            nest=sky.is_nested,
            lonlat=True,
        )
        assert pix in result["AvailablePixPerTime"][i]
        assert pix not in seen
        seen.add(pix)
    assert len(set(table["Time[UTC]"])) == len(table)
    # The aggregate mask contains pixel IDs once, regardless of orbit length.
    occulted = result["Occultedpixels"]
    assert np.array_equal(occulted, np.unique(occulted))
    assert len(occulted) <= hp.nside2npix(result["reducedNside"])


def test_veto_duration_and_seconds_reach_alerter(inputs, tmp_path):
    from tilepy.include.RankingObservationTimes import RankingTimes_2D

    start = sc.OBS_TIME + dt.timedelta(seconds=24)
    veto = tmp_path / "veto.txt"
    veto.write_text("2024-06-16 02:42:24,2024-06-16 03:00:00\n")
    obs = sc.make_obspar(
        inputs.config(maxRuns=1), inputs.map2d, tmp_path, obs_time=start
    )
    obs.vetoWindowsFile = str(veto)
    sky = sc._skymap(obs)
    table, _ = sc.PGWinFoV(sky, "TEST", obs, str(tmp_path))
    path = tmp_path / "schedule.txt"
    ascii.write(table, path, fast_writer=False)
    RankingTimes_2D(
        obs, sky.getMap("prob", obs.HRnside), sky.is_nested, str(tmp_path), str(path)
    )
    ranked = ascii.read(tmp_path / "RankingObservationTimes_forAlerter.txt")
    assert dt.datetime.fromisoformat(ranked["Time"][0]) == start
    assert ranked["Duration"][0] == pytest.approx(12)


def test_no_probability_rejected_before_division(inputs, tmp_path):
    from tilepy.include.PointingTools import prepare_galaxies

    obs = sc.make_obspar(
        inputs.config(algorithm="3D"), inputs.map3d, tmp_path, inputs.galaxies
    )
    cat = LoadGalaxies(str(inputs.galaxies))
    cat["Dist"][:] = np.nan
    with pytest.raises(ValueError, match="positive galaxy probability"):
        prepare_galaxies(sc._skymap(obs), cat, obs)


def test_single_grid_config_reaches_grid_scheduler(inputs, tmp_path):
    from tilepy.scripts.Tiling_Observations import Tiling_Observations

    obs = sc.make_obspar(inputs.config(**sc.GRID), inputs.map2d, tmp_path)
    assert Tiling_Observations([obs]) == 0
    table = ascii.read(
        tmp_path
        / "SYNTH2D"
        / "GetBestTiles2D"
        / "SuggestedPointings_GWOptimisation.txt"
    )
    # The grid schedule keeps the columns it always had
    assert table.colnames == ["RA[deg]", "DEC[deg]", "PGW"]
    assert len(table) > 0
