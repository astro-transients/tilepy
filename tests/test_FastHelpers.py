"""
Tests of the array helpers of tilepy.include._fast.

They have to give the numbers of the code they replace, so most tests compare
them with astropy or with the straightforward computation.
"""

import copy
import datetime

import astropy.coordinates as co
import astropy.units as u
import healpy as hp
import numpy as np
import pytest
import synthetic_cases as sc
from astropy.table import Table

from tilepy.include._fast import (
    CoveredPixels,
    FoVSumCache,
    mark_covered,
    separation_deg,
    sums_in_circles,
    uncovered,
    unit_vectors,
    within_circle,
)
from tilepy.include.MapManagement.MapReader import create_map_reader
from tilepy.include.MapManagement.SkyMap import SkyMap
from tilepy.include.PointingTools import (
    ComputePGalinFOV,
    ComputeProbability2D,
    GetRegionPixReduced,
    ModifyCatalogue,
    SubtractPointings2D,
)


@pytest.fixture(scope="module")
def sky():
    """Positions all over the sky, with clusters around a few test centres."""
    rng = np.random.default_rng(42)
    n = 20000
    lon = rng.uniform(0.0, 360.0, n)
    lat = np.rad2deg(np.arcsin(rng.uniform(-1.0, 1.0, n)))
    for k, (clon, clat) in enumerate(CENTRES):
        block = slice(1000 * k, 1000 * (k + 1))
        lon[block] = (clon + rng.normal(0.0, 3.0, 1000)) % 360.0
        lat[block] = np.clip(clat + rng.normal(0.0, 3.0, 1000), -90.0, 90.0)
    return lon, lat, rng.uniform(0.0, 1.0, n)


CENTRES = [(240.0, 20.0), (0.05, -30.0), (359.97, 45.0), (123.4, 89.5), (10.0, -89.9)]


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("centre", CENTRES)
def test_separation_is_the_one_of_astropy_to_the_last_bit(sky, centre):
    lon, lat, _ = sky
    positions = co.SkyCoord(lon, lat, unit="deg")
    target = co.SkyCoord(*centre, unit="deg")

    expected = positions.separation(target).deg

    assert np.array_equal(
        separation_deg(lon, lat, target.ra.deg, target.dec.deg), expected
    )


def test_separation_of_identical_and_opposite_positions():
    assert separation_deg(np.array([10.0]), np.array([20.0]), 10.0, 20.0)[0] == 0.0
    assert separation_deg(np.array([10.0]), np.array([20.0]), 190.0, -20.0)[
        0
    ] == pytest.approx(180.0)


def test_unit_vectors():
    xyz = unit_vectors([0.0, 90.0, 0.0], [0.0, 0.0, 90.0])

    assert np.allclose(xyz, np.eye(3), atol=1e-15)
    assert unit_vectors(12.0, 34.0).shape == (3,)


@pytest.mark.parametrize("centre", CENTRES)
@pytest.mark.parametrize("radius", [0.01, 0.5, 2.0, 30.0, 179.0])
def test_within_circle_is_the_exact_selection(sky, centre, radius):
    lon, lat, _ = sky
    xyz = unit_vectors(lon, lat)

    expected = np.flatnonzero(separation_deg(lon, lat, *centre) <= radius)

    assert np.array_equal(within_circle(lon, lat, xyz, *centre, radius), expected)


def test_within_circle_of_a_subset(sky):
    lon, lat, _ = sky
    xyz = unit_vectors(lon, lat)
    subset = np.arange(0, len(lon), 3)

    inside = within_circle(lon, lat, xyz, 240.0, 20.0, 2.0, subset=subset)

    everything = within_circle(lon, lat, xyz, 240.0, 20.0, 2.0)
    assert len(inside) > 0
    assert np.array_equal(inside, np.intersect1d(everything, subset))


def test_within_circle_keeps_positions_on_the_circle():
    # The position itself, at separation 0, for a radius of 0
    lon, lat = np.array([240.0, 241.0]), np.array([20.0, 20.0])

    inside = within_circle(lon, lat, unit_vectors(lon, lat), 240.0, 20.0, 0.0)

    assert inside.tolist() == [0]


def test_sums_in_circles_add_the_same_values_in_the_same_order(sky):
    lon, lat, weights = sky
    centres = np.array(CENTRES)

    sums = sums_in_circles(lon, lat, weights, centres[:, 0], centres[:, 1], 2.0)

    for k, centre in enumerate(CENTRES):
        expected = weights[separation_deg(lon, lat, *centre) <= 2.0].sum()
        assert expected > 0
        assert sums[k] == expected  # not approximately: bit for bit


# ---------------------------------------------------------------------------
# ModifyCatalogue: the integrated galaxy probability of the first galaxies
# ---------------------------------------------------------------------------


def catalogue(sky, n):
    lon, lat, weights = sky
    order = np.argsort(weights[:n])[::-1]
    return Table(
        [lon[:n][order], lat[:n][order], weights[:n][order]],
        names=("RAJ2000", "DEJ2000", "dp_dV"),
    )


@pytest.mark.parametrize("n_galaxies", [0, 1, 40, 3000])
def test_modify_catalogue_equals_one_call_per_galaxy(sky, n_galaxies):
    cat = catalogue(sky, n_galaxies)
    total = 123.0

    expected = np.zeros(len(cat))
    for k in range(min(100, len(cat))):
        expected[k], _ = ComputePGalinFOV(None, cat, cat[k], 2.0, total, 0, False)

    result = ModifyCatalogue(None, cat.copy(), 2.0, total)

    order = np.flipud(np.argsort(expected))
    assert np.array_equal(np.asarray(result["dp_dV_FOV"]), expected[order])
    assert np.array_equal(np.asarray(result["RAJ2000"]), cat["RAJ2000"][order])


def test_modify_catalogue_with_a_polygon(sky):
    cat = catalogue(sky, 3000)

    expected = np.zeros(len(cat))
    for k in range(100):
        expected[k], _ = ComputePGalinFOV(None, cat, cat[k], 2.0, 1.0, 4, False)

    result = ModifyCatalogue(None, cat.copy(), 2.0, 1.0, n_sides=4)

    assert np.array_equal(
        np.asarray(result["dp_dV_FOV"]), expected[np.flipud(np.argsort(expected))]
    )


# ---------------------------------------------------------------------------
# Covered pixels
# ---------------------------------------------------------------------------


def test_covered_pixels_behave_like_the_list_they_replace():
    covered = CoveredPixels(100)
    assert not covered
    assert len(covered) == 0
    assert list(covered) == []

    covered.extend(np.array([5, 7, 7, 3]))
    covered.append(50)

    assert covered
    assert len(covered) == 4
    assert 7 in covered
    assert 8 not in covered
    assert list(covered) == [3, 5, 7, 50]
    assert np.asarray(covered).tolist() == [3, 5, 7, 50]
    assert np.isin([3, 4, 50], covered).tolist() == [True, False, True]
    assert covered.contains([3, 4, 50]).tolist() == [True, False, True]
    assert covered.uncovered([50, 9, 3, 8]).tolist() == [9, 8]


def test_covered_pixels_accept_indices_beyond_the_map():
    # A list accepted any index; observatories of a campaign may use maps of
    # different resolutions
    covered = CoveredPixels(10)

    assert covered.contains([3, 25]).tolist() == [False, False]
    assert 25 not in covered
    covered.extend([3, 25])
    assert covered.contains([3, 25, 99]).tolist() == [True, True, False]
    assert list(covered) == [3, 25]


@pytest.mark.parametrize("make", [list, lambda: CoveredPixels(1000)])
def test_uncovered_and_mark_covered_for_lists_and_masks(make):
    covered = make()

    first = uncovered(covered, np.array([4, 9, 2]))
    mark_covered(covered, np.array([4, 9, 2]))
    second = uncovered(covered, np.array([9, 11, 4, 1]))

    assert first.tolist() == [4, 9, 2]  # order kept
    assert second.tolist() == [11, 1]
    assert sorted(set(covered)) == [2, 4, 9]


def test_fov_sum_cache_forgets_only_the_candidates_that_can_be_affected():
    lon = np.arange(0.0, 60.0, 1.0)
    cache = FoVSumCache(unit_vectors(lon, np.zeros_like(lon)), np.deg2rad(2.0), 64)
    everything = np.arange(len(lon))
    for i in everything:
        cache.store(i, float(i))
    assert len(cache.missing(everything)) == 0

    # A pointing of radius 3 deg at longitude 30: fields of view of radius 2
    # can share pixels with it up to 5 deg away
    cache.invalidate_near(unit_vectors(30.0, 0.0), np.deg2rad(3.0))

    assert cache.missing(everything).tolist() == list(range(25, 36))
    assert cache.value[10] == 10.0

    cache.invalidate()
    assert len(cache.missing(everything)) == len(lon)


def test_covered_pixels_reset_the_sums_they_cannot_locate():
    covered = CoveredPixels.for_nside(64)
    lon = np.arange(0.0, 60.0, 1.0)
    cache = covered.cache(
        "key",
        lambda: FoVSumCache(unit_vectors(lon, 0.0 * lon), np.deg2rad(2.0), 64),
    )
    assert covered.cache("key", lambda: None) is cache
    everything = np.arange(len(lon))

    def fill():
        for i in everything:
            cache.store(i, 1.0)

    fill()
    covered.add_disc([1, 2], unit_vectors(30.0, 0.0), np.deg2rad(3.0), nside=64)
    assert len(cache.missing(everything)) == 11

    fill()
    covered.add_disc([1, 2], unit_vectors(30.0, 0.0), np.deg2rad(3.0), nside=128)
    assert len(cache.missing(everything)) == len(lon)  # other pixelisation

    fill()
    covered.extend([3])
    assert len(cache.missing(everything)) == len(lon)  # no geometry given


# ---------------------------------------------------------------------------
# ComputeProbability2D gives the same pointings with lists and with masks
# ---------------------------------------------------------------------------

PREVIOUS = """Time[UTC] RA[deg] DEC[deg] PGW Round ObsName Duration FoV
"2024-06-16 02:00:00" 238.5 19.0 0.03 1 SITE-A 15 2.0
"2024-06-16 02:15:00" 251.0 27.0 0.03 1 SITE-A 15 2.0
"""


@pytest.fixture(scope="module")
def maps(tmp_path_factory):
    tmp_path = tmp_path_factory.mktemp("maps")
    inputs = sc.Inputs(tmp_path)
    obspar = sc.make_obspar(
        inputs.config(**sc.SITE_A, minProbcut=0.002), inputs.map2d, tmp_path
    )
    skymap = SkyMap(obspar, create_map_reader(obspar))
    prob = skymap.getMap("prob", obspar.reducedNside)
    highres = skymap.getMap("prob", obspar.HRnside)
    rapix, decpix, _ = GetRegionPixReduced(
        prob, obspar.percentageMOC, obspar.reducedNside, skymap.scheme
    )
    radecs = co.SkyCoord(rapix, decpix, frame="icrs", unit=(u.deg, u.deg))
    pointing_file = tmp_path / "previous.txt"
    pointing_file.write_text(PREVIOUS)
    return obspar, skymap, prob, highres, radecs, str(pointing_file)


def schedule(maps, make_lists, fovs, previous=False, steps=12):
    """Call ComputeProbability2D as the schedulers do, one time step after the other."""
    obspar, skymap, prob, highres, radecs, pointing_file = maps
    pixlist, pixlistHR = make_lists(obspar)
    if previous:
        regionPix = skymap.getPixIdArea(obspar.percentageMOC, obspar.reducedNside)
        SubtractPointings2D(
            pointing_file, prob, skymap.is_nested, obspar, pixlist, pixlistHR, regionPix
        )
    pointings = []
    for step in range(steps):
        # Observatories with different fields of view take turns
        this = copy.copy(obspar)
        this.FOV = fovs[step % len(fovs)]
        time = sc.OBS_TIME + datetime.timedelta(minutes=15 * step)
        P_GW, target, pixlist, pixlistHR = ComputeProbability2D(
            this,
            prob,
            skymap.is_nested,
            highres,
            radecs,
            time,
            pixlist,
            pixlistHR,
            step,
            ".",
        )
        pointings.append(
            (P_GW, None if target is None else (target.ra.deg, target.dec.deg))
        )
    covered_hr = np.unique(np.asarray(pixlistHR, dtype=np.intp))
    return pointings, covered_hr


def with_lists(obspar):
    return [], []


def with_masks(obspar):
    return (
        CoveredPixels.for_nside(obspar.reducedNside),
        CoveredPixels.for_nside(obspar.HRnside),
    )


@pytest.mark.parametrize("previous", [False, True], ids=["", "previous-pointings"])
@pytest.mark.parametrize("fovs", [(2.0,), (2.0, 1.2, 3.1)], ids=["one-fov", "3-fovs"])
def test_compute_probability_2d_is_the_same_with_lists_and_masks(maps, fovs, previous):
    expected, expected_hr = schedule(maps, with_lists, fovs, previous)

    result, covered_hr = schedule(maps, with_masks, fovs, previous)

    # Several pointings, each on new sky
    assert sum(1 for p, _ in expected if p >= maps[0].minProbcut) >= 6
    assert result == expected  # same probabilities, to the last bit
    assert np.array_equal(covered_hr, expected_hr)


def test_cached_sums_are_those_of_the_map(maps):
    """After a schedule, every cached sum equals the sum computed from scratch."""
    obspar, skymap, _prob, highres, _radecs, _ = maps
    pixlist, pixlistHR = with_masks(obspar)

    schedule(maps, lambda _: (pixlist, pixlistHR), (2.0,))

    (cache,) = pixlistHR._caches.values()
    valid = np.flatnonzero(cache.valid)
    assert len(valid) > 100
    for i in valid:
        disc = hp.query_disc(
            obspar.HRnside, cache.xyz[i], np.deg2rad(2.0), nest=skymap.is_nested
        )
        assert cache.value[i] == highres[disc[~pixlistHR.mask[disc]]].sum()
