"""
The matching steps of the space schedulers give what the loops and the
nearest-neighbour search they replace gave.
"""

import datetime

import astropy.coordinates as co
import astropy.units as u
import healpy as hp
import numpy as np
import pytest
from astropy.table import Table
from skyfield.api import load

from tilepy.include._fast import pairs_closer_than
from tilepy.include.PointingTools import (
    FindMatchingCoords,
    FindMatchingPixList,
    GetSatelliteTime,
)

NSIDE = 32


def grid_table(rng, n, is_nested, off_centre=0):
    """Pointings at pixel centres, the last ``off_centre`` of them moved away."""
    pix = rng.choice(hp.nside2npix(NSIDE), n, replace=False)
    ra, dec = hp.pix2ang(NSIDE, pix, nest=is_nested, lonlat=True)
    if off_centre:
        dec[-off_centre:] += rng.uniform(0.002, 0.3, off_centre) * np.sign(
            -dec[-off_centre:]
        )
    return Table(
        [ra, dec, rng.uniform(0, 1, n), pix],
        names=["PIXRA", "PIXDEC", "PIXFOVPROB", "PIX"],
    )


def unmatched_with_astropy(radec1, radec2, is_nested, nside):
    """FindMatchingCoords(1, ...) as it was: nearest centre with a k-d tree."""
    coords = co.SkyCoord(ra=radec1["PIXRA"] * u.deg, dec=radec1["PIXDEC"] * u.deg)
    theta, phi = hp.pix2ang(nside, radec2, nest=is_nested)
    centres = co.SkyCoord(
        np.rad2deg(phi), np.rad2deg(0.5 * np.pi - theta), frame="icrs", unit="deg"
    )
    _, sep2d, _ = coords.match_to_catalog_sky(centres)
    return radec1[sep2d > 1.0 * u.arcsec]


@pytest.mark.parametrize("is_nested", [True, False], ids=["nested", "ring"])
@pytest.mark.parametrize("off_centre", [0, 15])
def test_rows_outside_the_occulted_pixels(is_nested, off_centre):
    rng = np.random.default_rng(5)
    table = grid_table(rng, 60, is_nested, off_centre)
    # A third of the pointings are occulted, among many other pixels
    occulted = list(
        np.concatenate([table["PIX"][::3], rng.choice(hp.nside2npix(NSIDE), 4000)])
    )

    kept = FindMatchingCoords(1, table, occulted, is_nested, NSIDE)
    expected = unmatched_with_astropy(table, occulted, is_nested, NSIDE)

    assert list(kept["PIX"]) == list(expected["PIX"])
    assert 0 < len(kept) < len(table)
    if off_centre:
        # A pointing that is not at the centre of its occulted pixel is kept
        moved = set(table["PIX"][-off_centre:]) & set(table["PIX"][::3])
        assert moved and moved <= set(kept["PIX"])


def test_no_occulted_pixel_keeps_every_row():
    table = grid_table(np.random.default_rng(1), 10, True)

    assert len(FindMatchingCoords(1, table, [], True, NSIDE)) == 10


def test_rows_of_the_given_pixels():
    rng = np.random.default_rng(2)
    table = grid_table(rng, 40, True)
    pixels = np.concatenate([table["PIX"][5:25][::-1], [10**7, -1]])

    def with_sets(pix1, list2):  # the previous implementation
        common = set(pix1).intersection(list2["PIX"])
        return list2[[pix in common for pix in list2["PIX"]]]

    rows = FindMatchingPixList(pixels, table)

    assert list(rows["PIX"]) == list(with_sets(pixels, table)["PIX"])
    assert list(rows["PIX"]) == list(table["PIX"][5:25])
    assert len(FindMatchingPixList([], table)) == 0


@pytest.mark.parametrize("limit", [1e-2, 0.5, 5.0])
def test_pairs_closer_than_is_the_loop_over_separations(limit):
    rng = np.random.default_rng(3)
    lon2 = rng.uniform(0, 360, 400)
    lat2 = np.rad2deg(np.arcsin(rng.uniform(-1, 1, 400)))
    # First set: some positions of the second one, at it, near it and away
    lon1 = np.concatenate([lon2[:20], lon2[20:40], rng.uniform(0, 360, 20)])
    lat1 = np.concatenate([lat2[:20], lat2[20:40] + 0.9 * limit, lat2[40:60] * 0.5])
    lat1 = np.clip(lat1, -90, 90)
    first_coords = co.SkyCoord(lon1, lat1, unit="deg")
    second_coords = co.SkyCoord(lon2, lat2, unit="deg")

    expected = []
    for index, coord in enumerate(second_coords):
        matches = np.where(first_coords.separation(coord) < limit * u.deg)[0]
        expected.extend((int(match), index) for match in matches)

    first, second = pairs_closer_than(lon1, lat1, lon2, lat2, limit)

    assert list(zip(first.tolist(), second.tolist())) == expected
    assert len(expected) >= 20


def test_pairs_closer_than_without_pairs():
    first, second = pairs_closer_than([10.0], [0.0], [200.0, 100.0], [0.0, 50.0], 1.0)
    assert first.size == 0 and second.size == 0
    first, second = pairs_closer_than([], [], [200.0], [0.0], 1.0)
    assert first.size == 0 and second.size == 0


def test_satellite_time_is_the_skyfield_time():
    when = datetime.datetime(2024, 6, 16, 2, 30, 12, 250000)

    time = GetSatelliteTime(None, when)

    assert time.tt == load.timescale().utc(2024, 6, 16, 2, 30, 12.25).tt
    assert GetSatelliteTime(None, when).ts is time.ts  # the timescale is built once
