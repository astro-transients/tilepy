"""
The quick altitude and Moon separation of tilepy.include._fast select exactly
the positions that astropy selects.
"""

import datetime
from types import SimpleNamespace

import astropy.units as u
import healpy as hp
import numpy as np
import pytest
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body
from astropy.time import Time
from numpy import ma

from tilepy.include import _fast
from tilepy.include._fast import (
    BAND,
    horizon_coordinates,
    moon_position,
    pixel_grid,
    unit_vectors,
    zenith_direction,
)
from tilepy.include.MaskingTools import ZenithAngleCut

NSIDE = 32

# La Palma, Paranal, Svalbard, close to the South Pole, on the equator
SITES = [
    (28.75, -17.5, 2200.0),
    (-24.68, -70.32, 2150.0),
    (78.9, 11.9, 50.0),
    (-89.5, 0.0, 2800.0),
    (0.0, 100.0, 0.0),
]


def cases():
    rng = np.random.default_rng(7)
    for k in range(15):
        lat, lon, height = SITES[k % len(SITES)]
        days = float(rng.uniform(0.0, 730.0))
        yield lat, lon, height, datetime.datetime(2024, 1, 1) + datetime.timedelta(days)


@pytest.fixture(scope="module")
def grid():
    ra, dec, xyz = pixel_grid(NSIDE, True)
    return ra, dec, xyz, SkyCoord(ra, dec, frame="icrs", unit=(u.deg, u.deg))


def astropy_coordinates(coords, time, location):
    altaz = coords.transform_to(AltAz(obstime=time, location=location))
    moon = get_body("moon", Time(time, scale="utc")).transform_to(
        AltAz(obstime=Time(time, scale="utc"), location=location)
    )
    return altaz.alt.value, altaz.separation(moon).deg


def test_pixel_grid_is_the_one_of_healpy():
    ra, dec, xyz = pixel_grid(NSIDE, True)

    theta, phi = hp.pix2ang(NSIDE, np.arange(hp.nside2npix(NSIDE)), nest=True)
    assert np.array_equal(ra, np.rad2deg(phi))
    assert np.array_equal(dec, np.rad2deg(0.5 * np.pi - theta))
    assert np.allclose(
        xyz, np.array(hp.pix2vec(NSIDE, np.arange(len(ra)), nest=True)).T
    )
    assert pixel_grid(NSIDE, True)[0] is ra  # kept between calls
    assert not np.array_equal(pixel_grid(NSIDE, False)[0], ra)


@pytest.mark.parametrize(("lat", "lon", "height", "time"), list(cases()))
def test_selections_are_those_of_astropy(grid, lat, lon, height, time):
    ra, dec, xyz, coords = grid
    location = EarthLocation(lat=lat * u.deg, lon=lon * u.deg, height=height * u.m)
    alt_exact, sep_exact = astropy_coordinates(coords, time, location)

    for alt_cut, moon_cut in [(20.0, 30.0), (45.0, 90.0), (0.0, 145.0), (85.0, 5.0)]:
        alt, sep = horizon_coordinates(ra, dec, xyz, time, location, alt_cut, moon_cut)

        assert np.array_equal(alt > alt_cut, alt_exact > alt_cut)
        assert np.array_equal(alt < alt_cut, alt_exact < alt_cut)
        assert np.array_equal(sep > moon_cut, sep_exact > moon_cut)
        assert np.array_equal(sep < moon_cut, sep_exact < moon_cut)
        # Exact next to the cuts, and well within the band elsewhere
        near = np.abs(alt_exact - alt_cut) < 0.5 * BAND
        assert np.array_equal(alt[near], alt_exact[near])
        assert np.abs(alt - alt_exact).max() < BAND / 3
        assert np.abs(sep - sep_exact).max() < BAND / 3


def test_without_moon_cut_the_separation_is_not_computed(grid, monkeypatch):
    ra, dec, xyz, _ = grid
    location = EarthLocation(lat=28.75 * u.deg, lon=-17.5 * u.deg, height=2200 * u.m)
    monkeypatch.setattr(_fast, "moon_position", None)  # would fail if called

    alt, sep = horizon_coordinates(
        ra, dec, xyz, datetime.datetime(2024, 6, 16, 2, 30), location, 30.0
    )

    assert sep is None
    assert alt.shape == ra.shape


def test_zenith_and_moon_are_computed_once_per_time_and_site(monkeypatch):
    location = EarthLocation(lat=28.75 * u.deg, lon=-17.5 * u.deg, height=2200 * u.m)
    time = datetime.datetime(2025, 3, 3, 3, 33)
    calls = []
    real_get_body = _fast.get_body
    monkeypatch.setattr(
        _fast, "get_body", lambda *a, **k: calls.append(a) or real_get_body(*a, **k)
    )

    first = moon_position(time, location)
    second = moon_position(time, location)
    other = moon_position(time + datetime.timedelta(minutes=1), location)

    assert second is first
    assert other is not first
    assert len(calls) == 2
    assert zenith_direction(time, location) is zenith_direction(time, location)
    # The zenith is where the altitude is 90 deg
    zenith = SkyCoord(
        az=0 * u.deg, alt=90 * u.deg, frame=AltAz(obstime=time, location=location)
    ).icrs
    assert np.allclose(
        zenith_direction(time, location),
        unit_vectors(zenith.ra.deg, zenith.dec.deg),
        atol=1e-12,
    )


# ---------------------------------------------------------------------------
# ZenithAngleCut against the transformation of every pixel with astropy
# ---------------------------------------------------------------------------


def zenith_angle_cut_with_astropy(prob, is_nested, time, obspar):
    """ZenithAngleCut as it was before horizon_coordinates."""
    nside = obspar.reducedNside
    frame = AltAz(obstime=time, location=obspar.location)
    theta, phi = hp.pix2ang(nside, np.arange(hp.nside2npix(nside)), nest=is_nested)
    coords = SkyCoord(
        np.rad2deg(phi), np.rad2deg(0.5 * np.pi - theta), frame="icrs", unit="deg"
    )
    altaz = coords.transform_to(frame)
    yprob = ma.masked_array(prob, altaz.alt.value < 90.0 - obspar.maxZenith)
    observable = not np.sum(yprob) < obspar.minProbcut
    if obspar.useGreytime and observable:
        moon = get_body("moon", Time(time, scale="utc")).transform_to(
            AltAz(obstime=Time(time, scale="utc"), location=obspar.location)
        )
        yprob = ma.masked_array(
            prob, altaz.separation(moon) < obspar.minMoonSourceSeparation * u.deg
        )
        observable = not np.sum(yprob) < obspar.minProbcut
    return observable, yprob


@pytest.mark.parametrize("grey", [False, True], ids=["dark", "grey"])
@pytest.mark.parametrize("is_nested", [True, False], ids=["nested", "ring"])
def test_zenith_angle_cut_is_unchanged(grey, is_nested):
    # A localisation region of 10 deg around RA 240, Dec 20, which rises and
    # sets for the site
    ra, dec, _ = pixel_grid(NSIDE, is_nested)
    distance = SkyCoord(ra, dec, unit="deg").separation(SkyCoord(240, 20, unit="deg"))
    prob = np.exp(-0.5 * (distance.deg / 10.0) ** 2)
    prob /= prob.sum()
    obspar = SimpleNamespace(
        reducedNside=NSIDE,
        minProbcut=0.5,
        maxZenith=60,
        location=EarthLocation(lat=28.75 * u.deg, lon=-17.5 * u.deg, height=2200 * u.m),
        minMoonSourceSeparation=30,
        useGreytime=grey,
    )

    outcomes = set()
    for hour in range(0, 24, 2):
        time = datetime.datetime(2024, 6, 14, hour, 30)

        expected_ok, expected = zenith_angle_cut_with_astropy(
            prob, is_nested, time, obspar
        )
        ok, yprob = ZenithAngleCut(prob, is_nested, time, obspar)

        assert ok == expected_ok
        assert np.array_equal(yprob.mask, expected.mask)
        assert np.array_equal(yprob.data, expected.data)
        outcomes.add(ok)
    assert outcomes == {False, True}
