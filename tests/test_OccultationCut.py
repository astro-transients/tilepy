"""Occultation mask of space observatories.

``OccultationCut`` passed the Sun and Moon avoidance angles as one-element
tuples, so ``healpy.query_disc`` received a one-element array as radius.
NumPy deprecated the implicit conversion to a scalar in 1.25 and raises a
``TypeError`` from 2.4 on, which broke both space schedulers.

``GetEarthOccultedPix`` took the right ascension and declination of the
direction of the Earth for an azimuth and an altitude, so the disc hidden by
the Earth was some 90 deg away from the nadir of the satellite.

``GetSunOccultedPix`` and ``GetMoonOccultedPix`` transformed the geocentric
positions of the Sun and the Moon to the ICRS, i.e. to directions seen from
the barycentre of the solar system: the disc of the Moon was opposite to the
Sun, the disc of the Sun 50 to 130 deg away from it.
"""

import datetime
from types import SimpleNamespace

import astropy.units as u
import healpy as hp
import numpy as np
import pytest
from astropy.coordinates import AltAz, EarthLocation, SkyCoord
from synthetic_cases import write_tle

from tilepy.include.MaskingTools import (
    GetEarthOccultedPix,
    GetMoonOccultedPix,
    GetSunOccultedPix,
    OccultationCut,
)
from tilepy.include.PointingTools import (
    GetSatelliteName,
    GetSatellitePositions,
    GetSatelliteTime,
)

NSIDE = 32
TIME = datetime.datetime(2024, 6, 16, 2, 50, 0)


@pytest.mark.filterwarnings("error::DeprecationWarning")
def test_occultation_cut_masks_sun_moon_and_earth():
    npix = hp.nside2npix(NSIDE)
    prob = np.full(npix, 1.0 / npix)
    obspar = SimpleNamespace(minProbcut=0.01, sunDown=47, moonDown=23, EarthDown=28)
    # A satellite 600 km above the equator
    position = np.array([6978.0, 0.0, 0.0])
    location = EarthLocation(lat=0, lon=0, height=600e3)

    observable, yprob, occulted = OccultationCut(
        prob, True, NSIDE, TIME, obspar, position, location
    )
    occulted = set(occulted)

    sun, _ = GetSunOccultedPix(NSIDE, True, obspar.sunDown, TIME)
    moon, _ = GetMoonOccultedPix(NSIDE, True, obspar.moonDown, TIME)
    assert set(sun) <= occulted
    assert set(moon) <= occulted
    # The discs have the requested radius
    for pixels, radius in ((sun, obspar.sunDown), (moon, obspar.moonDown)):
        expected = 0.5 * (1 - np.cos(np.radians(radius)))
        assert len(pixels) / npix == pytest.approx(expected, rel=0.02)

    # The Earth alone hides more than the Sun and the Moon; part of the sky is left
    assert len(occulted) > len(set(sun) | set(moon))
    assert observable
    assert 0.01 < yprob.sum() < 1 - len(set(sun) | set(moon)) / npix


@pytest.mark.parametrize("minutes", [0, 17, 34, 51, 68, 85])
def test_the_earth_is_at_the_nadir_of_the_satellite(tmp_path, minutes):
    satellite = GetSatelliteName("SYNTHSAT", str(write_tle(tmp_path / "orbit.tle")))
    time = TIME + datetime.timedelta(minutes=minutes)
    position, location = GetSatellitePositions(
        satellite, GetSatelliteTime(satellite, time)
    )
    earth_sep = 28

    occulted, centre = GetEarthOccultedPix(
        NSIDE, True, time, 6371, earth_sep, position, location
    )

    # Independent of the code: the nadir of the point below the satellite.
    # It differs from the direction of the centre of the Earth by the angle
    # between the geodetic and the geocentric vertical, at most 0.2 deg.
    nadir = SkyCoord(
        az=0 * u.deg, alt=-90 * u.deg, frame=AltAz(obstime=time, location=location)
    ).transform_to("icrs")
    assert centre.separation(nadir).deg < 0.25

    # The disc is the Earth seen from that height, plus the margin
    radius = np.degrees(np.arcsin(6371 / np.linalg.norm(position))) + earth_sep
    ra, dec = hp.pix2ang(NSIDE, np.arange(hp.nside2npix(NSIDE)), nest=True, lonlat=True)
    distance = SkyCoord(ra, dec, unit="deg").separation(nadir).deg
    is_occulted = np.zeros(hp.nside2npix(NSIDE), dtype=bool)
    is_occulted[occulted] = True
    pixel_size = np.degrees(hp.nside2resol(NSIDE))
    assert is_occulted[distance < radius - pixel_size].all()
    assert not is_occulted[distance > radius + pixel_size].any()
    # In particular the sky above the satellite is free
    assert not is_occulted[distance > 175].any() and (distance > 175).any()


def sky(ra, dec):
    return SkyCoord(ra, dec, unit="deg")


# Events whose geometry is known without an ephemeris
JUNE_SOLSTICE = datetime.datetime(2024, 6, 20, 20, 51)
MARCH_EQUINOX = datetime.datetime(2025, 3, 20, 9, 1)
SOLAR_ECLIPSE = datetime.datetime(2024, 4, 8, 18, 17)  # greatest eclipse
LUNAR_ECLIPSE = datetime.datetime(2025, 3, 14, 6, 59)  # greatest eclipse


@pytest.mark.parametrize(
    ("time", "ra", "dec"),
    [(JUNE_SOLSTICE, 90.0, 23.44), (MARCH_EQUINOX, 0.0, 0.0)],
    ids=["solstice", "equinox"],
)
def test_the_sun_disc_is_centred_on_the_sun(time, ra, dec):
    pixels, sun = GetSunOccultedPix(NSIDE, True, 47, time)

    # 0.4 deg: precession between the equinox of date and J2000
    assert sun.separation(sky(ra, dec)).deg < 0.4
    ra_pix, dec_pix = hp.pix2ang(NSIDE, pixels, nest=True, lonlat=True)
    distance = sky(ra_pix, dec_pix).separation(sun).deg
    assert distance.max() < 47 + np.degrees(hp.nside2resol(NSIDE))
    assert len(pixels) / hp.nside2npix(NSIDE) == pytest.approx(
        0.5 * (1 - np.cos(np.radians(47))), rel=0.02
    )


def test_the_moon_disc_is_centred_on_the_moon():
    # In front of the Sun during a solar eclipse, opposite to it during a
    # lunar eclipse
    _, sun = GetSunOccultedPix(NSIDE, True, 47, SOLAR_ECLIPSE)
    _, moon = GetMoonOccultedPix(NSIDE, True, 23, SOLAR_ECLIPSE)
    assert moon.separation(sun).deg < 0.5

    _, sun = GetSunOccultedPix(NSIDE, True, 47, LUNAR_ECLIPSE)
    _, moon = GetMoonOccultedPix(NSIDE, True, 23, LUNAR_ECLIPSE)
    assert moon.separation(sun).deg > 179.5

    # A week after the solar eclipse the Moon is at first quarter
    week_later = SOLAR_ECLIPSE + datetime.timedelta(days=7.4)
    _, sun = GetSunOccultedPix(NSIDE, True, 47, week_later)
    _, moon = GetMoonOccultedPix(NSIDE, True, 23, week_later)
    assert moon.separation(sun).deg == pytest.approx(90, abs=5)


def test_the_moon_is_seen_from_the_satellite():
    _, from_earth = GetMoonOccultedPix(NSIDE, True, 23, TIME)
    # 7000 km from the centre of the Earth, at right angles to the Moon
    towards_moon = np.array(
        hp.ang2vec(from_earth.ra.deg, from_earth.dec.deg, lonlat=True)
    )
    sideways = np.cross(towards_moon, [0.0, 0.0, 1.0])
    position = 7000.0 * sideways / np.linalg.norm(sideways)

    _, from_satellite = GetMoonOccultedPix(NSIDE, True, 23, TIME, position)
    _, sun_from_earth = GetSunOccultedPix(NSIDE, True, 47, TIME)
    _, sun_from_satellite = GetSunOccultedPix(NSIDE, True, 47, TIME, position)

    # The parallax of the Moon is 7000 km over its distance, about 1 deg,
    # and the Moon moves away from the side the satellite is on
    shift = from_satellite.separation(from_earth).deg
    assert 0.9 < shift < 1.2
    away = sky(*hp.vec2ang(-position, lonlat=True))
    assert from_satellite.separation(away).deg < from_earth.separation(away).deg
    assert sun_from_satellite.separation(sun_from_earth).deg < 0.005


def test_occultation_cut_uses_the_position_of_the_satellite():
    npix = hp.nside2npix(NSIDE)
    prob = np.full(npix, 1.0 / npix)
    obspar = SimpleNamespace(minProbcut=0.01, sunDown=47, moonDown=23, EarthDown=0)
    position = np.array([0.0, 6978.0, 0.0])

    _, _, occulted = OccultationCut(prob, True, NSIDE, TIME, obspar, position, None)

    expected = set()
    for pixels, _ in (
        GetSunOccultedPix(NSIDE, True, 47, TIME, position),
        GetMoonOccultedPix(NSIDE, True, 23, TIME, position),
        GetEarthOccultedPix(NSIDE, True, TIME, 6371, 0, position, None),
    ):
        expected |= set(pixels)
    assert set(occulted) == expected
    # The Earth is seen towards -y, i.e. RA 270 deg on the equator
    centre = hp.ang2pix(NSIDE, 270.0, 0.0, nest=True, lonlat=True)
    opposite = hp.ang2pix(NSIDE, 90.0, 0.0, nest=True, lonlat=True)
    earth = set(GetEarthOccultedPix(NSIDE, True, TIME, 6371, 0, position, None)[0])
    assert centre in earth and opposite not in earth
