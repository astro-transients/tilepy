"""Sky map of a source given by its position and its uncertainty."""

from types import SimpleNamespace

import astropy.units as u
import healpy as hp
import numpy as np
import pytest
from astropy.coordinates import SkyCoord
from astropy.table import Table

from tilepy.include.MapManagement.MapReader import (
    GaussianMapReader,
    create_map_reader,
)
from tilepy.include.MapManagement.SkyMap import SkyMap

NSIDE = 32
RA, DEC, SIGMA = 120.0, -30.0, 4.0


def make_obspar(ra=RA, dec=DEC, sigma=SIGMA, nside=NSIDE, **extra):
    return SimpleNamespace(
        skymap=None,
        event_name=None,
        mode="gaussian",
        raSource=ra,
        decSource=dec,
        sigmaSource=sigma,
        nside=nside,
        algorithm="2D",
        minimumProbCutForCatalogue=0.01,
        **extra,
    )


@pytest.fixture(scope="module")
def gaussian_map():
    return GaussianMapReader(make_obspar()).getMap("prob")


def test_map_is_a_normalised_density_around_the_source(gaussian_map):
    assert gaussian_map.nside == NSIDE
    assert gaussian_map.scheme == "NESTED"
    assert gaussian_map.is_nested
    assert gaussian_map.unit == u.Unit("sr^-1")
    np.testing.assert_allclose(
        np.sum(gaussian_map.data) * hp.nside2pixarea(NSIDE), 1.0, rtol=1e-12
    )
    pixels = np.arange(hp.nside2npix(NSIDE))
    lon, lat = hp.pix2ang(NSIDE, pixels, nest=True, lonlat=True)
    distance = SkyCoord(lon, lat, unit="deg").separation(SkyCoord(RA, DEC, unit="deg"))
    expected = np.exp(-0.5 * (distance.deg / SIGMA) ** 2)
    expected /= np.sum(expected) * hp.nside2pixarea(NSIDE)
    np.testing.assert_allclose(gaussian_map.data, expected, rtol=1e-9, atol=1e-300)


def test_resolution_is_64_by_default():
    reader = GaussianMapReader(make_obspar(nside=None))

    assert reader.getMap("prob").nside == 64


def test_factory_follows_the_mode():
    assert isinstance(create_map_reader(make_obspar()), GaussianMapReader)


def test_only_the_probability_map_is_available():
    with pytest.raises(ValueError, match="prob"):
        GaussianMapReader(make_obspar()).getMap("distMean")


@pytest.mark.parametrize("missing", ["raSource", "decSource", "sigmaSource"])
def test_source_parameter_left_undefined_is_named(missing):
    # None is what the observation parameters hold when nothing is given
    obspar = make_obspar()
    setattr(obspar, missing, None)

    with pytest.raises(ValueError, match=missing):
        GaussianMapReader(obspar)


@pytest.mark.parametrize("missing", ["raSource", "decSource", "sigmaSource"])
def test_source_parameter_that_does_not_exist_is_named(missing):
    obspar = make_obspar()
    delattr(obspar, missing)

    with pytest.raises(ValueError, match=missing):
        GaussianMapReader(obspar)


@pytest.mark.parametrize("sigma", [0.0, np.nan])
def test_uncertainty_has_to_be_a_positive_number(sigma):
    # It used to give a map of NaN, without any error
    with pytest.raises(ValueError, match="sigmaSource"):
        GaussianMapReader(make_obspar(sigma=sigma))


def test_uncertainty_far_below_the_pixel_size_is_refused():
    # Every pixel centre is too far for a probability above zero: it used to
    # give a map of NaN
    with pytest.raises(ValueError, match="nside"):
        GaussianMapReader(make_obspar(sigma=1e-3, nside=16))


def test_parameters_given_as_text_are_accepted():
    as_text = GaussianMapReader(make_obspar(ra="120.0", dec="-30.0", sigma="4.0"))
    as_numbers = GaussianMapReader(make_obspar())

    np.testing.assert_array_equal(
        as_text.getMap("prob").data, as_numbers.getMap("prob").data
    )


def test_position_of_the_pixels(gaussian_map):
    pixels = np.array([0, 17, 1234, hp.nside2npix(NSIDE) - 1])

    lon, lat = gaussian_map.pix2ang(pixels, lonlat=True)
    theta, phi = gaussian_map.pix2ang(pixels)

    np.testing.assert_array_equal(
        [lon, lat], hp.pix2ang(NSIDE, pixels, nest=True, lonlat=True)
    )
    np.testing.assert_array_equal(
        [theta, phi], hp.pix2ang(NSIDE, pixels, nest=True, lonlat=False)
    )
    np.testing.assert_array_equal(gaussian_map.ang2pix(theta, phi), pixels)
    np.testing.assert_array_equal(gaussian_map.ang2pix(lon, lat, lonlat=True), pixels)
    # A single pixel, as numpy.argmax gives it
    assert gaussian_map.ang2pix(*gaussian_map.pix2ang(1234)) == 1234


def test_most_probable_position_of_the_sky_map_is_the_source():
    obspar = make_obspar()
    skymap = SkyMap(obspar, GaussianMapReader(obspar))

    # Without the parameters, the position is taken from the map
    from_map = skymap.getMaximumProbabilityCoordinates()

    source = SkyCoord(RA, DEC, unit="deg")
    assert from_map.separation(source).deg < np.degrees(hp.nside2resol(NSIDE))
    assert skymap.getMaximumProbabilityCoordinates(obspar).separation(source).deg == 0


def test_probability_of_galaxies_in_a_gaussian_sky_map(gaussian_map):
    obspar = make_obspar()
    skymap = SkyMap(obspar, GaussianMapReader(obspar))
    galaxies = Table(
        {
            "RAJ2000": [RA, RA + 3.0, RA + 150.0],
            "DEJ2000": [DEC, DEC - 2.0, 40.0],
            "Dist": [50.0, 80.0, 120.0],
        }
    )

    galaxies = skymap.computeGalaxyProbability(galaxies)

    pixels = hp.ang2pix(
        NSIDE, galaxies["RAJ2000"], galaxies["DEJ2000"], nest=True, lonlat=True
    )
    expected = gaussian_map.data[pixels] * hp.nside2pixarea(NSIDE)
    np.testing.assert_allclose(
        u.Quantity(galaxies["dp_dV"]).value, expected, rtol=1e-12
    )
    assert expected[0] > expected[1] > expected[2]
