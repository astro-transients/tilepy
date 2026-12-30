"""Conversion of a localisation image (Fermi-GBM ``glg_locprob_all``) to HEALPix.

The image is a small synthetic one, written to a temporary directory.
"""

from types import SimpleNamespace

import healpy as hp
import numpy as np
import pytest
from astropy.io import fits
from astropy.wcs import WCS

from tilepy.include.MapManagement.MapReader import LocProbMapReader, create_map_reader

NSIDE = 32
# The image is centred close to RA = 0 so that it spans both sides of it
CENTRE_RA, CENTRE_DEC = 1.0, 40.0
IMAGE_SIZE = 60
PIXEL_SIZE = 0.5


def localisation_image():
    """An elongated blob, with the defects the conversion has to clean."""
    y, x = np.mgrid[0:IMAGE_SIZE, 0:IMAGE_SIZE] - (IMAGE_SIZE - 1) / 2
    major, minor = (x + y) / np.sqrt(2), (x - y) / np.sqrt(2)
    image = np.exp(-0.5 * ((major / 9.0) ** 2 + (minor / 4.0) ** 2))
    # Exactly zero far from the centre, as in an image cut at a given level
    image[image < 0.05] = 0.0
    image[3, 5] = np.nan
    image[31, 28] = np.nan
    image[30, 33] = -0.2
    return image


def image_header():
    header = fits.Header()
    header["CTYPE1"] = "RA---TAN"
    header["CTYPE2"] = "DEC--TAN"
    header["CRPIX1"] = (IMAGE_SIZE + 1) / 2
    header["CRPIX2"] = (IMAGE_SIZE + 1) / 2
    header["CRVAL1"] = CENTRE_RA
    header["CRVAL2"] = CENTRE_DEC
    header["CDELT1"] = -PIXEL_SIZE
    header["CDELT2"] = PIXEL_SIZE
    header["CUNIT1"] = "deg"
    header["CUNIT2"] = "deg"
    header["RADESYS"] = "ICRS"
    return header


@pytest.fixture(scope="module")
def locprob_file(tmp_path_factory):
    """The image in the first extension, as in the Fermi-GBM files."""
    path = tmp_path_factory.mktemp("locprob") / "glg_locprob_all_bn240612503_v00.fit"
    image = fits.ImageHDU(localisation_image(), header=image_header(), name="PMAP")
    fits.HDUList([fits.PrimaryHDU(), image]).writeto(path)
    return str(path)


def make_obspar(skymap, nside=NSIDE, mode="locprob"):
    return SimpleNamespace(
        skymap=skymap,
        event_name=None,
        mode=mode,
        nside=nside,
        downloadMaxRetry=0,
        downloadWaitPeriodRetry=0,
    )


def convert_pixel_by_pixel(filename, nside):
    """
    The conversion as it was first written, one pixel of the image at a time.

    Each pixel is added to the HEALPix pixel its centre falls in, and the
    result is normalised to a probability density (integral of 1 over the sky).
    """
    with fits.open(filename) as hdulist:
        hdu = hdulist[1] if hdulist[1].data is not None else hdulist[0]
        data = hdu.data.astype(float)
        wcs = WCS(hdu.header)

    data[np.isnan(data)] = 0.0
    data[data < 0] = 0.0
    total_prob = np.sum(data)
    if total_prob > 0:
        data /= total_prob

    healpix_map = np.zeros(hp.nside2npix(nside))
    ny, nx = data.shape
    for y in range(ny):
        for x in range(nx):
            p = data[y, x]
            if p == 0:
                continue
            world = wcs.pixel_to_world(x, y)
            theta = np.radians(90 - world.dec.deg)
            phi = np.radians(world.ra.deg)
            healpix_map[hp.ang2pix(nside, theta, phi, nest=True)] += p

    healpix_map /= np.sum(healpix_map) * hp.nside2pixarea(nside)
    return healpix_map


@pytest.fixture(scope="module")
def reference(locprob_file):
    return convert_pixel_by_pixel(locprob_file, NSIDE)


def test_conversion_matches_the_pixel_by_pixel_one(locprob_file, reference):
    reader = LocProbMapReader(make_obspar(locprob_file))

    healpix_map = reader.getMap("prob")

    # Several pixels of the image fall in each HEALPix pixel
    assert 50 < np.count_nonzero(reference) < np.count_nonzero(localisation_image()) / 4
    np.testing.assert_array_equal(healpix_map.data == 0, reference == 0)
    np.testing.assert_allclose(healpix_map.data, reference, rtol=1e-13, atol=0)


def test_converted_map_is_a_nested_probability_density(locprob_file):
    reader = LocProbMapReader(make_obspar(locprob_file))

    healpix_map = reader.getMap("prob")

    assert reader.prob_density
    assert not reader.has3D
    assert healpix_map.nside == NSIDE
    assert healpix_map.scheme == "NESTED"
    assert healpix_map.is_nested
    assert healpix_map.data.shape == (hp.nside2npix(NSIDE),)
    assert healpix_map.data.dtype == np.float64
    np.testing.assert_allclose(
        np.sum(healpix_map.data) * hp.nside2pixarea(NSIDE), 1.0, rtol=1e-12
    )
    # The most probable pixel is at the centre of the image
    ra, dec = hp.pix2ang(NSIDE, np.argmax(healpix_map.data), nest=True, lonlat=True)
    separation = hp.rotator.angdist(
        [ra, dec], [CENTRE_RA, CENTRE_DEC], lonlat=True
    ).item()
    assert np.degrees(separation) < np.degrees(hp.nside2resol(NSIDE))
    # and both sides of RA = 0 are covered
    lon = hp.pix2ang(NSIDE, np.flatnonzero(healpix_map.data), nest=True, lonlat=True)[0]
    assert lon.min() < 10 and lon.max() > 350


def test_resolution_is_128_by_default(locprob_file):
    reader = LocProbMapReader(make_obspar(locprob_file, nside=None))

    assert reader.getMap("prob").nside == 128


def test_image_of_the_primary_hdu_is_used_when_the_extension_is_empty(
    tmp_path, reference
):
    path = tmp_path / "glg_locprob_all_primary.fit"
    primary = fits.PrimaryHDU(localisation_image(), header=image_header())
    fits.HDUList([primary, fits.ImageHDU()]).writeto(path)

    reader = LocProbMapReader(make_obspar(str(path)))

    np.testing.assert_allclose(reader.getMap("prob").data, reference, rtol=1e-13)


def test_image_of_a_file_with_a_single_hdu_is_used(tmp_path, reference):
    path = tmp_path / "glg_locprob_all_single.fit"
    fits.PrimaryHDU(localisation_image(), header=image_header()).writeto(path)

    reader = LocProbMapReader(make_obspar(str(path)))

    np.testing.assert_allclose(reader.getMap("prob").data, reference, rtol=1e-13)


def test_file_without_image_is_refused(tmp_path):
    path = tmp_path / "glg_locprob_all_empty.fit"
    fits.HDUList([fits.PrimaryHDU(), fits.ImageHDU()]).writeto(path)

    with pytest.raises(ValueError, match="No image") as error:
        LocProbMapReader(make_obspar(str(path)))

    assert str(path) in str(error.value)


@pytest.mark.parametrize("value", [0.0, -1.0, np.nan])
def test_image_without_probability_is_refused(tmp_path, value):
    # It used to give a map of NaN, without any error
    path = tmp_path / "glg_locprob_all_blank.fit"
    blank = fits.ImageHDU(np.full((8, 8), value), header=image_header())
    fits.HDUList([fits.PrimaryHDU(), blank]).writeto(path)

    with pytest.raises(ValueError, match="positive") as error:
        LocProbMapReader(make_obspar(str(path)))

    assert str(path) in str(error.value)


def test_position_of_the_pixels_of_the_converted_map(locprob_file):
    healpix_map = LocProbMapReader(make_obspar(locprob_file)).getMap("prob")
    pixels = np.array([0, 17, 1234, hp.nside2npix(NSIDE) - 1])

    lon, lat = healpix_map.pix2ang(pixels, lonlat=True)
    theta, phi = healpix_map.pix2ang(pixels)

    expected = hp.pix2ang(NSIDE, pixels, nest=True, lonlat=True)
    np.testing.assert_array_equal([lon, lat], expected)
    np.testing.assert_array_equal(
        [theta, phi], hp.pix2ang(NSIDE, pixels, nest=True, lonlat=False)
    )
    np.testing.assert_array_equal(healpix_map.ang2pix(theta, phi), pixels)
    np.testing.assert_array_equal(healpix_map.ang2pix(lon, lat, lonlat=True), pixels)


def test_only_the_probability_map_is_available(locprob_file):
    reader = LocProbMapReader(make_obspar(locprob_file))

    with pytest.raises(ValueError, match="prob"):
        reader.getMap("distMean")


def test_factory_recognises_the_file_name(locprob_file, reference):
    reader = create_map_reader(make_obspar(locprob_file, mode=None))

    assert isinstance(reader, LocProbMapReader)
    np.testing.assert_allclose(reader.getMap("prob").data, reference, rtol=1e-13)
