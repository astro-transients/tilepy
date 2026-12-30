"""Regression tests for the rasterization of sky maps at a fixed resolution.

Multi-order maps are rasterized by ligo.skymap and single-resolution (flat)
maps with numpy. Both are compared with the generic ``rasterize`` of mhealpy,
which they replace because it loops over the pixels in Python.
"""

from types import SimpleNamespace

import healpy as hp
import mhealpy as mh
import numpy as np
import pytest

from tilepy.include.MapManagement.SkyMap import SkyMap


def make_skymap(raw_map):
    obspar = SimpleNamespace(algorithm="2D", minimumProbCutForCatalogue=0.01)
    reader = SimpleNamespace(getMap=lambda map_type: raw_map)
    return SkyMap(obspar, reader)


@pytest.mark.parametrize("nside", [2, 4, 8, 16])
def test_multiorder_probability_rasterization(nside, monkeypatch):
    raw_map = mh.HealpixMap.moc_from_pixels(
        nside=8, pixels=[0, 1, 2], nest=True, density=True
    )
    raw_map.data[:] = np.arange(1, raw_map.npix + 1)
    raw_map.data[:] /= np.sum(raw_map.data * raw_map.pixarea().value)
    original_density = raw_map.data.copy()
    skymap = make_skymap(raw_map)

    expected_density = raw_map.rasterize(nside=nside, scheme="NESTED").data

    def reject_generic_rasterization(*args, **kwargs):
        raise AssertionError("Multi-order maps should use ligo.skymap rasterization")

    monkeypatch.setattr(raw_map, "rasterize", reject_generic_rasterization)
    density = skymap.getMap("prob_density", nside)
    probability = skymap.getMap("prob", nside)

    np.testing.assert_allclose(density, expected_density, rtol=1e-14, atol=1e-14)
    np.testing.assert_allclose(probability, density * hp.nside2pixarea(nside))
    np.testing.assert_allclose(probability.sum(), 1.0)
    np.testing.assert_array_equal(raw_map.data, original_density)
    assert skymap.getMap("prob_density", nside) is density


@pytest.mark.parametrize("scheme", ["NESTED", "RING"])
def test_fixed_order_map_keeps_existing_rasterization(scheme):
    raw_map = mh.HealpixMap(
        data=np.arange(1, hp.nside2npix(4) + 1, dtype=float),
        scheme=scheme,
        density=True,
    )
    skymap = make_skymap(raw_map)

    np.testing.assert_array_equal(
        skymap.getMap("prob_density", 8),
        raw_map.rasterize(nside=8, scheme=scheme).data,
    )


# (nside of the map, nside requested): merge pixels, split them, or neither
FLAT_RESOLUTIONS = [(8, 4), (8, 2), (16, 1), (4, 4), (4, 8), (2, 8), (1, 16)]


def flat_map(nside, scheme, density=True, dtype=np.float64, seed=3):
    """A single-resolution map of values spread over ten orders of magnitude."""
    rng = np.random.default_rng(seed)
    npix = hp.nside2npix(nside)
    data = rng.uniform(0.1, 1.0, npix) * 10.0 ** rng.integers(-8, 3, npix)
    return mh.HealpixMap(data=data.astype(dtype), scheme=scheme, density=density)


def reject_generic_rasterization(*args, **kwargs):
    raise AssertionError("Flat maps should not go through mhealpy's rasterize")


@pytest.mark.parametrize("scheme", ["NESTED", "RING"])
@pytest.mark.parametrize("nside_in, nside_out", FLAT_RESOLUTIONS)
def test_flat_map_rasterization_matches_mhealpy(
    scheme, nside_in, nside_out, monkeypatch
):
    raw_map = flat_map(nside_in, scheme)
    original = raw_map.data.copy()
    expected = raw_map.rasterize(nside=nside_out, scheme=scheme).data
    skymap = make_skymap(raw_map)

    monkeypatch.setattr(raw_map, "rasterize", reject_generic_rasterization)
    result = skymap.getMap("prob_density", nside_out)

    assert result.shape == (hp.nside2npix(nside_out),)
    assert result.dtype == expected.dtype
    if nside_out >= nside_in:
        # The values are only copied
        np.testing.assert_array_equal(result, expected)
    else:
        np.testing.assert_allclose(result, expected, rtol=1e-14, atol=0)
    np.testing.assert_array_equal(raw_map.data, original)
    assert result is not raw_map.data
    assert skymap.getMap("prob_density", nside_out) is result


@pytest.mark.parametrize("scheme", ["NESTED", "RING"])
@pytest.mark.parametrize("nside_in, nside_out", FLAT_RESOLUTIONS)
def test_flat_density_map_rasterization_matches_healpy(scheme, nside_in, nside_out):
    # A density is averaged over the pixels that are merged, as ud_grade does
    raw_map = flat_map(nside_in, scheme)
    expected = hp.ud_grade(raw_map.data, nside_out, order_in=scheme, order_out=scheme)

    result = make_skymap(raw_map).getMap("prob_density", nside_out)

    np.testing.assert_allclose(result, expected, rtol=1e-14, atol=0)


@pytest.mark.parametrize("scheme", ["NESTED", "RING"])
@pytest.mark.parametrize("nside_in, nside_out", FLAT_RESOLUTIONS)
def test_flat_map_rasterization_keeps_the_total_probability(
    scheme, nside_in, nside_out
):
    raw_map = flat_map(nside_in, scheme)
    raw_map.data[:] /= np.sum(raw_map.data) * hp.nside2pixarea(nside_in)
    skymap = make_skymap(raw_map)

    probability = skymap.getMap("prob", nside_out)

    np.testing.assert_allclose(probability.sum(), 1.0, rtol=1e-13)
    np.testing.assert_array_equal(
        probability,
        skymap.getMap("prob_density", nside_out) * hp.nside2pixarea(nside_out),
    )


@pytest.mark.parametrize("scheme", ["NESTED", "RING"])
@pytest.mark.parametrize("nside_out", [2, 8, 32])
def test_flat_map_rasterization_keeps_the_position_on_the_sky(scheme, nside_out):
    # Independent of any other rasterization: the probability of one pixel
    # has to stay in the direction of that pixel
    nside_in, nest = 8, scheme == "NESTED"
    hot_pixel = 345
    data = np.zeros(hp.nside2npix(nside_in))
    data[hot_pixel] = 1.0
    raw_map = mh.HealpixMap(data=data, scheme=scheme, density=True)

    result = make_skymap(raw_map).getMap("prob_density", nside_out)

    theta, phi = hp.pix2ang(nside_in, hot_pixel, nest=nest)
    assert result[hp.ang2pix(nside_out, theta, phi, nest=nest)] > 0
    nb_expected = max(1, (nside_out // nside_in) ** 2)
    assert np.count_nonzero(result) == nb_expected
    # The pixels that are filled are inside the original one
    theta, phi = hp.pix2ang(nside_out, np.flatnonzero(result), nest=nest)
    if nside_out > nside_in:
        np.testing.assert_array_equal(
            hp.ang2pix(nside_in, theta, phi, nest=nest), hot_pixel
        )


@pytest.mark.parametrize("scheme", ["NESTED", "RING"])
@pytest.mark.parametrize("nside_out", [2, 4, 16])
def test_flat_map_read_from_big_endian_fits_data(scheme, nside_out, monkeypatch):
    # Density maps come out of the FITS reader in the byte order of the file
    raw_map = flat_map(4, scheme, dtype=">f8")
    expected = raw_map.rasterize(nside=nside_out, scheme=scheme).data
    skymap = make_skymap(raw_map)

    monkeypatch.setattr(raw_map, "rasterize", reject_generic_rasterization)
    result = skymap.getMap("prob_density", nside_out)

    assert result.dtype == expected.dtype
    np.testing.assert_allclose(result, expected, rtol=1e-14, atol=0)


@pytest.mark.parametrize("scheme", ["NESTED", "RING"])
@pytest.mark.parametrize("nside_out", [4, 8, 32])
def test_single_precision_flat_map_is_copied_as_mhealpy_does(
    scheme, nside_out, monkeypatch
):
    # The Fermi-GBM maps are in single precision
    raw_map = flat_map(4, scheme, dtype=np.float32)
    expected = raw_map.rasterize(nside=nside_out, scheme=scheme).data
    skymap = make_skymap(raw_map)

    monkeypatch.setattr(raw_map, "rasterize", reject_generic_rasterization)
    result = skymap.getMap("prob_density", nside_out)

    assert result.dtype == expected.dtype
    np.testing.assert_array_equal(result, expected)


@pytest.mark.parametrize("scheme", ["NESTED", "RING"])
def test_single_precision_flat_map_is_merged_by_mhealpy(scheme):
    # mhealpy does not round the sum of single precision pixels the same way
    # in RING and in NESTED ordering: merging them is left to it
    raw_map = flat_map(4, scheme, dtype=np.float32)

    result = make_skymap(raw_map).getMap("prob_density", 2)

    np.testing.assert_array_equal(
        result, raw_map.rasterize(nside=2, scheme=scheme).data
    )


@pytest.mark.parametrize("scheme", ["NESTED", "RING"])
@pytest.mark.parametrize("nside_in, nside_out", [(8, 2), (4, 4), (2, 8)])
def test_histogram_like_flat_map_keeps_mhealpy_rasterization(
    scheme, nside_in, nside_out
):
    # The contents of the pixels are summed or shared, not averaged or copied
    raw_map = flat_map(nside_in, scheme, density=False)

    result = make_skymap(raw_map).getMap("prob_density", nside_out)

    np.testing.assert_array_equal(
        result, raw_map.rasterize(nside=nside_out, scheme=scheme).data
    )
    np.testing.assert_allclose(result.sum(), raw_map.data.sum(), rtol=1e-13)


def test_flat_map_rasterization_with_missing_values():
    # NaN in a pixel propagates to the pixel it is merged into, nothing else
    raw_map = flat_map(8, "RING")
    raw_map.data[100] = np.nan
    expected = raw_map.rasterize(nside=2, scheme="RING").data

    result = make_skymap(raw_map).getMap("prob_density", 2)

    assert np.count_nonzero(np.isnan(result)) == 1
    np.testing.assert_allclose(result, expected, rtol=1e-14, atol=0)
