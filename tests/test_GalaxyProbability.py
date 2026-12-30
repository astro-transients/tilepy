"""
Weight of the galaxies of a catalogue in a sky map.

``SkyMap.computeGalaxyProbability`` multiplied the probability density at the
position of each galaxy by the area of the map pixel the galaxy falls in. In a
multi-order map the pixels are large where the density is low, so the
galaxies far from the maximum got weights too large by powers of 4: the same
localisation gave another ranking of the galaxies depending on how it was
pixelised.
"""

from types import SimpleNamespace

import healpy as hp
import mhealpy as mh
import numpy as np
import pytest
from astropy.table import Table
from scipy.stats import norm

from tilepy.include.MapManagement.SkyMap import SkyMap

NSIDE = 64
# Far from the Galactic plane, where 3D maps are used
SOURCE = (240.0, 20.0)


def multiorder_map(values=None):
    """
    A multi-order map of a 8 deg Gaussian localisation: pixels of NSIDE 64
    around the maximum, larger and larger ones away from it. Filled with the
    probability density, or with ``values`` given per pixel of NSIDE 64.
    """
    npix = hp.nside2npix(NSIDE)
    vec = np.array(hp.pix2vec(NSIDE, np.arange(npix), nest=True)).T
    centre = hp.ang2vec(*SOURCE, lonlat=True)
    distance = np.degrees(np.arccos(np.clip(vec @ centre, -1, 1)))
    prob = np.exp(-0.5 * (distance / 8.0) ** 2)
    prob /= prob.sum()

    moc_map = mh.HealpixMap.adaptive_moc_mesh(
        NSIDE, lambda start, stop: prob[start:stop].sum() > 2e-3, density=True
    )
    ranges = moc_map.pix_rangesets(NSIDE)
    if values is None:
        values = prob / hp.nside2pixarea(NSIDE)
    moc_map.data[:] = [
        values[start:stop].mean()
        for start, stop in zip(ranges["start"], ranges["stop"])
    ]
    return moc_map


def skymap_2d(raw_map):
    obspar = SimpleNamespace(algorithm="2D", minimumProbCutForCatalogue=0.01)
    return SkyMap(obspar, SimpleNamespace(getMap=lambda map_type: raw_map))


def skymap_3d(maps):
    obspar = SimpleNamespace(
        algorithm="3D", minimumProbCutForCatalogue=0.01, distCut=1000.0
    )
    reader = SimpleNamespace(
        getMap=lambda map_type: maps[map_type],
        has3D=True,
        getDistance=lambda: (150.0, 30.0),
    )
    skymap = SkyMap(obspar, reader)
    assert skymap.is3D
    return skymap


@pytest.fixture(scope="module")
def catalogue():
    rng = np.random.default_rng(0)
    n = 20000
    return Table(
        {
            "RAJ2000": rng.uniform(0, 360, n),
            "DEJ2000": np.degrees(np.arcsin(rng.uniform(-1, 1, n))),
            "Dist": rng.uniform(10, 300, n),
        }
    )


def weights(skymap, catalogue):
    return np.asarray(skymap.computeGalaxyProbability(catalogue.copy())["dp_dV"])


def test_the_mesh_of_the_test_map_is_adaptive():
    moc_map = multiorder_map()
    areas = moc_map.pixarea().value

    assert moc_map.is_moc
    assert areas.max() / areas.min() >= 4**4
    assert np.sum(moc_map.data * areas) == pytest.approx(1.0)


def test_weights_do_not_depend_on_the_pixelisation(catalogue):
    moc_map = multiorder_map()
    flat_map = moc_map.rasterize(NSIDE, scheme="NESTED")
    assert not flat_map.is_moc

    from_moc = weights(skymap_2d(moc_map), catalogue)
    from_flat = weights(skymap_2d(flat_map), catalogue)

    np.testing.assert_allclose(from_moc, from_flat, rtol=1e-12)
    # In particular the ranking and the selection of the catalogue are the same
    assert np.array_equal(np.argsort(-from_moc)[:200], np.argsort(-from_flat)[:200])
    assert np.array_equal(
        from_moc > 0.01 * from_moc.max(), from_flat > 0.01 * from_flat.max()
    )


def test_weights_follow_the_density(catalogue):
    moc_map = multiorder_map()
    skymap = skymap_2d(moc_map)
    pix = moc_map.ang2pix(
        0.5 * np.pi - np.deg2rad(catalogue["DEJ2000"]), np.deg2rad(catalogue["RAJ2000"])
    )

    values = weights(skymap, catalogue)

    density = moc_map.data[pix]
    np.testing.assert_allclose(values / values.max(), density / density.max())
    # Galaxies are spread evenly over the sky: their summed weight is in the
    # 90% region in proportion to its probability
    inside = np.isin(pix, skymap.getPixIdArea(0.9))
    assert values[inside].sum() / values.sum() == pytest.approx(0.9, abs=0.03)


def test_fixed_resolution_map_gives_the_probability_of_the_pixel(catalogue):
    flat_map = multiorder_map().rasterize(NSIDE, scheme="NESTED")
    pix = hp.ang2pix(
        NSIDE, catalogue["RAJ2000"], catalogue["DEJ2000"], nest=True, lonlat=True
    )

    values = weights(skymap_2d(flat_map), catalogue)

    # As before: density times the area of the pixel, bit for bit
    expected = flat_map.data[pix] * flat_map.pixarea(pix).value
    assert np.array_equal(values, expected)
    np.testing.assert_allclose(expected, (flat_map.data * hp.nside2pixarea(NSIDE))[pix])


def test_3d_weights_do_not_depend_on_the_pixelisation(catalogue):
    npix = hp.nside2npix(NSIDE)
    rng = np.random.default_rng(2)
    fields = {
        "distMean": rng.uniform(100, 200, npix),
        "distSigma": rng.uniform(20, 40, npix),
        "distNorm": rng.uniform(1e-5, 2e-5, npix),
    }
    moc_maps = {"prob": multiorder_map()}
    moc_maps.update({name: multiorder_map(values) for name, values in fields.items()})
    flat_maps = {
        name: moc_map.rasterize(NSIDE, scheme="NESTED")
        for name, moc_map in moc_maps.items()
    }

    from_moc = weights(skymap_3d(moc_maps), catalogue)
    from_flat = weights(skymap_3d(flat_maps), catalogue)

    np.testing.assert_allclose(from_moc, from_flat, rtol=1e-12)
    pix = hp.ang2pix(
        NSIDE, catalogue["RAJ2000"], catalogue["DEJ2000"], nest=True, lonlat=True
    )
    expected = (
        flat_maps["prob"].data[pix]
        * flat_maps["distNorm"].data[pix]
        * norm(flat_maps["distMean"].data[pix], flat_maps["distSigma"].data[pix]).pdf(
            catalogue["Dist"]
        )
        * hp.nside2pixarea(NSIDE)
    )
    np.testing.assert_allclose(from_flat, expected, rtol=1e-12)
