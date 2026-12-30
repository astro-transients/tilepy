"""Maps given by HealpixMapReader for the layouts of HEALPix FITS files in use.

The expected maps are read with mhealpy, one column at a time, and converted
with the rules of the reader: the probability becomes a density per steradian
and the distance layers are in Mpc and Mpc^-2. The files are small synthetic
ones, written to a temporary directory.
"""

from types import SimpleNamespace

import astropy.units as u
import healpy as hp
import mhealpy as mh
import numpy as np
import pytest
import synthetic_cases as sc
from astropy.io import fits

from tilepy.include.MapManagement.MapReader import HealpixMapReader
from tilepy.include.MapManagement.SkyMap import SkyMap

MAP_TYPES = ["prob", "distMean", "distSigma", "distNorm"]
TARGET_UNITS = {
    "prob": u.Unit("sr^-1"),
    "distMean": u.Mpc,
    "distSigma": u.Mpc,
    "distNorm": u.Unit("Mpc^-2"),
}


def make_obspar(skymap):
    return SimpleNamespace(
        skymap=str(skymap),
        event_name=None,
        mode=None,
        downloadMaxRetry=0,
        downloadWaitPeriodRetry=0,
    )


def write_table(path, columns, ordering, cards=None):
    """Write a HEALPix table; ``columns`` are (name, format, unit, array)."""
    table = fits.BinTableHDU.from_columns(
        [
            fits.Column(name=name, format=fmt, unit=unit, array=array)
            for name, fmt, unit, array in columns
        ]
    )
    table.header["PIXTYPE"] = "HEALPIX"
    table.header["ORDERING"] = ordering
    table.header["COORDSYS"] = "C"
    table.header["INDXSCHM"] = "EXPLICIT" if ordering == "NUNIQ" else "IMPLICIT"
    table.header.update(cards or {})
    fits.HDUList([fits.PrimaryHDU(), table]).writeto(path)
    return path


def distance_layers(rng, size):
    return [
        ("DISTMU", "D", "Mpc", rng.uniform(50.0, 400.0, size)),
        ("DISTSIGMA", "D", "Mpc", rng.uniform(5.0, 80.0, size)),
        ("DISTNORM", "D", "Mpc-2", rng.uniform(1e-6, 1e-4, size)),
    ]


def write_multiorder(path):
    """A multi-order (NUNIQ) 3D map, as distributed for gravitational waves."""
    rng = np.random.default_rng(11)
    # Pixel 0 of nside 1 is split in four, and its first child in four again
    uniq = np.concatenate(
        [
            4 * 4**2 + np.arange(4),
            4 * 2**2 + np.arange(1, 4),
            4 * 1**2 + np.arange(1, 12),
        ]
    )
    # The order of the rows is not the order of the pixels on the sky
    uniq = rng.permutation(uniq)
    area = hp.nside2pixarea(mh.uniq2nside(uniq))
    density = rng.uniform(0.1, 1.0, uniq.size)
    density /= np.sum(density * area)
    columns = [
        ("UNIQ", "K", None, uniq),
        ("PROBDENSITY", "D", "sr-1", density),
        *distance_layers(rng, uniq.size),
    ]
    cards = {"OBJECT": "MOC3D", "DISTMEAN": 123.4, "DISTSTD": 45.6}
    return write_table(path, columns, "NUNIQ", cards)


def write_ring_density(path):
    """A flat RING map of probability density in deg^-2, distances in kpc."""
    rng = np.random.default_rng(12)
    npix = hp.nside2npix(4)
    density = rng.uniform(0.1, 1.0, npix)
    density /= np.sum(density) * hp.nside2pixarea(4, degrees=True)
    columns = [
        ("PROBDENSITY", "D", "deg-2", density),
        ("DISTMU", "D", "kpc", rng.uniform(5e4, 4e5, npix)),
        ("DISTSIGMA", "D", "kpc", rng.uniform(5e3, 8e4, npix)),
        ("DISTNORM", "D", "kpc-2", rng.uniform(1e-12, 1e-10, npix)),
    ]
    cards = {"NSIDE": 4, "DISTMEAN": 150.0, "DISTSTD": 30.0}
    return write_table(path, columns, "RING", cards)


def write_gbm_like(path):
    """Two single-precision vector columns without units, as Fermi-GBM maps."""
    rng = np.random.default_rng(13)
    npix = hp.nside2npix(8)
    prob = rng.uniform(0.0, 1.0, npix).astype(np.float32)
    prob /= prob.sum()
    columns = [
        ("PROBABILITY", "64E", None, prob.reshape(-1, 64)),
        ("SIGNIFICANCE", "64E", None, rng.uniform(0, 1, (npix // 64, 64))),
    ]
    return write_table(path, columns, "NESTED", {"NSIDE": 8, "OBJECT": "GRB240612503"})


def write_icecube_like(path):
    """A single column named T, as the first IceCube maps."""
    rng = np.random.default_rng(14)
    prob = rng.uniform(0.0, 1.0, hp.nside2npix(4))
    prob /= prob.sum()
    return write_table(path, [("T", "D", None, prob)], "NESTED", {"NSIDE": 4})


def write_flat_2d(path):
    return sc.write_skymap(path, nside=16)


def write_flat_3d(path):
    return sc.write_skymap(path, nside=16, is3D=True)


WRITERS = {
    "flat_2d": write_flat_2d,
    "flat_3d": write_flat_3d,
    "multiorder_3d": write_multiorder,
    "ring_density_3d": write_ring_density,
    "gbm_like": write_gbm_like,
    "icecube_like": write_icecube_like,
}
HAS_3D = {"flat_3d", "multiorder_3d", "ring_density_3d"}
IS_DENSITY = {"multiorder_3d", "ring_density_3d"}


@pytest.fixture(scope="module")
def skymap_files(tmp_path_factory):
    directory = tmp_path_factory.mktemp("healpix_maps")
    return {
        name: str(writer(directory / f"{name}.fits"))
        for name, writer in WRITERS.items()
    }


def expected_map(reader, map_type):
    """Read one column with mhealpy and convert it as the reader has to."""
    field_id, unit, is_density = {
        "prob": (reader.id_prob, reader.unit_prob, reader.prob_density),
        "distMean": (reader.id_dist_mean, reader.unit_dist_mean, False),
        "distSigma": (reader.id_dist_sigma, reader.unit_dist_sigma, False),
        "distNorm": (reader.id_dist_norm, reader.unit_dist_norm, False),
    }[map_type]
    expected = mh.HealpixMap.read_map(
        reader.skymap_filename,
        field=field_id - reader.offset_column,
        hdu=reader.id_hdu_map,
        density=is_density,
    )
    quantity = expected.data * unit
    if map_type == "prob" and not is_density:
        quantity = quantity / expected.pixarea()
        expected.density(True, update=False)
    return expected, quantity.to_value(TARGET_UNITS[map_type])


@pytest.mark.parametrize("name", sorted(WRITERS))
def test_maps_are_the_columns_of_the_file(skymap_files, name):
    reader = HealpixMapReader(make_obspar(skymap_files[name]))

    assert reader.has3D == (name in HAS_3D)
    assert reader.prob_density == (name in IS_DENSITY)

    for map_type in MAP_TYPES if reader.has3D else ["prob"]:
        expected, expected_data = expected_map(reader, map_type)

        raw_map = reader.getMap(map_type)

        assert isinstance(raw_map, mh.HealpixMap)
        np.testing.assert_array_equal(raw_map.data, expected_data)
        assert raw_map.data.dtype == expected_data.dtype
        assert raw_map.data.shape == (expected.npix,)
        assert raw_map.scheme == expected.scheme
        assert raw_map.is_moc == expected.is_moc
        assert raw_map.nside == expected.nside
        assert raw_map.coordsys == expected.coordsys
        assert raw_map.unit == TARGET_UNITS[map_type]
        assert raw_map.density() == (map_type == "prob")
        if expected.is_moc:
            np.testing.assert_array_equal(raw_map.uniq, expected.uniq)


@pytest.mark.parametrize("name", sorted(WRITERS))
def test_probability_density_integrates_to_one(skymap_files, name):
    reader = HealpixMapReader(make_obspar(skymap_files[name]))

    density = reader.getMap("prob")

    total = np.sum(density.data * density.pixarea().value)
    np.testing.assert_allclose(total, 1.0, rtol=1e-6)


def test_probability_per_pixel_is_divided_by_the_pixel_area(skymap_files):
    reader = HealpixMapReader(make_obspar(skymap_files["flat_2d"]))

    density = reader.getMap("prob")

    prob = sc.elongated_probability(16, 12.0, 2.5)
    assert density.scheme == "NESTED"
    np.testing.assert_allclose(density.data, prob / hp.nside2pixarea(16), rtol=1e-14)


def test_units_of_the_file_are_converted(skymap_files):
    reader = HealpixMapReader(make_obspar(skymap_files["ring_density_3d"]))
    with fits.open(skymap_files["ring_density_3d"]) as hdulist:
        table = hdulist[1].data
        density = np.array(table["PROBDENSITY"])
        dist_mu = np.array(table["DISTMU"])
        dist_norm = np.array(table["DISTNORM"])

    assert reader.getMap("prob").scheme == "RING"
    np.testing.assert_allclose(
        reader.getMap("prob").data, density * (180 / np.pi) ** 2, rtol=1e-14
    )
    np.testing.assert_allclose(
        reader.getMap("distMean").data, dist_mu / 1e3, rtol=1e-14
    )
    np.testing.assert_allclose(
        reader.getMap("distNorm").data, dist_norm * 1e6, rtol=1e-14
    )


def flat_probability(seed=21, nside=4):
    prob = np.random.default_rng(seed).uniform(0.0, 1.0, hp.nside2npix(nside))
    return prob / prob.sum()


@pytest.mark.parametrize("column", ["TEMPERATURE", "I_STOKES", "PDF"])
def test_single_column_is_the_probability_whatever_its_name(tmp_path, column):
    prob = flat_probability()
    path = write_table(
        tmp_path / "map.fits", [(column, "D", None, prob)], "RING", {"NSIDE": 4}
    )

    reader = HealpixMapReader(make_obspar(path))

    assert not reader.has3D
    assert not reader.prob_density
    density = reader.getMap("prob")
    assert density.scheme == "RING"
    np.testing.assert_allclose(density.data, prob / hp.nside2pixarea(4), rtol=1e-14)


def test_single_column_of_any_name_keeps_its_unit(tmp_path):
    density = flat_probability() / hp.nside2pixarea(4)
    columns = [("LOCALISATION", "D", "sr-1", density)]
    path = write_table(tmp_path / "map.fits", columns, "NESTED", {"NSIDE": 4})

    reader = HealpixMapReader(make_obspar(path))

    assert reader.prob_density
    np.testing.assert_allclose(reader.getMap("prob").data, density, rtol=1e-14)


def test_file_without_a_probability_column_is_refused(tmp_path):
    prob = flat_probability()
    columns = [("SIGNAL", "D", None, prob), ("BACKGROUND", "D", None, prob)]
    path = write_table(tmp_path / "map.fits", columns, "NESTED", {"NSIDE": 4})

    with pytest.raises(ValueError, match="probability") as error:
        HealpixMapReader(make_obspar(path))

    assert "SIGNAL" in str(error.value)
    assert "BACKGROUND" in str(error.value)


def test_probability_density_column_without_unit_is_per_steradian(tmp_path):
    # Multi-order: with pixels of different sizes a density taken for a
    # probability per pixel gives another map, not only another normalisation
    multiorder = write_multiorder(tmp_path / "with_unit.fits")
    with fits.open(multiorder) as hdulist:
        table = hdulist[1].data
        columns = [
            ("UNIQ", "K", None, np.array(table["UNIQ"])),
            ("PROBDENSITY", "D", None, np.array(table["PROBDENSITY"])),
        ]
    path = write_table(tmp_path / "without_unit.fits", columns, "NUNIQ")

    reader = HealpixMapReader(make_obspar(path))

    assert reader.prob_density
    np.testing.assert_array_equal(
        reader.getMap("prob").data,
        HealpixMapReader(make_obspar(multiorder)).getMap("prob").data,
    )


@pytest.mark.parametrize("column", ["PROB", "PROBABILITY", "T"])
def test_probability_column_without_unit_is_per_pixel(tmp_path, column):
    prob = flat_probability()
    path = write_table(
        tmp_path / "map.fits", [(column, "D", None, prob)], "NESTED", {"NSIDE": 4}
    )

    reader = HealpixMapReader(make_obspar(path))

    assert not reader.prob_density
    np.testing.assert_allclose(
        reader.getMap("prob").data, prob / hp.nside2pixarea(4), rtol=1e-14
    )


def test_unit_unknown_of_the_healpix_library_is_no_unit(tmp_path):
    # The HEALPix C++ and Fortran tools write TUNIT = 'unknown'
    prob = flat_probability()
    rng = np.random.default_rng(5)
    columns = [
        ("PROB", "D", "unknown", prob),
        ("DISTMU", "D", "unknown", rng.uniform(50.0, 400.0, prob.size)),
        ("DISTSIGMA", "D", "unknown", rng.uniform(5.0, 80.0, prob.size)),
        ("DISTNORM", "D", "unknown", rng.uniform(1e-6, 1e-4, prob.size)),
    ]
    path = write_table(tmp_path / "map.fits", columns, "NESTED", {"NSIDE": 4})

    reader = HealpixMapReader(make_obspar(path))

    assert reader.has3D
    assert not reader.prob_density
    np.testing.assert_allclose(
        reader.getMap("prob").data, prob / hp.nside2pixarea(4), rtol=1e-14
    )
    np.testing.assert_array_equal(reader.getMap("distMean").data, columns[1][3])
    assert reader.getMap("distNorm").unit == u.Unit("Mpc^-2")


def test_pixels_without_a_valid_probability_are_empty(tmp_path, caplog):
    prob = flat_probability()
    valid = prob.copy()
    prob[[17, 80]] = np.nan
    prob[101] = np.inf
    valid[[17, 80, 101]] = 0.0
    columns = [("PROBABILITY", "D", None, prob)]
    path = write_table(tmp_path / "map.fits", columns, "NESTED", {"NSIDE": 4})
    obspar = make_obspar(path)
    obspar.algorithm = "2D"
    obspar.minimumProbCutForCatalogue = 0.01

    with caplog.at_level("WARNING"):
        density = HealpixMapReader(obspar).getMap("prob")

    np.testing.assert_allclose(density.data, valid / hp.nside2pixarea(4), rtol=1e-14)
    assert "3 pixels" in caplog.text
    # One such pixel used to make the localisation region empty
    skymap = SkyMap(obspar, HealpixMapReader(obspar))
    region = skymap.getPixIdArea(0.9)
    assert 100 < region.size < prob.size
    assert not np.isin([17, 80, 101], region).any()
    assert skymap.getArea(0.9).value > 0


def test_distance_layers_keep_their_infinite_values(tmp_path):
    # ligo.skymap stores DISTMU = inf where there is no distance information
    prob = flat_probability()
    dist_mu = np.full(prob.size, 100.0)
    dist_mu[:50] = np.inf
    columns = [
        ("PROB", "D", "pix-1", prob),
        ("DISTMU", "D", "Mpc", dist_mu),
        ("DISTSIGMA", "D", "Mpc", np.full(prob.size, 20.0)),
        ("DISTNORM", "D", "Mpc-2", np.full(prob.size, 1e-4)),
    ]
    path = write_table(tmp_path / "map.fits", columns, "NESTED", {"NSIDE": 4})

    reader = HealpixMapReader(make_obspar(path))

    np.testing.assert_array_equal(reader.getMap("distMean").data, dist_mu)


def test_distance_of_the_event_is_in_the_header(skymap_files):
    reader = HealpixMapReader(make_obspar(skymap_files["multiorder_3d"]))

    assert reader.getDistance() == (123.4, 45.6)


def test_unknown_or_missing_maps_are_refused(skymap_files):
    reader = HealpixMapReader(make_obspar(skymap_files["flat_2d"]))

    with pytest.raises(ValueError, match="Unknown or unsupported map type"):
        reader.getMap("significance")
    with pytest.raises(ValueError, match="not available"):
        reader.getMap("distMean")
    with pytest.raises(ValueError, match="No distance information"):
        reader.getDistance()


@pytest.mark.parametrize(
    "name, map_type",
    [
        ("multiorder_3d", "prob"),
        ("multiorder_3d", "distMean"),
        ("flat_3d", "distNorm"),
        ("icecube_like", "prob"),
    ],
)
def test_each_call_gives_an_independent_map(skymap_files, name, map_type):
    reader = HealpixMapReader(make_obspar(skymap_files[name]))

    first = reader.getMap(map_type)
    reference = first.data.copy()
    first.data[:] = -1.0
    second = reader.getMap(map_type)

    assert second is not first
    np.testing.assert_array_equal(second.data, reference)


@pytest.fixture
def opened_files(monkeypatch):
    """The FITS files opened during the test, by the reader or by mhealpy."""
    opened = []
    fits_open = fits.open

    def recording_open(*args, **kwargs):
        hdulist = fits_open(*args, **kwargs)
        opened.append(hdulist)
        return hdulist

    monkeypatch.setattr(fits, "open", recording_open)
    return opened


def is_closed(hdulist):
    return hdulist.fileinfo(0)["file"].closed


@pytest.mark.parametrize("name", ["flat_3d", "multiorder_3d"])
def test_file_is_read_once_for_the_four_maps(skymap_files, opened_files, name):
    reader = HealpixMapReader(make_obspar(skymap_files[name]))
    assert len(opened_files) == 1  # the headers

    for map_type in MAP_TYPES:
        reader.getMap(map_type)

    # One more for the table, instead of one for each column
    assert len(opened_files) == 2


def test_reader_does_not_keep_the_file_open(skymap_files, opened_files):
    reader = HealpixMapReader(make_obspar(skymap_files["flat_3d"]))
    assert all(is_closed(hdulist) for hdulist in opened_files)

    maps = [reader.getMap(map_type) for map_type in MAP_TYPES]

    assert len(maps) == 4
    assert all(is_closed(hdulist) for hdulist in opened_files)


def test_table_can_be_released_and_is_read_again_on_demand(skymap_files, opened_files):
    reader = HealpixMapReader(make_obspar(skymap_files["multiorder_3d"]))
    before = reader.getMap("prob")

    reader.clearCache()
    after = reader.getMap("distSigma"), reader.getMap("prob")

    assert len(opened_files) == 3
    np.testing.assert_array_equal(after[1].data, before.data)
    np.testing.assert_array_equal(after[1].uniq, before.uniq)


def test_maps_are_served_from_memory_once_the_table_is_read(tmp_path):
    path = write_flat_3d(tmp_path / "bayestar.fits")
    reader = HealpixMapReader(make_obspar(path))
    prob = reader.getMap("prob")
    expected = prob.data.copy()

    # Blank the end of the table, where the last pixels are
    with open(path, "r+b") as file:
        file.seek(-2880, 2)
        file.write(bytes(2880))

    np.testing.assert_array_equal(prob.data, expected)
    np.testing.assert_array_equal(reader.getMap("prob").data, expected)
    assert np.all(reader.getMap("distNorm").data == 1e-4)


@pytest.mark.parametrize("algorithm, is3D", [("2D", False), ("3D", True)])
def test_skymap_reads_the_file_once_and_releases_the_table(
    tmp_path, opened_files, algorithm, is3D
):
    skymap_file = write_flat_3d(tmp_path / "synthetic_3d.fits")
    config = sc.write_config(tmp_path / "config.ini", algorithm=algorithm)
    obspar = sc.make_obspar(config, skymap_file, tmp_path)
    reader = HealpixMapReader(obspar)

    skymap = SkyMap(obspar, reader)

    assert skymap.is3D == is3D
    assert len(opened_files) == 2
    assert all(is_closed(hdulist) for hdulist in opened_files)
    # The SkyMap holds the maps: the reader does not keep a second copy of
    # the table, it reads the file again if it is asked for a map
    np.testing.assert_array_equal(
        reader.getMap("prob").data, skymap.raw_map_prob_density.data
    )
    assert len(opened_files) == 3
