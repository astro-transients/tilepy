"""Reading and filtering the galaxy catalogue."""

import numpy as np
import pytest
import synthetic_cases as sc
import tables
from astropy.table import Table

from tilepy.include.PointingTools import (
    FilterGalaxies,
    LoadGalaxies,
    LoadGalaxies_SteMgal,
    _read_catalogue,
)

COLUMNS = ["no_GLADE", "RA", "Dec", "d_L", "B_mag"]


@pytest.fixture(scope="module")
def catalogue(tmp_path_factory):
    return sc.write_galaxy_catalogue(
        tmp_path_factory.mktemp("catalogue") / "galaxies.h5", n_galaxies=1003
    )


def read_whole(path, columns):
    """The table read at once, as it was before."""
    with tables.open_file(str(path), mode="r") as h5file:
        return Table(h5file.root.catalog.read()[columns])


@pytest.mark.parametrize("rows_per_block", [1, 100, 1003, 5000])
def test_blocks_give_the_table_read_at_once(catalogue, rows_per_block):
    expected = read_whole(catalogue, COLUMNS)

    table = _read_catalogue(str(catalogue), COLUMNS, rows_per_block=rows_per_block)

    assert table.colnames == expected.colnames
    assert len(table) == 1003
    for name in COLUMNS:
        assert table[name].dtype == expected[name].dtype
        np.testing.assert_array_equal(table[name], expected[name])


def test_load_galaxies_renames_the_columns(catalogue):
    expected = read_whole(catalogue, COLUMNS + ["mass"])

    galaxies = LoadGalaxies(str(catalogue))
    with_mass = LoadGalaxies_SteMgal(str(catalogue))

    assert galaxies.colnames == ["no_GLADE", "RAJ2000", "DEJ2000", "Dist", "Bmag"]
    assert with_mass.colnames == galaxies.colnames + ["SteMgal"]
    np.testing.assert_array_equal(galaxies["RAJ2000"], expected["RA"])
    np.testing.assert_array_equal(galaxies["Dist"], expected["d_L"])
    np.testing.assert_array_equal(with_mass["SteMgal"], expected["mass"])


def test_empty_catalogue(tmp_path):
    path = sc.write_galaxy_catalogue(tmp_path / "empty.h5", n_galaxies=0)

    galaxies = LoadGalaxies(str(path))

    assert len(galaxies) == 0
    assert galaxies.colnames == ["no_GLADE", "RAJ2000", "DEJ2000", "Dist", "Bmag"]


def test_filter_keeps_the_most_probable_galaxies_in_order():
    catalog = Table({"dp_dV": [0.2, 1.0, 0.05, 0.5, 0.1], "id": [0, 1, 2, 3, 4]})

    kept = FilterGalaxies(catalog, 0.1)

    assert list(kept["id"]) == [1, 3, 0]


@pytest.mark.parametrize("position", [0, 2, 4])
def test_filter_with_a_galaxy_without_probability(position):
    # With the builtin max the result depended on where the NaN was: in the
    # first row every galaxy was dropped
    values = [0.2, 1.0, 0.05, 0.5, 0.1, 0.3]
    values.insert(position, np.nan)
    catalog = Table({"dp_dV": values})

    kept = FilterGalaxies(catalog, 0.1)

    assert list(kept["dp_dV"]) == [1.0, 0.5, 0.3, 0.2]
