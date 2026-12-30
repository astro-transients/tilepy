"""Galaxies whose weight cannot be used are left out before any cut or sum."""

import numpy as np
from astropy.table import Table

from tilepy.include.PointingTools import FilterGalaxies, valid_galaxies


def catalogue():
    return Table(
        {
            "no_GLADE": [1, 2, 3, 4, 5, 6],
            "dp_dV": [0.2, -0.5, np.nan, np.inf, 0.0, 0.6],
        }
    )


def test_negative_and_non_finite_weights_are_left_out():
    kept = valid_galaxies(catalogue())
    assert list(kept["no_GLADE"]) == [1, 5, 6]
    # A catalogue without such weights is returned as it is
    assert valid_galaxies(kept) is kept


def test_catalogue_cut_is_relative_to_the_largest_usable_weight():
    # The infinite weight would otherwise set the cut and remove everything
    selected = FilterGalaxies(catalogue(), 0.1)
    assert list(selected["no_GLADE"]) == [6, 1]
    assert list(FilterGalaxies(catalogue(), 0.5)["no_GLADE"]) == [6]
