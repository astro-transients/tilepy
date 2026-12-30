# Copyright (C) 2016-2025  tilepy developers
# (Monica Seglar-Arroyo, Halim Ashkar, Fabian Schussler, Mathieu de Bony)
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
#

"""
Coefficients of the International Geomagnetic Reference Field (IGRF).

Used to find the passages of a satellite through the South Atlantic Anomaly,
the region where the field is weakest at a given altitude.
"""

import datetime
import functools
import logging
from pathlib import Path

import numpy as np

__all__ = [
    "IGRFModel",
    "coefficients_at",
    "decimal_year",
    "load_model",
]

logger = logging.getLogger(__name__)

# The secular variation of a model is a prediction for five years
_VALIDITY = 5.0


class IGRFModel:
    """
    The coefficients of an IGRF coefficient file.

    Attributes
    ----------
    years : numpy.ndarray
        The epochs of the main-field models.
    g, h : numpy.ndarray
        Schmidt semi-normalised coefficients in nT, of shape
        (epochs, degree + 1, order + 1).
    sv_g, sv_h : numpy.ndarray
        Predicted change per year after the last epoch, in nT/year.
    """

    def __init__(self, years, g, h, sv_g, sv_h, name=""):
        self.years = years
        self.g = g
        self.h = h
        self.sv_g = sv_g
        self.sv_h = sv_h
        self.name = name
        self._warned = False

    @property
    def degree(self):
        return self.g.shape[1] - 1


@functools.lru_cache(maxsize=4)
def load_model(filename):
    """
    Read an IGRF coefficient file in the text format distributed by IAGA
    (``igrf13coeffs.txt``, ``igrf14coeffs.txt``): one line per coefficient
    with its value at each epoch, followed by the secular variation.
    """
    years = None
    rows = []
    with open(filename, "r") as file:
        for line in file:
            parts = line.split()
            if not parts or parts[0].startswith("#"):
                continue
            if parts[0] == "g/h":
                years = []
                for token in parts[3:]:
                    try:
                        years.append(float(token))
                    except ValueError:  # "2020-25", the secular variation
                        break
                continue
            if parts[0] in ("g", "h"):
                rows.append((parts[0], int(parts[1]), int(parts[2]), parts[3:]))
    if not years or not rows:
        raise ValueError(f"{filename} is not an IGRF coefficient file")

    years = np.array(years)
    degree = max(n for _, n, _, _ in rows)
    shape = (len(years), degree + 1, degree + 1)
    g, h = np.zeros(shape), np.zeros(shape)
    sv_g, sv_h = np.zeros(shape[1:]), np.zeros(shape[1:])
    for kind, n, m, values in rows:
        values = [float(value) for value in values]
        main, sv = (g, sv_g) if kind == "g" else (h, sv_h)
        main[:, n, m] = values[: len(years)]
        if len(values) > len(years):
            sv[n, m] = values[len(years)]
    return IGRFModel(years, g, h, sv_g, sv_h, name=Path(filename).name)


def decimal_year(time):
    """Year with fraction of a `datetime.datetime` (or of a number, unchanged)."""
    if not isinstance(time, datetime.datetime):
        return float(time)
    time = time.replace(tzinfo=None) - (time.utcoffset() or datetime.timedelta(0))
    start = datetime.datetime(time.year, 1, 1)
    end = datetime.datetime(time.year + 1, 1, 1)
    return time.year + (time - start) / (end - start)


def coefficients_at(model, time=None):
    """
    Coefficients ``g, h`` of ``model`` at ``time`` (a datetime or a decimal
    year; None for the last epoch).

    Between two epochs they are interpolated linearly. After the last epoch
    they follow the secular variation of the model, which is a prediction for
    five years: later dates are extrapolated and a warning is logged once.
    """
    if time is None:
        return model.g[-1], model.h[-1]
    year = decimal_year(time)
    years = model.years
    if year >= years[-1]:
        elapsed = year - years[-1]
        if elapsed > _VALIDITY and not model._warned:
            model._warned = True
            logger.warning(
                f"{model.name} is valid until {years[-1] + _VALIDITY:.0f}: the "
                f"geomagnetic field for {year:.1f} is extrapolated. A newer "
                "coefficient file can be set with igrfcoeffs."
            )
        return model.g[-1] + elapsed * model.sv_g, model.h[-1] + elapsed * model.sv_h
    if year <= years[0]:
        return model.g[0], model.h[0]
    i = np.searchsorted(years, year, side="right") - 1
    weight = (year - years[i]) / (years[i + 1] - years[i])
    return (
        model.g[i] + weight * (model.g[i + 1] - model.g[i]),
        model.h[i] + weight * (model.h[i + 1] - model.h[i]),
    )
