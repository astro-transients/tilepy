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
Strength of the geomagnetic field from the IGRF coefficients.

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
    "field_strength",
    "load_model",
]

logger = logging.getLogger(__name__)

#: Reference radius of the IGRF, in km
REFERENCE_RADIUS = 6371.2
# WGS84 ellipsoid: semi-major axis in km and square of the eccentricity
_WGS84_A = 6378.137
_WGS84_E2 = 6.69437999014e-3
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


def _geocentric(lat_deg, alt_km):
    """Geocentric radius (km) and colatitude (rad) of a geodetic position."""
    lat = np.radians(lat_deg)
    sin_lat, cos_lat = np.sin(lat), np.cos(lat)
    prime_vertical = _WGS84_A / np.sqrt(1.0 - _WGS84_E2 * sin_lat**2)
    equatorial = (prime_vertical + alt_km) * cos_lat
    polar = (prime_vertical * (1.0 - _WGS84_E2) + alt_km) * sin_lat
    radius = np.hypot(equatorial, polar)
    return radius, np.arccos(np.clip(polar / radius, -1.0, 1.0))


def field_strength(lat_deg, lon_deg, alt_km, g, h, degree=None):
    """
    Strength of the geomagnetic field.

    Parameters
    ----------
    lat_deg, lon_deg : float or numpy.ndarray
        Geodetic latitude and longitude in degrees.
    alt_km : float or numpy.ndarray
        Height above the WGS84 ellipsoid in km.
    g, h : numpy.ndarray
        Coefficients from `coefficients_at`.
    degree : int, optional
        Largest degree of the expansion used; all of them by default. Degree
        1 is a dipole at the centre of the Earth, which has no South Atlantic
        Anomaly.

    Returns
    -------
    float or numpy.ndarray
        Field strength in nT.
    """
    lat_deg, lon_deg, alt_km = np.broadcast_arrays(
        np.asarray(lat_deg, dtype=float),
        np.asarray(lon_deg, dtype=float),
        np.asarray(alt_km, dtype=float),
    )
    degree = g.shape[0] - 1 if degree is None else min(degree, g.shape[0] - 1)
    radius, colat = _geocentric(lat_deg, alt_km)
    phi = np.radians(lon_deg)
    cos_t = np.cos(colat)
    sin_t = np.maximum(np.sin(colat), 1e-10)  # the poles

    # Schmidt semi-normalised associated Legendre functions and their
    # derivatives with respect to the colatitude, by recurrence
    shape = (degree + 1, degree + 1, *colat.shape)
    P, dP = np.zeros(shape), np.zeros(shape)
    P[0, 0] = 1.0
    for n in range(1, degree + 1):
        factor = 1.0 if n == 1 else np.sqrt(1.0 - 0.5 / n)
        P[n, n] = factor * sin_t * P[n - 1, n - 1]
        dP[n, n] = factor * (sin_t * dP[n - 1, n - 1] + cos_t * P[n - 1, n - 1])
        for m in range(n):
            norm = np.sqrt(n * n - m * m)
            P[n, m] = (2 * n - 1) * cos_t * P[n - 1, m] / norm
            dP[n, m] = (2 * n - 1) * (cos_t * dP[n - 1, m] - sin_t * P[n - 1, m]) / norm
            if n >= 2 and m <= n - 2:
                previous = np.sqrt((n - 1) ** 2 - m * m) / norm
                P[n, m] -= previous * P[n - 2, m]
                dP[n, m] -= previous * dP[n - 2, m]

    # B = -grad V, in the radial, southward and eastward directions
    b_r = np.zeros(colat.shape)
    b_theta = np.zeros(colat.shape)
    b_phi = np.zeros(colat.shape)
    ratio = REFERENCE_RADIUS / radius
    for n in range(1, degree + 1):
        scale = ratio ** (n + 2)
        for m in range(n + 1):
            cos_m, sin_m = np.cos(m * phi), np.sin(m * phi)
            along = g[n, m] * cos_m + h[n, m] * sin_m
            b_r += (n + 1) * scale * along * P[n, m]
            b_theta -= scale * along * dP[n, m]
            if m:
                across = g[n, m] * sin_m - h[n, m] * cos_m
                b_phi += scale * m * across * P[n, m] / sin_t
    strength = np.sqrt(b_r**2 + b_theta**2 + b_phi**2)
    return strength if strength.ndim else float(strength)
