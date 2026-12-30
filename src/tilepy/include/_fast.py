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
Array helpers for the inner loops of the schedulers.

Internal module. The functions here give the same numbers as the code they
replace; they avoid work that does not depend on the time step, and python
loops over pixels or galaxies.
"""

import healpy as hp
import numpy as np

__all__ = [
    "MARGIN",
    "CoveredPixels",
    "FoVSumCache",
    "mark_covered",
    "separation_deg",
    "sums_in_circles",
    "uncovered",
    "unit_vectors",
    "within_circle",
]

_DEG = np.pi / 180.0
_RAD = 180.0 / np.pi

#: Margin, in radians (2 arcsec), of the selections made with a dot product
#: before an exact test. Rounding of the dot product is many orders of
#: magnitude smaller.
MARGIN = 1e-5


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------


def unit_vectors(lon_deg, lat_deg):
    """Unit vectors, of shape (..., 3), of positions given in degrees."""
    lon = np.asarray(lon_deg, dtype=float) * _DEG
    lat = np.asarray(lat_deg, dtype=float) * _DEG
    clat = np.cos(lat)
    return np.stack((clat * np.cos(lon), clat * np.sin(lon), np.sin(lat)), axis=-1)


def separation_deg(lon1, lat1, lon2, lat2):
    """
    Angular separation, in degrees, between positions given in degrees.

    This is the Vincenty formula with the operations of
    ``astropy.coordinates.angular_separation`` in the same order, so the
    result equals ``SkyCoord(lon1, lat1).separation(SkyCoord(lon2, lat2)).deg``
    to the last bit, without building coordinate objects and quantities.
    """
    dlon = (lon2 - lon1) * _DEG
    sdlon = np.sin(dlon)
    cdlon = np.cos(dlon)
    lat1 = lat1 * _DEG
    lat2 = lat2 * _DEG
    slat1 = np.sin(lat1)
    slat2 = np.sin(lat2)
    clat1 = np.cos(lat1)
    clat2 = np.cos(lat2)

    num1 = clat2 * sdlon
    num2 = clat1 * slat2 - slat1 * clat2 * cdlon
    denominator = slat1 * slat2 + clat1 * clat2 * cdlon

    return np.arctan2(np.hypot(num1, num2), denominator) * _RAD


def _cos_reach(radius_deg):
    """Cosine of the radius plus the margin, for a coarse selection."""
    return np.cos(min(np.pi, radius_deg * _DEG + MARGIN))


def within_circle(lon, lat, xyz, centre_lon, centre_lat, radius_deg, subset=None):
    """
    Indices of the positions at most ``radius_deg`` from a centre.

    ``lon``, ``lat`` are the positions in degrees and ``xyz`` their unit
    vectors (see `unit_vectors`). Positions are first selected with a dot
    product and the separation is then computed, with `separation_deg`, only
    for those near the circle. The result is the one of
    ``separation_deg(lon, lat, centre_lon, centre_lat) <= radius_deg``.

    ``subset`` restricts the test to these indices (sorted, as returned by
    ``np.flatnonzero``). Indices are returned in increasing order.
    """
    centre = unit_vectors(centre_lon, centre_lat)
    if subset is None:
        near = np.flatnonzero(xyz @ centre >= _cos_reach(radius_deg))
    else:
        near = subset[xyz[subset] @ centre >= _cos_reach(radius_deg)]
    sep = separation_deg(lon[near], lat[near], centre_lon, centre_lat)
    return near[sep <= radius_deg]


def sums_in_circles(lon, lat, weights, centre_lon, centre_lat, radius_deg):
    """
    Sum of ``weights`` over the positions within ``radius_deg`` of each centre.

    Each sum adds the same values in the same order as
    ``weights[separation <= radius_deg].sum()``.
    """
    lon = np.asarray(lon, dtype=float)
    lat = np.asarray(lat, dtype=float)
    weights = np.asarray(weights)
    centre_lon = np.atleast_1d(centre_lon)
    centre_lat = np.atleast_1d(centre_lat)
    xyz = unit_vectors(lon, lat)

    sums = np.empty(len(centre_lon), dtype=float)
    for k in range(len(centre_lon)):
        inside = within_circle(lon, lat, xyz, centre_lon[k], centre_lat[k], radius_deg)
        sums[k] = weights[inside].sum()
    return sums


# ---------------------------------------------------------------------------
# Pixels that were already observed
# ---------------------------------------------------------------------------


class CoveredPixels:
    """
    The pixels of a HEALPix map covered by the pointings chosen so far.

    The schedulers kept these in a python list that grew with every pointing
    and was searched pixel by pixel. This class holds a boolean mask of the
    map instead, and offers what the code uses of a list (``extend``,
    ``append``, ``in``, ``len``, truth value, iteration and conversion to an
    array), so it can be passed wherever such a list is expected.

    It also keeps the caches of sums over fields of view that depend on the
    covered pixels (see `FoVSumCache`): `add_disc` tells them where the map
    changed, any other modification resets them.

    Parameters
    ----------
    npix : int
        Number of pixels of the map. As a list would, the mask accepts larger
        indices and grows to hold them.
    """

    def __init__(self, npix):
        self.mask = np.zeros(int(npix), dtype=bool)
        self._caches = {}

    @classmethod
    def for_nside(cls, nside):
        return cls(hp.nside2npix(nside))

    # -- modification -------------------------------------------------------

    def _cover(self, pixels):
        pixels = np.asarray(pixels, dtype=np.intp)
        if pixels.size and pixels.max() >= self.mask.size:
            mask = np.zeros(int(pixels.max()) + 1, dtype=bool)
            mask[: self.mask.size] = self.mask
            self.mask = mask
        self.mask[pixels] = True

    def extend(self, pixels):
        self._cover(pixels)
        for cache in self._caches.values():
            cache.invalidate()

    def append(self, pixel):
        self.extend([pixel])

    def add_disc(self, pixels, centre_xyz, radius, nside=None):
        """
        Cover ``pixels``, the pixels of a map of resolution ``nside`` that are
        within ``radius`` (in radians) of ``centre_xyz``.
        """
        self._cover(pixels)
        for cache in self._caches.values():
            if nside is not None and cache.nside == nside:
                cache.invalidate_near(centre_xyz, radius)
            else:
                cache.invalidate()

    # -- queries ------------------------------------------------------------

    def contains(self, pixels):
        """Boolean array telling which of ``pixels`` are covered."""
        pixels = np.asarray(pixels, dtype=np.intp)
        if pixels.size and pixels.max() >= self.mask.size:
            covered = np.zeros(pixels.shape, dtype=bool)
            known = pixels < self.mask.size
            covered[known] = self.mask[pixels[known]]
            return covered
        return self.mask[pixels]

    def uncovered(self, pixels):
        """Those of ``pixels`` that are not covered yet, in the same order."""
        pixels = np.asarray(pixels, dtype=np.intp)
        return pixels[~self.contains(pixels)]

    def __contains__(self, pixel):
        return bool(self.contains(pixel))

    def __len__(self):
        return int(np.count_nonzero(self.mask))

    def __bool__(self):
        return bool(self.mask.any())

    def __iter__(self):
        return iter(np.flatnonzero(self.mask))

    def __array__(self, dtype=None, copy=None):
        pixels = np.flatnonzero(self.mask)
        return pixels if dtype is None else pixels.astype(dtype)

    def __repr__(self):
        return f"<CoveredPixels: {len(self)} of {self.mask.size} pixels>"

    # -- caches -------------------------------------------------------------

    def cache(self, key, factory):
        """The cache stored under ``key``, created with ``factory()`` if new."""
        cache = self._caches.get(key)
        if cache is None:
            cache = self._caches[key] = factory()
        return cache


def uncovered(covered, pixels):
    """
    Those of ``pixels`` that are not in ``covered``, in the same order.

    ``covered`` is a `CoveredPixels` or any sequence of pixel indices.
    """
    if isinstance(covered, CoveredPixels):
        return covered.uncovered(pixels)
    pixels = np.asarray(pixels, dtype=np.intp)
    if len(covered) == 0:
        return pixels
    return pixels[np.isin(pixels, covered, invert=True)]


def mark_covered(covered, pixels, centre_xyz=None, radius=None, nside=None):
    """
    Add ``pixels`` to ``covered`` (a `CoveredPixels` or a list).

    With ``centre_xyz``, ``radius`` (radians) and ``nside``, the pixels are
    those of a disc on a map of that resolution, which lets a `CoveredPixels`
    keep most of its cached sums.
    """
    if isinstance(covered, CoveredPixels) and centre_xyz is not None:
        covered.add_disc(pixels, centre_xyz, radius, nside)
    else:
        covered.extend(pixels)


class FoVSumCache:
    """
    Sums of a map over the uncovered pixels of the FoV of candidate pointings.

    The sum for a candidate only changes when a new pointing covers pixels of
    its field of view, i.e. when their centres are closer than the sum of the
    two radii. Everything else is kept from one time step to the next.

    Parameters
    ----------
    xyz : numpy.ndarray
        Unit vectors of the candidates, of shape (N, 3).
    radius : float
        Radius of the field of view of the candidates, in radians.
    nside : int
        Resolution of the map that is summed.
    """

    def __init__(self, xyz, radius, nside):
        self.xyz = np.asarray(xyz, dtype=float)
        self.radius = float(radius)
        self.nside = nside
        self.value = np.zeros(len(self.xyz), dtype=float)
        self.valid = np.zeros(len(self.xyz), dtype=bool)

    def invalidate(self):
        self.valid[:] = False

    def invalidate_near(self, centre_xyz, radius):
        centre = np.asarray(centre_xyz, dtype=float).reshape(3)
        reach = min(np.pi, self.radius + float(radius) + MARGIN)
        self.valid[self.xyz @ centre >= np.cos(reach)] = False

    def missing(self, indices):
        """Those of the candidates ``indices`` that have no valid sum."""
        return indices[~self.valid[indices]]

    def store(self, index, value):
        self.value[index] = value
        self.valid[index] = True
