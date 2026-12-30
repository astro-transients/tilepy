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

import functools

import healpy as hp
import numpy as np
from astropy import units as u
from astropy.coordinates import AltAz, SkyCoord, get_body
from astropy.time import Time

__all__ = [
    "BAND",
    "MARGIN",
    "CoveredPixels",
    "FoVSumCache",
    "horizon_coordinates",
    "mark_covered",
    "moon_position",
    "moon_separation_limits",
    "pairs_closer_than",
    "pixel_grid",
    "separation_deg",
    "sums_in_circles",
    "uncovered",
    "unit_vectors",
    "visible_from_ground",
    "within_circle",
    "zenith_direction",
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


def pairs_closer_than(lon1, lat1, lon2, lat2, limit_deg):
    """
    Pairs of positions of two sets that are closer than ``limit_deg``.

    Returns
    -------
    first, second : numpy.ndarray
        Indices in the first and in the second set, such that
        ``SkyCoord(lon1, lat1)[first].separation(SkyCoord(lon2, lat2)[second])``
        is below the limit. The pairs are ordered by ``second``, then
        ``first``, i.e. as a loop over the second set would find them.
    """
    lon1, lat1 = np.asarray(lon1, dtype=float), np.asarray(lat1, dtype=float)
    lon2, lat2 = np.asarray(lon2, dtype=float), np.asarray(lat2, dtype=float)
    xyz2 = unit_vectors(lon2, lat2)
    cos_reach = _cos_reach(limit_deg)

    first, second = [], []
    for index in range(len(lon1)):
        near = np.flatnonzero(
            xyz2 @ unit_vectors(lon1[index], lat1[index]) >= cos_reach
        )
        if near.size:
            separation = separation_deg(
                lon1[index], lat1[index], lon2[near], lat2[near]
            )
            near = near[separation < limit_deg]
            first.append(np.full(near.size, index))
            second.append(near)
    if not first:
        return np.empty(0, dtype=int), np.empty(0, dtype=int)

    first, second = np.concatenate(first), np.concatenate(second)
    order = np.lexsort((first, second))
    return first[order], second[order]


# ---------------------------------------------------------------------------
# Visibility from the ground
# ---------------------------------------------------------------------------

#: Half-width, in degrees, of the band around a cut in which the coordinates
#: are computed with astropy. The quick formulas below neglect that the
#: aberration of light differs between two directions, which is at most twice
#: the constant of aberration, 41 arcsec (0.0114 deg).
BAND = 0.05

_SKY_CACHE = {}


def _sky_cached(kind, time, location, compute):
    """``compute()``, kept for the last time steps and observatories."""
    try:
        key = (
            kind,
            time,
            tuple(float(c.to_value(u.m)) for c in location.to_geocentric()),
        )
        hash(key)
    except TypeError:
        return compute()
    if key not in _SKY_CACHE:
        if len(_SKY_CACHE) >= 256:
            _SKY_CACHE.clear()
        _SKY_CACHE[key] = compute()
    return _SKY_CACHE[key]


def zenith_direction(time, location):
    """Unit vector, in ICRS, of the direction observed at the zenith."""

    def compute():
        frame = AltAz(obstime=time, location=location)
        zenith = SkyCoord(az=0.0 * u.deg, alt=90.0 * u.deg, frame=frame)
        return zenith.transform_to("icrs").cartesian.xyz.value

    return _sky_cached("zenith", time, location, compute)


def moon_position(time, location):
    """
    The Moon seen from ``location``: its horizontal coordinates, and the unit
    vector, in ICRS, of a star that would be observed in the same direction.
    """

    def compute():
        frame = AltAz(obstime=Time(time, scale="utc"), location=location)
        moon = get_body("moon", Time(time, scale="utc")).transform_to(frame)
        direction = SkyCoord(az=moon.az, alt=moon.alt, frame=frame)
        return moon, direction.transform_to("icrs").cartesian.xyz.value

    return _sky_cached("moon", time, location, compute)


def horizon_coordinates(lon, lat, xyz, time, location, alt_cut=None, moon_cuts=None):
    """
    Altitude, and separation from the Moon, of many ICRS positions.

    A transformation to horizontal coordinates for every pixel of a map at
    every time step is what the schedulers spent most of their time on. For a
    selection only the positions close to the cut need it: here the altitude
    is the angle to the direction of the zenith in ICRS, good to 42 arcsec,
    and astropy is used for the positions within `BAND` of a cut. Comparing
    the result with ``alt_cut`` (and ``moon_cuts``) therefore selects exactly
    the positions that astropy selects.

    Parameters
    ----------
    lon, lat : numpy.ndarray
        ICRS right ascension and declination, in degrees.
    xyz : numpy.ndarray
        Their unit vectors, of shape (N, 3) (see `unit_vectors`).
    time : datetime.datetime or astropy.time.Time
        Time of the observation.
    location : astropy.coordinates.EarthLocation
        Position of the observatory.
    alt_cut : float, optional
        Altitude, in degrees, the result will be compared with.
    moon_cuts : float or sequence of float, optional
        Separations from the Moon, in degrees, the result will be compared
        with. Without them the separation is not computed.

    Returns
    -------
    alt : numpy.ndarray
        Altitude in degrees.
    separation : numpy.ndarray or None
        Separation from the Moon in degrees, or None without ``moon_cuts``.
    """
    alt = np.arcsin(np.clip(xyz @ zenith_direction(time, location), -1.0, 1.0)) * _RAD
    if alt_cut is None:
        near = np.zeros(alt.shape, dtype=bool)
    else:
        near = np.abs(alt - alt_cut) < BAND

    separation = None
    if moon_cuts is not None:
        moon, direction = moon_position(time, location)
        separation = np.arccos(np.clip(xyz @ direction, -1.0, 1.0)) * _RAD
        for moon_cut in np.atleast_1d(moon_cuts):
            near |= np.abs(separation - moon_cut) < BAND

    near = np.flatnonzero(near)
    if near.size:
        exact = SkyCoord(
            lon[near], lat[near], frame="icrs", unit=(u.deg, u.deg)
        ).transform_to(AltAz(obstime=time, location=location))
        alt[near] = exact.alt.value
        if separation is not None:
            separation[near] = exact.separation(moon).deg

    return alt, separation


def moon_separation_limits(time, obspar):
    """
    Range of distances to the Moon in which ``obspar`` allows to observe.

    The Moon restricts the pointing directions while it is above
    ``obspar.moonDown``: the distance then has to be between
    ``obspar.minMoonSourceSeparation`` and ``obspar.maxMoonSourceSeparation``.
    These are the conditions `RankingObservationTimes.VisibilityWindow`
    applies to grey time. Whether the observatory observes in grey time at
    all (``obspar.useGreytime``) is for the caller to check.

    Returns
    -------
    tuple of float or None
        Smallest and largest allowed distance in degrees, or None when the
        Moon is down and any direction is allowed.
    """
    moon_down = getattr(obspar, "moonDown", None)
    if moon_down is not None:
        moon, _ = moon_position(time, obspar.location)
        if moon.alt.deg <= moon_down:
            return None
    smallest = getattr(obspar, "minMoonSourceSeparation", None)
    largest = getattr(obspar, "maxMoonSourceSeparation", None)
    return (
        0.0 if smallest is None else float(smallest),
        360.0 if largest is None else float(largest),
    )


def visible_from_ground(lon, lat, xyz, time, obspar):
    """
    Which positions an observatory on the ground can point to at ``time``.

    A position has to be above the altitude given by ``obspar.maxZenith``
    and, if the observatory observes in grey time while the Moon is up, in
    the allowed range of distances to the Moon (`moon_separation_limits`).
    The selection is the one astropy gives (see `horizon_coordinates`).

    Parameters
    ----------
    lon, lat : numpy.ndarray
        ICRS right ascension and declination, in degrees.
    xyz : numpy.ndarray
        Their unit vectors, of shape (N, 3) (see `unit_vectors`).
    time : datetime.datetime or astropy.time.Time
        Time of the observation.
    obspar : ObservationParameters
        Site and visibility parameters.

    Returns
    -------
    numpy.ndarray
        Boolean array, True for the positions that can be observed.
    """
    min_altitude = 90.0 - obspar.maxZenith
    limits = moon_separation_limits(time, obspar) if obspar.useGreytime else None
    alt, separation = horizon_coordinates(
        lon, lat, xyz, time, obspar.location, min_altitude, limits
    )
    visible = alt > min_altitude
    if limits is not None:
        visible &= (separation > limits[0]) & (separation < limits[1])
    return visible


@functools.lru_cache(maxsize=4)
def _pixel_grid(nside, nest):
    theta, phi = hp.pix2ang(nside, np.arange(hp.nside2npix(nside)), nest=nest)
    ra = np.rad2deg(phi)
    dec = np.rad2deg(0.5 * np.pi - theta)
    grid = (ra, dec, unit_vectors(ra, dec))
    for array in grid:
        array.setflags(write=False)
    return grid


def pixel_grid(nside, nest):
    """
    Right ascension, declination (degrees) and unit vectors of all the pixels
    of a HEALPix map. Kept between calls up to NSIDE 512 (120 MB).
    """
    if nside > 512:
        return _pixel_grid.__wrapped__(nside, bool(nest))
    return _pixel_grid(int(nside), bool(nest))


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
