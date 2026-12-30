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

##################################################################################################
#                           Low-level tools to schedule tiled observations                     #
##################################################################################################


import csv
import datetime
import functools
import logging
import math
import os
from pathlib import Path

#####################################################################
# Packages
import astropy.coordinates as co
import ephem
import healpy as hp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytz
import tables
from astropy import units as u
from astropy.coordinates import AltAz, Angle, EarthLocation, SkyCoord, get_body
from astropy.table import Table
from astropy.time import Time
from ligo.skymap.postprocess import find_greedy_credible_levels
from pytz import timezone
from skyfield import almanac
from skyfield.api import E, Loader, N, load, wgs84
from skyfield.jpllib import SpiceKernel

from . import _igrf
from ._fast import (
    CoveredPixels,
    FoVSumCache,
    mark_covered,
    separation_deg,
    sums_in_circles,
    uncovered,
    unit_vectors,
    visible_from_ground,
)
from .UserConstraints import EvaluateUserConstraints

__all__ = [
    "ComputePGalinFOV",
    "ComputeProbGalTargeted",
    "ComputeProbPGALIntegrateFoV",
    "ComputeProbability2D",
    "FillSummary",
    "FindMatchingCoords",
    "FindMatchingPixList",
    "GetBestNSIDE",
    "GetExcludedTimeWindows",
    "GetRegionPixGal",
    "GetRegionPixReduced",
    "GetSatelliteName",
    "GetSatellitePositions",
    "GetSatelliteTime",
    "IsSourceInside",
    "LoadEphemeris",
    "LoadGalaxies",
    "LoadGalaxies_SteMgal",
    "LoadPointings",
    "ModifyCatalogue",
    "NextWindowTools",
    "NightDarkObservation",
    "NightDarkObservationwithGreyTime",
    "Observer",
    "PointingOverlapsRegion",
    "SubtractGalaxiesCircle",
    "SubtractPointings",
    "SubtractPointings2D",
    "Tools",
    "TransformPixToRaDec",
    "TransformRADec",
    "TransformRADecToPix",
    "UNIQSkymap_toNested",
    "get_lvk_uniq_maps",
    "getdate",
]

logger = logging.getLogger(__name__)

# Altitude of the Sun in degrees at regular times, per site and block of time.
# Filled and used by Tools._SunIsUp
_SUN_ALT_SAMPLES = {}


class Tools:
    """
    Utility class for astronomical visibility and observing constraints.

    Provides static and class methods for checking darkness/greyness,
    Sun/Moon altitude, twilight, galactic extinction, and other observation-related computations.

    Provides static and class methods for incorporating observational constraints,
    such as darkness/greyness, Sun/Moon altitude, twilight, galactic extinction, and other
    factors relevant to scheduling astronomical observations.


    Most methods require an `obspar` object, which should provide site coordinates and observing thresholds.

    Main functionalities include:
      - Checking if the sky is dark or grey (usable) for observation.
      - Computing Sun/Moon altitude, phase, rise and set times.
      - Determining if a coordinate is inside the Galactic plane.
      - Getting galactic extinction at given coordinates.
      - Checking if a position is within the South Atlantic Anomaly (SAA).
      - Miscellaneous geometric and HEALPix utilities for sky coverage analysis.

    """

    @classmethod
    def IsDarkness(cls, obsTime, obspar):
        """
        Return True if the sky meets the darkness constraints for observation.

        Parameters
        ----------
        obsTime : datetime.datetime
            Time of observation (UTC).
        obspar : object
            Observation parameters.

        Returns
        -------
        bool
            True if darkness constraints are satisfied, False otherwise.

        """

        if Tools._SunIsUp(obsTime, obspar):
            return False

        return not (Tools.MoonAlt(obsTime, obspar) > obspar.moonDown)

    @classmethod
    def IsGreyness(cls, obsTime, obspar):
        """
        Return True if the sky meets the grey-time constraints for observation.

        The Sun has to be below ``sunDown`` and the Moon below ``moonGrey``.
        While the Moon is above ``moonDown``, its phase must not exceed
        ``moonPhase``.

        """

        if Tools._SunIsUp(obsTime, obspar):
            return False
        moonAlt = Tools.MoonAlt(obsTime, obspar)
        if moonAlt > obspar.moonGrey:
            return False
        return not (
            Tools.MoonPhase(obsTime, obspar) > obspar.moonPhase
            and moonAlt > obspar.moonDown
        )

    # The altitude of the Sun is sampled every _SUN_STEP seconds, in blocks of
    # _SUN_BLOCK seconds counted from _EPOCH (see _SunIsUp)
    _SUN_STEP = 600
    _SUN_BLOCK = 21600
    _EPOCH = datetime.datetime(1970, 1, 1)

    @classmethod
    def _SunIsUp(cls, obsTime, obspar):
        """
        Return True if the Sun is above ``obspar.sunDown``.

        The value is that of ``Tools.SunAlt(obsTime, obspar) > obspar.sunDown``.
        One call of SunAlt takes about 10 ms, nearly all of it regardless of the
        number of times, and the schedulers ask for many times of the same
        night. The altitude is therefore computed once per site for blocks of
        six hours, and SunAlt is only called for the times at which these
        samples cannot tell on which side of the limit the Sun is.
        """
        sunDown = obspar.sunDown
        if not isinstance(obsTime, datetime.datetime):
            return bool(Tools.SunAlt(obsTime, obspar) > sunDown)

        # Naive times are UTC, as for astropy
        if obsTime.utcoffset() is None:
            seconds = (obsTime - cls._EPOCH).total_seconds()
        else:
            epoch = cls._EPOCH.replace(tzinfo=datetime.UTC)
            seconds = (obsTime - epoch).total_seconds()
        block, offset = divmod(seconds, cls._SUN_BLOCK)

        key = (obspar.location.value.tobytes(), block)
        samples = _SUN_ALT_SAMPLES.get(key)
        if samples is None:
            start = cls._EPOCH + datetime.timedelta(seconds=block * cls._SUN_BLOCK)
            times = Time(
                [
                    start + datetime.timedelta(seconds=k * cls._SUN_STEP)
                    for k in range(cls._SUN_BLOCK // cls._SUN_STEP + 1)
                ],
                scale="utc",
            )
            frame = AltAz(obstime=times, location=obspar.location)
            samples = get_body("sun", times).transform_to(frame).alt.deg.tolist()
            if len(_SUN_ALT_SAMPLES) >= 256:
                _SUN_ALT_SAMPLES.clear()
            _SUN_ALT_SAMPLES[key] = samples

        position = offset / cls._SUN_STEP
        index = min(int(position), len(samples) - 2)
        before, after = samples[index], samples[index + 1]

        # The altitude changes by less than 15.1 deg per hour, i.e. 1.26 deg in
        # half a step: no crossing between two samples that are both further
        # than that from the limit, on the same side
        if min(before, after) - sunDown > 1.5:
            return True
        if sunDown - max(before, after) > 1.5:
            return False

        # Away from the zenith and the nadir the altitude is smooth: below
        # 46.5 deg its second derivative is less than 10 deg/h^2 and the
        # linear interpolation is off by less than 0.035 deg
        if max(abs(before), abs(after)) <= 45.0:
            altitude = before + (position - index) * (after - before)
            if abs(altitude - sunDown) > 0.1:
                return altitude > sunDown

        return bool(Tools.SunAlt(obsTime, obspar) > sunDown)

    @classmethod
    def MoonPhase(cls, obsTime, obspar):
        """
        Return the phase of the Moon (in percent) at the given time and site.
        """
        moon = ephem.Moon()
        obs = ephem.Observer()
        obs.lon = str(obspar.lon / u.deg)
        obs.lat = str(obspar.lat / u.deg)
        obs.elev = obspar.height / u.m
        obs.date = obsTime  # Requires time in UTC
        moon.compute(obs)

        # print("Phase of the moon = %s percent" % moon.phase)

        return moon.phase

    @classmethod
    def SunAlt(cls, obsTime, obspar):
        """Return the Sun's altitude (in degrees) at the given time and site."""
        sun = get_body("sun", Time(obsTime, scale="utc")).transform_to(
            AltAz(obstime=Time(obsTime, scale="utc"), location=obspar.location)
        )
        # print(Time(obsTime),obsSite.location)
        # print(get_sun(Time(obsTime)))
        # print(sun.alt/u.deg)
        return sun.alt / u.deg

    @classmethod
    def MoonAlt(cls, obsTime, obspar):
        """
        Return the Moon's altitude (in degrees) at the given time and site.
        """
        moon = ephem.Moon()
        obs = ephem.Observer()
        obs.lon = str(obspar.lon / u.deg)
        obs.lat = str(obspar.lat / u.deg)
        obs.elev = obspar.height / u.m
        obs.date = obsTime  # Requires time in UTC
        # print(obs)
        moon.compute(obs)
        # print('Altitude of the moon = ',moon.alt * 180. / np.pi)
        return moon.alt * 180.0 / np.pi

    @classmethod
    def NextSunrise(cls, obsTime, obspar):
        """
        Return the datetime of the next sunrise after the given time at the site.
        """
        sun = ephem.Sun()
        obs = ephem.Observer()
        obs.lon = str(obspar.lon / u.deg)
        obs.lat = str(obspar.lat / u.deg)
        obs.elev = obspar.height / u.m
        obs.date = obsTime  # Requires time in UTC
        # obs.horizon = obspar.horizonSun
        obs.horizon = Angle(obspar.sunDown, u.deg).to_string(unit=u.degree, sep=":")
        sun.compute(obs)
        nextSunrise = (
            obs.next_rising(sun, use_center=True).datetime().replace(tzinfo=pytz.utc)
        )
        return nextSunrise

    @classmethod
    def PreviousSunrise(cls, obsTime, obspar):
        sun = ephem.Sun()
        obs = ephem.Observer()
        obs.lon = str(obspar.lon / u.deg)
        obs.lat = str(obspar.lat / u.deg)
        obs.elev = obspar.height / u.m
        obs.date = obsTime  # Requires time in UTC
        # obs.horizon = obspar.horizonSun
        obs.horizon = Angle(obspar.sunDown, u.deg).to_string(unit=u.degree, sep=":")
        sun.compute(obs)
        previousSunrise = (
            obs.previous_rising(sun, use_center=True)
            .datetime()
            .replace(tzinfo=pytz.utc)
        )
        return previousSunrise

    @classmethod
    def NextSunset(cls, obsTime, obspar):
        sun = ephem.Sun()
        obs = ephem.Observer()
        obs.lon = str(obspar.lon / u.deg)
        obs.lat = str(obspar.lat / u.deg)
        obs.elev = obspar.height / u.m
        obs.date = obsTime  # Requires time in UTC
        # obs.horizon = obspar.horizonSun
        obs.horizon = Angle(obspar.sunDown, u.deg).to_string(unit=u.degree, sep=":")
        sun.compute(obs)
        nextSunset = (
            obs.next_setting(sun, use_center=True).datetime().replace(tzinfo=pytz.utc)
        )
        return nextSunset

    @classmethod
    def PreviousMoonset(cls, obsTime, obspar):
        moon = ephem.Moon()
        obs = ephem.Observer()
        obs.lon = str(obspar.lon / u.deg)
        obs.lat = str(obspar.lat / u.deg)
        obs.elev = obspar.height / u.m
        obs.date = obsTime  # Requires time in UTC
        # obs.horizon = obspar.HorizonMoon
        obs.horizon = Angle(obspar.moonDown, u.deg).to_string(unit=u.degree, sep=":")
        moon.compute()
        previousMoonset = (
            obs.previous_setting(moon, use_center=True)
            .datetime()
            .replace(tzinfo=pytz.utc)
        )
        return previousMoonset

    @classmethod
    def NextMoonset(cls, obsTime, obspar):
        moon = ephem.Moon()
        obs = ephem.Observer()
        obs.lon = str(obspar.lon / u.deg)
        obs.lat = str(obspar.lat / u.deg)
        obs.elev = obspar.height / u.m
        obs.date = obsTime  # Requires time in UTC
        obs.horizon = Angle(obspar.moonDown, u.deg).to_string(unit=u.degree, sep=":")
        moon.compute()
        nextMoonset = (
            obs.next_setting(moon, use_center=True).datetime().replace(tzinfo=pytz.utc)
        )
        return nextMoonset

    @classmethod
    def _TrustingSun(cls, condition, obsTime, obspar):
        """
        Step from ``obsTime`` in minutes until ``condition`` is fulfilled.

        The search goes on until the end of the UTC day of ``obsTime`` and,
        on the day of the next sunrise, until the hour of that sunrise. The
        time at which it stops is returned, whether the condition is fulfilled
        or not.
        """
        time = obsTime
        nextSunrise = None
        while not condition(time, obspar):
            if not (time.hour >= obsTime.hour and time.day == obsTime.day):
                if nextSunrise is None:
                    nextSunrise = Tools.NextSunrise(obsTime, obspar)
                if not (time.hour <= nextSunrise.hour and time.day == nextSunrise.day):
                    break
            time = time + datetime.timedelta(minutes=1)
        return time

    @classmethod
    def TrustingDarknessSun(cls, obsTime, obspar):
        """Step from ``obsTime`` in minutes until it is dark, see ``_TrustingSun``."""
        return Tools._TrustingSun(Tools.IsDarkness, obsTime, obspar)

    @classmethod
    def TrustingGreynessSun(cls, obsTime, obspar):
        """Step from ``obsTime`` in minutes until grey time, see ``_TrustingSun``."""
        return Tools._TrustingSun(Tools.IsGreyness, obsTime, obspar)

    @classmethod
    def CheckWindow(cls, time, obspar):
        MinimalWindowDuration = datetime.timedelta(minutes=obspar.minDuration)
        if (Tools.IsDarkness(time, obspar) is True) and (
            Tools.IsDarkness(time + MinimalWindowDuration, obspar) is True
        ):
            Observe = True
        else:
            Observe = False

        return Observe

    @classmethod
    def CheckWindowGrey(cls, time, obspar):
        MinimalWindowDuration = datetime.timedelta(minutes=obspar.minDuration)
        if (Tools.IsGreyness(time, obspar) is True) and (
            Tools.IsGreyness(time + MinimalWindowDuration, obspar) is True
        ):
            Observe = True
        else:
            Observe = False
        return Observe

    @classmethod
    def GalacticPlaneBorder(cls, coords):
        """
        Return True if the coordinates are inside the Galactic plane region.
        """
        lon = coords.galactic.l.value  # x-coordinate
        lat = coords.galactic.b.value  # y-coordinate
        # print(lon)
        # print(lat)
        YouAreInside = False
        n = 20
        if lat <= 10 and lat >= 0 and lon <= 130:
            n = lat - (1.0 / 13) * lon
        elif lat <= 10 and lat >= 0 and lon >= 240:
            n = lat - (1.0 / 12) * lon + 20
        elif lat >= -10 and lat <= 0 and lon <= 130:
            n = lat + (1.0 / 13) * lon
        elif lat >= -10 and lat <= 0 and lon >= 240:
            n = lat + (1.0 / 12) * lon - 20
        if np.absolute(n) <= 10:
            YouAreInside = True
        return YouAreInside

    @classmethod
    def GetGalacticExtinction(cls, coords, dustmap="SFD", filters="SDSS_r"):
        """
        Return the galactic extinction at the given coordinates.
        """

        # Imported here: nothing else in tilepy needs the dust maps
        from gdpyc import DustMap

        # Extinction = DustMap.ebv(coords)
        extinction = DustMap.extinction(coords, dustmap="SFD", filters="SDSS_r")
        # GasMap.plot_map('HI4PI')
        return extinction

    @classmethod
    def is_in_saa(cls, latitude, longitude):
        """
        Return True if the given latitude and longitude are inside the South Atlantic Anomaly (SAA).
        """

        saa_lat_min = -40.0  # Minimum latitude for the SAA
        saa_lat_max = 0.0  # Maximum latitude for the SAA
        saa_lon_min = -50.0  # Minimum longitude for the SAA
        saa_lon_max = -30.0  # Maximum longitude for the SAA

        # Check if the satellite's position falls within the SAA region
        return (saa_lat_min <= latitude <= saa_lat_max) and (
            saa_lon_min <= longitude <= saa_lon_max
        )

    @classmethod
    def is_in_saa_opt(
        cls, satellite, current_time, threshold_nT, datasetDir, igrfcoeffs=None
    ):
        """
        Whether the geomagnetic field at the position of the satellite is
        weaker than ``threshold_nT``.

        The field is the complete IGRF. At 500 km it is below 21000 nT over
        South America and the South Atlantic, where a satellite at low
        inclination spends 8% of its time.

        Parameters
        ----------
        satellite : skyfield.sgp4lib.EarthSatellite
            The satellite.
        current_time : skyfield.timelib.Time
            Time of the observation; the field is the one of that date.
        threshold_nT : float
            Field strength in nT below which the satellite is taken to be in
            the South Atlantic Anomaly.
        datasetDir : str
            Directory of the IGRF coefficient file.
        igrfcoeffs : str, optional
            Name of the IGRF coefficient file, ``igrf13coeffs.txt`` by default.
        """
        if threshold_nT == 0:
            return False
        geocentric = satellite.at(current_time)
        subpoint = geocentric.subpoint()

        lat = subpoint.latitude.degrees
        lon = subpoint.longitude.degrees
        alt_km = subpoint.elevation.km

        # All the degrees of the IGRF: its first degree alone, a dipole at the
        # centre of the Earth (get_dipole_field), is weakest in a band around
        # the geomagnetic equator and has no South Atlantic Anomaly
        model = _igrf.load_model(
            str(Path(datasetDir) / (igrfcoeffs or "igrf13coeffs.txt"))
        )
        g, h = _igrf.coefficients_at(model, current_time.utc_datetime())
        B_total = _igrf.field_strength(lat, lon, alt_km, g, h)

        logger.debug(
            f"[{satellite.name}] lat: {lat:.2f}, lon: {lon:.2f}, alt: {alt_km:.2f} km, "
            f"magnetic field strength: {B_total:.1f} nT"
        )

        return B_total < threshold_nT

    @classmethod
    def get_regular_polygon_vertices(
        cls, ra_center, dec_center, radius_deg, n_sides, rotation_deg
    ):
        """
        Generate a regular polygon's vertices on the celestial sphere.

        Vertex k lies at an angular distance radius_deg from the centre, on the
        great circle that leaves the centre at the angle
        360 * k / n_sides + rotation_deg, counted from east towards north (a
        position angle of 90 deg minus that angle). This is what
        SkyCoord.directional_offset_by gives, so the polygon has the same size
        on the sky at every declination and stays well defined across RA 0/360
        and around the celestial poles. Without rotation, the first vertex is
        due east of the centre.

        Parameters:
        - ra_center, dec_center: center in degrees
        - radius_deg: angular radius from center to each vertex, between 0 and
          90 degrees
        - n_sides: number of polygon sides, at least 3
        - rotation_deg: optional rotation angle (degrees)

        Returns:
        - vertices (np.ndarray): (N, 3) array of unit vectors
        """
        if n_sides < 3:
            raise ValueError(f"A polygonal FoV needs at least 3 sides, got {n_sides}.")
        if not 0 < radius_deg < 90:
            raise ValueError(
                "The radius of a polygonal FoV must be between 0 and 90 deg, "
                f"got {radius_deg}."
            )

        ra = np.radians(ra_center)
        dec = np.radians(dec_center)
        radius = np.radians(radius_deg)
        angles = np.radians(np.linspace(0, 360, n_sides, endpoint=False) + rotation_deg)

        # Unit vectors of the centre and of the local east and north directions
        # there. At a pole, east and north follow the meridian of ra_center.
        center = np.array(
            [np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]
        )
        east = np.array([-np.sin(ra), np.cos(ra), 0.0])
        north = np.array(
            [-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)]
        )

        directions = np.outer(np.cos(angles), east) + np.outer(np.sin(angles), north)
        return np.cos(radius) * center + np.sin(radius) * directions

    @classmethod
    def points_in_spherical_polygon(cls, vertices, points):
        """
        Tell which points lie inside a convex polygon on the sphere.

        The edges of the polygon are the great-circle arcs between consecutive
        vertices, as in healpy.query_polygon. A point is inside when it lies on
        the inner side of the great circle of every edge, so the test does not
        depend on where RA wraps or on the distance to a pole.

        Parameters:
        - vertices (np.ndarray): (N, 3) unit vectors of the vertices of a
          convex polygon smaller than a hemisphere, in either direction
        - points (np.ndarray): (M, 3) unit vectors

        Returns:
        - inside (np.ndarray): (M,) boolean array, True for the points inside
          the polygon or on one of its edges
        """
        vertices = np.asarray(vertices, dtype=float)
        points = np.atleast_2d(np.asarray(points, dtype=float))

        normals = np.cross(vertices, np.roll(vertices, -1, axis=0))
        normals /= np.linalg.norm(normals, axis=1)[:, None]
        # Turn every edge normal towards the inside of the polygon.
        normals *= np.sign(normals @ vertices.sum(axis=0))[:, None]

        # Sine of the angular distance from each point to each edge great
        # circle, positive on the inner side. The tolerance keeps points that
        # lie on an edge (to rounding) inside, like the <= of the circle test.
        return np.all(points @ normals.T >= -1e-12, axis=1)


def load_igrf_coeffs(filename="igrf13coeffs.txt", year=None):
    """
    Coefficients of an IGRF coefficient file.

    Parameters
    ----------
    filename : str or pathlib.Path
        File in the text format distributed by IAGA, e.g. ``igrf13coeffs.txt``.
    year : datetime.datetime or float, optional
        Date, or decimal year, the coefficients are wanted for. They are
        interpolated between the epochs of the file and follow its secular
        variation after the last one. By default the last epoch of the file.
        (The coefficients of the first epoch, 1900, used to be returned.)

    Returns
    -------
    list of tuple
        ``(n, m, g, h)`` for each degree and order, in nT.
    """
    model = _igrf.load_model(str(filename))
    g, h = _igrf.coefficients_at(model, year)
    return [
        (n, m, float(g[n, m]), float(h[n, m]))
        for n in range(1, model.degree + 1)
        for m in range(n + 1)
    ]


def get_dipole_field(lat_deg, lon_deg, alt_km, coeffs):
    """
    Estimate magnetic field strength using the full IGRF dipole terms (n=1, m=0,1).

    Args:
        lat_deg (float): Geodetic latitude in degrees.
        lon_deg (float): Geodetic longitude in degrees.
        alt_km (float): Altitude above sea level in kilometers.
        coeffs (list): List of IGRF coefficients in (n, m, g, h) format.

    Returns:
        float: Magnetic field magnitude in nanotesla (nT).
    """
    Re = 6371.2  # Earth's mean radius in km
    r = Re + alt_km
    theta = np.radians(90 - lat_deg)  # colatitude in radians
    phi = np.radians(lon_deg)  # longitude in radians

    # Extract dipole coefficients
    g10 = next(g for n, m, g, h in coeffs if n == 1 and m == 0)
    g11 = next(g for n, m, g, h in coeffs if n == 1 and m == 1)
    h11 = next(h for n, m, g, h in coeffs if n == 1 and m == 1)

    # Spherical harmonic terms (simplified for n=1)
    Br = (
        -2
        * (Re / r) ** 3
        * (
            g10 * np.cos(theta)
            + g11 * np.sin(theta) * np.cos(phi)
            + h11 * np.sin(theta) * np.sin(phi)
        )
    )
    Btheta = -((Re / r) ** 3) * (
        g10 * np.sin(theta)
        - g11 * np.cos(theta) * np.cos(phi)
        - h11 * np.cos(theta) * np.sin(phi)
    )
    Bphi = (Re / r) ** 3 * (g11 * np.sin(phi) - h11 * np.cos(phi))  # eastward

    # Total magnetic field strength
    B_total = np.sqrt(Br**2 + Btheta**2 + Bphi**2)
    return B_total


# Planetary ephemeris used to compute the Sun and Moon rising and setting times
EPHEMERIS_NAME = "de440s.bsp"
EPHEMERIS_ENV = "TILEPY_EPHEMERIS"
_EPHEMERIS_CACHE = {}


def LoadEphemeris():
    """
    Load the planetary ephemeris used for the Sun and Moon positions.

    A local copy is used when available, the file is downloaded only if
    needed, and a bundled ephemeris is used when the download is not possible
    (e.g. no or restricted network access). The first available option is used:

    1. the kernel file (``.bsp``) given by the environment variable
       ``TILEPY_EPHEMERIS``;
    2. ``de440s.bsp`` in the current working directory;
    3. ``de440s.bsp`` in ``~/.skyfield/``;
    4. download of ``de440s.bsp`` from JPL into ``~/.skyfield/`` (into the
       current working directory if it is not writable);
    5. the DE421 ephemeris of the optional package ``skyfield-data``
       (``pip install tilepy[offline]``).

    Returns
    -------
    ephemeris : skyfield.jpllib.SpiceKernel
        The ephemeris, opened once per process.

    Raises
    ------
    FileNotFoundError
        If ``TILEPY_EPHEMERIS`` is set but does not point to a file.
    OSError
        If no ephemeris is available locally and the download fails.
    """
    envPath = os.environ.get(EPHEMERIS_ENV)
    homeDir = Path.home() / ".skyfield"
    key = (envPath, str(Path.cwd()), str(homeDir))
    if key in _EPHEMERIS_CACHE:
        return _EPHEMERIS_CACHE[key]

    if envPath:
        path = Path(envPath).expanduser()
        if not path.is_file():
            raise FileNotFoundError(
                f"{EPHEMERIS_ENV} is set to '{envPath}', which is not a file."
            )
        ephemeris = SpiceKernel(str(path))
    else:
        ephemeris = None
        for directory in (Path.cwd(), homeDir):
            path = directory / EPHEMERIS_NAME
            if path.is_file():
                ephemeris = SpiceKernel(str(path))
                break
        if ephemeris is None:
            ephemeris = _DownloadEphemeris(homeDir)

    _EPHEMERIS_CACHE[key] = ephemeris
    return ephemeris


def _DownloadEphemeris(homeDir):
    """Download the ephemeris, or use the one of skyfield-data if not possible."""
    try:
        homeDir.mkdir(parents=True, exist_ok=True)
        directory = homeDir if os.access(homeDir, os.W_OK) else Path.cwd()
    except OSError:
        directory = Path.cwd()

    try:
        return Loader(str(directory))(EPHEMERIS_NAME)
    except OSError as err:
        try:
            from skyfield_data import get_skyfield_data_path
        except ImportError:
            raise OSError(
                f"The ephemeris {EPHEMERIS_NAME} could not be downloaded ({err}). "
                f"Either copy the file to {homeDir}, set the environment variable "
                f"{EPHEMERIS_ENV} to the path of an ephemeris file (.bsp), or "
                "install the bundled ephemeris with 'pip install skyfield-data'."
            ) from err
        path = Path(get_skyfield_data_path()) / "de421.bsp"
        logger.warning(
            f"The ephemeris {EPHEMERIS_NAME} could not be downloaded ({err}). "
            f"Using the DE421 ephemeris of skyfield-data instead: {path}"
        )
        return SpiceKernel(str(path))


class Observer:
    """Class to store information and handle operation related to the observatory used for the observations."""

    # Interval between the altitudes sampled to find risings and settings (days)
    search_step_days = 10 / (24 * 60)

    def __init__(
        self,
        longitude,
        latitude,
        elevation,
        run_duration,
        minimal_run_duration,
        max_sun_altitude,
        max_moon_altitude,
        max_moon_phase,
    ):
        """
        Initialize an Observer instance.

        Parameters
        ----------
        longitude : float
            Longitude of the observatory (degrees).
        latitude : float
            Latitude of the observatory (degrees).
        elevation : float
            Elevation of the observatory (meters).
        run_duration : datetime.timedelta
            Duration of each observing run.
        minimal_run_duration : datetime.timedelta
            Minimum duration for an observing run.
        max_sun_altitude : float
            Maximum allowed altitude of the Sun (degrees).
        max_moon_altitude : float
            Maximum allowed altitude of the Moon (degrees).
        max_moon_phase : float
            Maximum allowed Moon phase (illumination fraction).

        """

        self.eph = LoadEphemeris()
        self.observatory_location = wgs84.latlon(latitude * N, longitude * E, elevation)

        self.max_sun_altitude = max_sun_altitude
        self.max_moon_altitude = max_moon_altitude
        self.max_moon_phase = max_moon_phase

        self.run_duration = run_duration
        self.minimal_run_duration = minimal_run_duration

        # Setup time converter for skyfield
        self.timescale_converter = load.timescale()

    def get_time_window(
        self,
        start_time,
        nb_observation_night,
        excluded_time_windows=None,
        with_duration=False,
    ):
        """
        Calculate the time window for observations.

        Parameters
        ----------
        start_time : datetime.datetime
            Earliest time to start observations. If no timezone is provided, UTC is assumed.
        nb_observation_night : int
            Number of observation nights.
        with_duration : bool, optional
            Return (start, actual minutes) for each run, including shortened runs.
        excluded_time_windows : list, optional
            Time windows without observations, as ``[start, stop]`` pairs
            (see ``veto_time_interval``).

        Returns
        -------
        list of datetime.datetime
            The start times for each run within the valid time range.

        """
        if excluded_time_windows is None:
            excluded_time_windows = []

        # Compute time interval
        if start_time.tzinfo is None:
            zone = timezone("UTC")
            start_time = zone.localize(start_time)
        delta_time_obs = datetime.timedelta(days=nb_observation_night + 1)
        stop_time = start_time + delta_time_obs

        time_interval_sun = self.get_sun_constraint_time_interval(
            start_time, stop_time, nb_observation_night
        )
        time_interval_moon = self.get_moon_constraint_time_interval(
            start_time, stop_time
        )
        valid_time_interval_sun_moon = self.compute_interval_intersection(
            time_interval_sun, time_interval_moon
        )
        if len(excluded_time_windows):
            valid_time_interval = self.veto_time_interval(
                valid_time_interval_sun_moon, excluded_time_windows
            )
        else:
            valid_time_interval = valid_time_interval_sun_moon
        return self.compute_run_start_time(valid_time_interval, with_duration)

    @staticmethod
    def _as_utc_datetime(time):
        """
        Convert a time to a datetime.datetime in UTC.

        ``time`` is a datetime.datetime, an astropy.time.Time or a string
        that astropy can read, such as ``"2025-12-19 01:06:00"``. Times
        without timezone are UTC.
        """
        if isinstance(time, str):
            time = time.strip()
        if not isinstance(time, datetime.datetime):
            try:
                time = Time(time, scale="utc").datetime
            except ValueError as err:
                raise ValueError(
                    f"Cannot read {time!r} as a time, "
                    "the expected format is e.g. '2025-12-19 01:06:00' (UTC)."
                ) from err
        if time.utcoffset() is None:
            return time.replace(tzinfo=datetime.UTC)
        return time.astimezone(datetime.UTC)

    def veto_time_interval(self, time_range_intervals, time_range_exclusion):
        """
        Remove the excluded time windows from the time intervals.

        Parameters
        ----------
        time_range_intervals : list
            The time intervals, as ``[start, stop]`` pairs.
        time_range_exclusion : list
            The time windows to remove, as ``[start, stop]`` pairs. They may
            overlap and need not be sorted.

        Returns
        -------
        list
            The parts of the intervals that are outside of the excluded
            windows, as ``[start, stop]`` pairs of datetime.datetime in UTC.

        Notes
        -----
        Each time is a datetime.datetime, an astropy.time.Time or a string
        such as ``"2025-12-19 01:06:00"``; times without timezone are UTC.

        """
        excluded = sorted(
            [self._as_utc_datetime(window[0]), self._as_utc_datetime(window[1])]
            for window in time_range_exclusion
        )

        clean_range_interval = []
        for time_range in time_range_intervals:
            # ``start`` moves to the end of each excluded window met
            start = self._as_utc_datetime(time_range[0])
            stop = self._as_utc_datetime(time_range[1])
            nb_interval = len(clean_range_interval)

            for excluded_start, excluded_stop in excluded:
                if excluded_stop <= start or excluded_stop <= excluded_start:
                    continue
                if excluded_start >= stop:
                    break
                if excluded_start > start:
                    clean_range_interval.append([start, excluded_start])
                start = excluded_stop
            if start < stop:
                clean_range_interval.append([start, stop])

            if len(clean_range_interval) == nb_interval:
                logger.info(
                    "No time interval survived after removing the vetoed time windows."
                )

        return clean_range_interval

    def compute_interval_intersection(self, time_range_1, time_range_2):
        """
        Compute the intersection of two time ranges.

        Parameters
        ----------
        time_range_1 : list
            The first time range.
        time_range_2 : list
            The second time range.

        Returns
        -------
        list
            The intersection of the two time ranges.

        """

        # Initialisation
        i = j = 0
        n = len(time_range_1)
        m = len(time_range_2)
        intersection_time_intervals = []

        # Loop through all intervals unless one
        # of the interval gets exhausted
        while i < n and j < m:
            # Determine if the intersection of the two currently selected intervals is valid
            # (intervals that only share a bound have no time in common)
            left = max(time_range_1[i][0], time_range_2[j][0])
            right = min(time_range_1[i][1], time_range_2[j][1])
            if left < right:
                intersection_time_intervals.append([left, right])

            # Move to the next interval for the youngest one
            if time_range_1[i][1] < time_range_2[j][1]:
                i += 1
            else:
                j += 1

        return intersection_time_intervals

    def compute_run_start_time(self, valid_time_range, with_duration=False):
        """
        Compute the start times for each run within a valid time range.

        Parameters
        ----------
        valid_time_range : list
            The valid time range.
        with_duration : bool, optional
            Include the actual duration of each exposure in minutes.

        Returns
        -------
        list
            The start times for each run.

        """

        if self.run_duration <= datetime.timedelta(0):
            raise ValueError("Observation duration must be positive")
        runs = []
        for start, stop in valid_time_range:
            while start < stop:
                length = min(stop - start, self.run_duration)
                if length < self.run_duration and length < self.minimal_run_duration:
                    break
                runs.append(
                    (start, length.total_seconds() / 60) if with_duration else start
                )
                start += length
        return runs

    def get_sun_constraint_time_interval(
        self, start_time, stop_time, nb_observation_night
    ):
        """
        Get the time interval for the sun constraint.

        Parameters
        ----------
        start_time : datetime.datetime
            The start time of observations.
        stop_time : datetime.datetime
            The stop time of observations.
        nb_observation_night : int
            The number of observation nights.

        Returns
        -------
        list
            The time interval for the sun constraint.

        """

        rise_time, set_time = self.get_risings_and_settings(
            "sun", self.max_sun_altitude, start_time, stop_time
        )

        time_interval_sun = []
        for i in range(min(nb_observation_night, len(set_time))):
            # No rising follows the last setting when it is the end of the range
            if i < len(rise_time) and set_time[i] < rise_time[i]:
                time_interval_sun.append([set_time[i], rise_time[i]])
            elif i < (len(set_time) - 1):
                time_interval_sun.append([set_time[i], rise_time[i + 1]])
            else:
                continue

        return time_interval_sun

    def get_moon_constraint_time_interval(self, start_time, stop_time):
        """
        Get the time interval for the moon constraint.

        Parameters
        ----------
        start_time : datetime.datetime
            The start time of observations.
        stop_time : datetime.datetime
            The stop time of observations.

        Returns
        -------
        list
            The time interval for the moon constraint.

        """

        rise_time, set_time = self.get_risings_and_settings(
            "moon", self.max_moon_altitude, start_time, stop_time
        )

        # Initialise data for time intervals
        time_interval_moon = []
        tmp_time_interval_moon = []
        i, j = 0, 0
        time_cursor_start_window = start_time
        time_cursor_end_window = start_time

        # Loop over the time to determine valid time window
        while time_cursor_end_window < stop_time:
            # Determine interval range
            time_cursor_start_window = min(rise_time[i], set_time[j])
            time_cursor_end_window = max(rise_time[i], set_time[j])

            # Determine the interval is valid
            valid_interval = False
            if rise_time[i] > set_time[j]:
                valid_interval = True
                j += 1
            else:
                time_middle_window = rise_time[i] + (set_time[j] - rise_time[i]) / 2.0
                valid_interval = (
                    self.get_moon_phase(time_middle_window) < self.max_moon_phase
                )
                i += 1

            # Apply action on the wider interval based on the validity results
            if valid_interval and len(tmp_time_interval_moon) == 0:
                tmp_time_interval_moon.append(time_cursor_start_window)
            elif not valid_interval and len(tmp_time_interval_moon) == 1:
                tmp_time_interval_moon.append(time_cursor_start_window)
                time_interval_moon.append(tmp_time_interval_moon)
                tmp_time_interval_moon = []

        # If the current time interval is open after iteration, close it
        if len(tmp_time_interval_moon) == 1:
            tmp_time_interval_moon.append(time_cursor_end_window)
            time_interval_moon.append(tmp_time_interval_moon)

        return time_interval_moon

    def get_moon_phase(self, observation_time):
        """
        Get the moon phase at a given observation time.

        Parameters
        ----------
        observation_time : datetime.datetime
            The time of observation.

        Returns
        -------
        float
            The moon phase at the given observation time.

        """

        sun, moon, earth = self.eph["sun"], self.eph["moon"], self.eph["earth"]

        return (
            earth.at(self.timescale_converter.from_datetime(observation_time))
            .observe(moon)
            .apparent()
            .fraction_illuminated(sun)
        )

    def get_risings_and_settings(self, celestial_body, horizon, start_time, stop_time):
        """
        Get the rise and set times of a celestial body within a given time range.

        Parameters
        ----------
        celestial_body : str
            The celestial body.
        horizon : float
            The horizon to consider as risen or set (degrees).
        start_time : datetime.datetime
            The start time.
        stop_time : datetime.datetime
            The stop time.

        Returns
        -------
        list of datetime.datetime
            The rise times of the celestial body.
        list of datetime.datetime
            The set times of the celestial body.

        """

        f = almanac.risings_and_settings(
            self.eph,
            self.eph[celestial_body],
            self.observatory_location,
            horizon_degrees=horizon,
        )
        # The search samples the altitude at this interval and misses a rising
        # and a setting that both fall between two samples. The 6 hours of
        # skyfield are longer than a summer night at mid latitudes and than the
        # time the Moon spends above a high limit
        f.step_days = self.search_step_days
        time, rising_indicator = almanac.find_discrete(
            self.timescale_converter.from_datetime(start_time),
            self.timescale_converter.from_datetime(stop_time),
            f,
        )
        if len(time) == 0:
            alt, _az, _distance = (
                (self.observatory_location + self.eph["earth"])
                .at(self.timescale_converter.from_datetime(start_time))
                .observe(self.eph[celestial_body])
                .apparent()
                .altaz()
            )
            if alt.degrees < horizon:
                rise_time = [
                    stop_time,
                ]
                set_time = [
                    start_time,
                ]
            else:
                rise_time = [
                    start_time,
                ]
                set_time = [
                    stop_time,
                ]
        else:
            rise_time = list(time[rising_indicator == 1].utc_datetime())
            set_time = list(time[rising_indicator == 0].utc_datetime())

            # Set the start time and end time as either rise of set time to fully cover the time range
            if rising_indicator[0] == 0:
                rise_time = [
                    start_time,
                ] + rise_time
            else:
                set_time = [
                    start_time,
                ] + set_time
            if rising_indicator[-1] == 1:
                set_time = set_time + [
                    stop_time,
                ]
            else:
                rise_time = rise_time + [
                    stop_time,
                ]

        return rise_time, set_time


######################################################

# Functions related to the Skymap handling

######################################################


def LoadPointings(tpointingFile):
    logger.info(f"Loading pointings from {tpointingFile}")
    # Read the first line of the file to determine column names
    with open(tpointingFile, "r") as f:
        header_line = f.readline().strip()
    # Read the data into a DataFrame
    data = pd.read_csv(
        tpointingFile, delimiter=" ", header=None, names=header_line.split(), skiprows=1
    )
    return data


def getdate(x):
    """
    Bottom-level function that takes a date and prints it in ISO format.

    Parameters
    ----------
    x : datetime.datetime
        The date to be formatted.

    Returns
    -------
    None

    """

    if isinstance(x, datetime.datetime):
        return x
    elif isinstance(x, str):
        return datetime.datetime.strptime(x, "%Y-%m-%d %H:%M:%S")
    else:
        logger.error(f"Something is wrong with the format of the date: {x}")
        return None


def UNIQSkymap_toNested(skymap_fname):
    """
    Load a GW HEALPix skymap from file and compute its uniq map.

    Parameters
    ----------
    skymap_fname : str
        Path to the HEALPix GW skymap file (FITS format).

    Returns
    -------
    dict
        The computed uniq map from the GW skymap.

    """

    sky_tab = Table.read(skymap_fname)
    healpix_skymaps_dict = get_lvk_uniq_maps(sky_tab, "max")
    # prob = healpix_skymaps_dict['PROBDENSITY']
    return healpix_skymaps_dict


def get_lvk_uniq_maps(sky_map, Order, map_names="all"):
    un_inds = sky_map["UNIQ"]

    order = (np.log2(un_inds / 4).astype(int) / 2).astype(int)
    inds = (un_inds - 4 * (np.power(4, order))).astype(int)

    if Order == "max":
        Order = np.max(order)

    Nside = int(2**Order)
    Npix = hp.nside2npix(Nside)

    if map_names == "all":
        keys = ["PROB", "DISTMU", "DISTSIGMA", "DISTNORM"]
    else:
        keys = map_names
    maps = {}

    for k in keys:
        maps[k] = np.zeros(Npix)

    # print np.min(order), np.max(order)

    for ii in range(np.max(order), np.min(order) - 1, -1):
        nside = 2**ii
        npix = hp.nside2npix(nside)
        bl = order == ii

        for k, value in maps.items():
            a = hp.UNSEEN * np.ones(npix)
            if k == "PROB":
                a[inds[bl]] = sky_map["PROBDENSITY"][bl]

            else:
                a[inds[bl]] = sky_map[k][bl]
            if ii == Order:
                bl_ = a != hp.UNSEEN
                value[bl_] += a[bl_]
                del a
            else:
                a_ = hp.ud_grade(
                    a, nside_out=Nside, order_in="Nested", order_out="Nested"
                )
                bl_ = a_ != hp.UNSEEN
                value[bl_] += a_[bl_]
                del a, a_

    maps["PROB"] = (
        maps["PROB"] * (np.pi / 180) ** 2 * hp.nside2pixarea(Nside, degrees=True)
    )
    # print('Total probability is:', maps['PROB'].sum())
    return maps


def exposure_minutes(minutes, obspar, nominal=None):
    """
    Length of an exposure as it is written to a schedule, in minutes.

    A complete exposure has the configured length. One that was shortened (it
    ends at a veto window, at the end of the observing window or, for a
    satellite, at the entry into the South Atlantic Anomaly) is rounded down
    to whole minutes, so that it never runs into what cut it. With
    ``timeResolution = seconds`` the exact length is written instead.

    Parameters
    ----------
    minutes : float
        Time available for the exposure.
    obspar : ObservationParameters
        ``timeResolution`` and ``minDuration`` are used, and ``duration``
        unless ``nominal`` is given.
    nominal : float, optional
        Length of a complete exposure in minutes, ``obspar.duration`` by
        default.

    Returns
    -------
    float
        Length of the exposure in minutes.
    """
    nominal = obspar.duration if nominal is None else nominal
    if minutes >= nominal:
        return float(nominal)
    if getattr(obspar, "timeResolution", "minutes") == "seconds":
        return float(minutes)
    whole = float(math.floor(minutes))
    # A minimum that is not a whole number of minutes is kept
    minimum = getattr(obspar, "minDuration", None) or 0
    return float(minimum) if whole < minimum <= minutes else whole


def _schedule_runs(runs, obspar, with_duration):
    """The runs of `Observer.get_time_window`, with the lengths written to the schedule."""
    if not with_duration:
        return runs
    return [(start, exposure_minutes(minutes, obspar)) for start, minutes in runs]


def NightDarkObservation(time, obspar, with_duration=False):
    """Function that searches for an array of observation times that fulfilled darkness condition and window"""

    obs = Observer(
        longitude=obspar.lon.to_value(u.deg),
        latitude=obspar.lat.to_value(u.deg),
        elevation=obspar.height.to_value(u.m),
        run_duration=datetime.timedelta(minutes=obspar.duration),
        minimal_run_duration=datetime.timedelta(minutes=obspar.minDuration),
        max_sun_altitude=obspar.sunDown,
        max_moon_altitude=obspar.moonDown,
        max_moon_phase=-1.0,
    )
    if obspar.vetoWindowsFile is not None:
        excluded_time_windows = GetExcludedTimeWindows(obspar.vetoWindowsFile)
    else:
        excluded_time_windows = []
    runs = obs.get_time_window(
        start_time=time,
        nb_observation_night=obspar.maxNights,
        excluded_time_windows=excluded_time_windows,
        with_duration=with_duration,
    )
    return _schedule_runs(runs, obspar, with_duration)


def NightDarkObservationwithGreyTime(time, obspar, with_duration=False):
    """Function that searches for an array of observation times that fulfilled darkness condition and window"""
    obs = Observer(
        longitude=obspar.lon.to_value(u.deg),
        latitude=obspar.lat.to_value(u.deg),
        elevation=obspar.height.to_value(u.m),
        run_duration=datetime.timedelta(minutes=obspar.duration),
        minimal_run_duration=datetime.timedelta(minutes=obspar.minDuration),
        max_sun_altitude=obspar.sunDown,
        max_moon_altitude=obspar.moonGrey,
        max_moon_phase=obspar.moonPhase / 100.0,
    )
    if obspar.vetoWindowsFile is not None:
        excluded_time_windows = GetExcludedTimeWindows(obspar.vetoWindowsFile)
    else:
        excluded_time_windows = []
    runs = obs.get_time_window(
        start_time=time,
        nb_observation_night=obspar.maxNights,
        excluded_time_windows=excluded_time_windows,
        with_duration=with_duration,
    )
    return _schedule_runs(runs, obspar, with_duration)


def GetSatelliteName(satellitename, stationsurl):
    stations_url = stationsurl
    satellites = load.tle_file(stations_url)
    # print('Loaded', len(satellites), 'satellites')
    by_name = {sat.name: sat for sat in satellites}
    satellite_name = by_name.get(satellitename)
    return satellite_name


def GetSatelliteTime(satellite_name, t):
    dt = t  # Get the underlying datetime object
    year = dt.year
    month = dt.month
    day = dt.day
    hour = dt.hour
    minute = dt.minute
    second = dt.second + dt.microsecond / 1e6  # Include microseconds
    skyfield_time = _timescale().utc(year, month, day, hour, minute, second)
    return skyfield_time


@functools.lru_cache(maxsize=1)
def _timescale():
    """The skyfield timescale; building one reads its data files."""
    return load.timescale()


def GetSatellitePositions(satellite_name, t):
    geocentric = satellite_name.at(t)
    # Print position in latitude, longitude, altitude
    subpoint = geocentric.subpoint()

    # Get satellite's current position in astronomical units (AU)
    satellitePosition = geocentric.position.km
    satelliteLocation = EarthLocation(
        lat=subpoint.latitude.degrees,
        lon=subpoint.longitude.degrees,
        height=subpoint.elevation.m,
    )
    return satellitePosition, satelliteLocation


def saa_passages(satellite, start, stop, threshold_nT, datasetDir, igrfcoeffs=None):
    """
    Passages of a satellite through the South Atlantic Anomaly.

    The test is the one of `Tools.is_in_saa_opt`: the geomagnetic field at the
    position of the satellite is weaker than ``threshold_nT``. It is made every
    10 seconds between ``start`` and ``stop`` and every second around each
    change, so that the two ends of a passage are known to the second. A
    passage shorter than 10 seconds can fall between two tests.

    Parameters
    ----------
    satellite : skyfield.sgp4lib.EarthSatellite
        The satellite.
    start, stop : datetime.datetime
        The period to search. UTC is assumed if they have no timezone.
    threshold_nT : float
        Field strength in nT below which the satellite is in the SAA. Zero
        disables the test.
    datasetDir : str
        Directory of the IGRF coefficient file.
    igrfcoeffs : str, optional
        Name of the IGRF coefficient file, ``igrf13coeffs.txt`` by default.

    Returns
    -------
    list of (datetime.datetime, datetime.datetime)
        One pair per passage, in time order: the last tested time before the
        satellite enters and the first tested time after it has left. An
        exposure may end at the first and another may start at the second.
        A passage under way at ``start`` or at ``stop`` is cut there.
    """
    start, stop = Observer._as_utc_datetime(start), Observer._as_utc_datetime(stop)
    if not threshold_nT or stop <= start:
        return []
    model = _igrf.load_model(str(Path(datasetDir) / (igrfcoeffs or "igrf13coeffs.txt")))
    # The field changes by about 0.1 nT per day: one set of coefficients
    g, h = _igrf.coefficients_at(model, start + (stop - start) / 2)
    seconds = start.second + start.microsecond / 1e6

    def inside(offsets):
        """Whether the satellite is in the SAA, ``offsets`` seconds after start."""
        flags = np.empty(len(offsets), dtype=bool)
        for first in range(0, len(offsets), 4000):  # bounds the memory
            part = slice(first, first + 4000)
            time = _timescale().utc(
                start.year,
                start.month,
                start.day,
                start.hour,
                start.minute,
                seconds + offsets[part],
            )
            subpoint = satellite.at(time).subpoint()
            field = _igrf.field_strength(
                subpoint.latitude.degrees,
                subpoint.longitude.degrees,
                subpoint.elevation.km,
                g,
                h,
            )
            flags[part] = field < threshold_nT
        return flags

    span = (stop - start).total_seconds()
    coarse = np.append(np.arange(0.0, span, 10.0), span)
    flags = inside(coarse)
    changes = np.flatnonzero(flags[1:] != flags[:-1])
    # Every second between the two tests around each change
    fine = np.unique(
        np.concatenate(
            [np.arange(np.floor(coarse[i]) + 1, coarse[i + 1]) for i in changes]
            or [np.empty(0)]
        )
    )
    fine = fine[~np.isin(fine, coarse)]
    offsets = np.concatenate([coarse, fine])
    order = np.argsort(offsets)
    offsets, flags = offsets[order], np.concatenate([flags, inside(fine)])[order]

    passages = []
    entry = None
    for i, flag in enumerate(flags):
        if flag and entry is None:
            entry = offsets[max(i - 1, 0)]
        elif not flag and entry is not None:
            passages.append((entry, offsets[i]))
            entry = None
    if entry is not None:
        passages.append((entry, span))
    return [
        (
            start + datetime.timedelta(seconds=float(left)),
            start + datetime.timedelta(seconds=float(right)),
        )
        for left, right in passages
    ]


def GetBestNSIDE(ReducedNSIDE, HRnside, fov):
    if isinstance(HRnside, int) and HRnside > 0 and (HRnside & (HRnside - 1)) == 0:
        max_nside = HRnside
    else:
        max_nside = 512

    if (
        isinstance(ReducedNSIDE, int)
        and ReducedNSIDE > 0
        and (ReducedNSIDE & (ReducedNSIDE - 1)) == 0
    ):
        best_nside = ReducedNSIDE
        logger.info("The NSIDE is already given. No optimization...")

    else:
        nside_values = [2**i for i in range(1, 13)]  # From NSIDE=2 to NSIDE=4096
        nside_values = [nside for nside in nside_values if nside <= max_nside]
        pixel_sizes = {nside: (180.0 / (np.sqrt(3) * nside)) for nside in nside_values}
        valid_nsides = [nside for nside, size in pixel_sizes.items() if size <= fov]

        if not valid_nsides:
            best_nside = max_nside  # Default to max_nside if no valid NSIDE is found
        else:
            best_nside = max(valid_nsides)  # Choose the best NSIDE in range

        logger.info("NO REDUCED NSIDE GIVEN. Optimizing...")
        logger.info(
            f"Best NSIDE for FoV of {fov}° (Min NSIDE {ReducedNSIDE}, Max NSIDE {max_nside}): {best_nside} (Pixel Size ≈ {pixel_sizes[best_nside]:.3f}°)"
        )

    logger.info(f"Best nside {best_nside}")
    return max_nside, best_nside


def _fov_sum_cache(covered, radecs, highres, HRnside, radius, is_nested):
    """
    The sums of ``highres`` in the FoV of the candidates ``radecs``, as far as
    they are known, for the pixels in ``covered`` (a `CoveredPixels`).
    """

    def new_cache():
        phi = np.deg2rad(radecs.ra.value)
        theta = 0.5 * np.pi - np.deg2rad(radecs.dec.value)
        cache = FoVSumCache(hp.ang2vec(theta, phi), np.deg2rad(radius), HRnside)
        # The key holds ids: keep the objects alive as long as the cache
        cache.inputs = (radecs, highres)
        return cache

    key = (id(radecs), id(highres), HRnside, float(radius), bool(is_nested))
    return covered.cache(key, new_cache)


def ComputeProbability2D(
    obspar,
    prob,
    is_nested,
    highres,
    radecs,
    time,
    ipixlist,
    ipixlistHR,
    counter,
    dirName,
    ipixlistOcc=None,
):
    """
    Compute probability in 2D by taking the highest probability in FoV value.

    Returns
    -------
    (P_GW, targetCoord, ipixlist, ipixlistHR)
        ``P_GW`` is the probability contained in the FoV of the best tile
        (a plain ``float``) and ``targetCoord`` its centre (a scalar
        ``SkyCoord``). When no pixel survives the visibility / already-observed
        / occultation masks, returns ``(0.0, None, ipixlist, ipixlistHR)``.
    """

    # The resolutions of the maps given, which are those of ipixlist and
    # ipixlistHR: in a schedule for several observatories the maps are the
    # ones of the first observatory, whatever the resolutions in obspar are
    reducedNside = hp.npix2nside(len(prob))
    HRnside = hp.npix2nside(len(highres))
    minProbcut = obspar.minProbcut
    radius = obspar.FOV
    plot = obspar.doPlot

    # Zenith angle mask and, in grey time with the Moon up, Moon angular
    # distance mask. Exact next to the cuts (see horizon_coordinates).
    candidate_ra, candidate_dec = radecs.ra.value, radecs.dec.value
    visible = visible_from_ground(
        candidate_ra,
        candidate_dec,
        unit_vectors(candidate_ra, candidate_dec),
        time,
        obspar,
    )

    # Positions of the candidate pointings in radecs
    candidates = np.flatnonzero(visible)
    pix_ra = candidate_ra[candidates]
    pix_dec = candidate_dec[candidates]

    # Optional user-defined constraints on the remaining candidate pointings
    if getattr(obspar, "userConstraints", None):
        usermask = EvaluateUserConstraints(
            time,
            co.SkyCoord(pix_ra, pix_dec, frame="icrs", unit=(u.deg, u.deg)),
            obspar,
        )
        candidates = candidates[usermask]
        pix_ra, pix_dec = pix_ra[usermask], pix_dec[usermask]

    phipix = np.deg2rad(pix_ra)
    thetapix = 0.5 * np.pi - np.deg2rad(pix_dec)

    ipix = hp.ang2pix(reducedNside, thetapix, phipix, nest=is_nested)

    # Probability in the FoV of each candidate, from the pixels at HR NSIDE
    # that no earlier pointing covered
    if isinstance(ipixlistHR, CoveredPixels):
        # Kept from one time step to the next: only the candidates close to a
        # new pointing are computed again
        sums = _fov_sum_cache(ipixlistHR, radecs, highres, HRnside, radius, is_nested)
        for i in sums.missing(candidates):
            ipix_discfull = hp.query_disc(
                HRnside, sums.xyz[i], np.deg2rad(radius), nest=is_nested
            )
            sums.store(i, highres[ipixlistHR.uncovered(ipix_discfull)].sum())
        dp_dV_FOV = sums.value[candidates]
    else:
        xyzpix = hp.ang2vec(thetapix, phipix)
        covered_hr = None
        if len(ipixlistHR) > 0:
            covered_hr = np.zeros(highres.size, dtype=bool)
            covered_hr[np.asarray(ipixlistHR, dtype=np.intp)] = True

        dp_dV_FOV = np.empty(len(candidates), dtype=float)
        for i in range(len(candidates)):
            # Pixels associated to a disk of radius centered in xyzpix[i] for HR NSIDE
            ipix_discfull = hp.query_disc(
                HRnside, xyzpix[i], np.deg2rad(radius), nest=is_nested
            )
            if covered_hr is not None:
                ipix_discfull = ipix_discfull[~covered_hr[ipix_discfull]]
            dp_dV_FOV[i] = highres[ipix_discfull].sum()

    cat_pix = Table(
        [ipix, pix_ra, pix_dec, dp_dV_FOV],
        names=("PIX", "PIXRA", "PIXDEC", "PIXFOVPROB"),
    )

    # Mask already observed pixels
    if isinstance(ipixlist, CoveredPixels):
        observed = ipixlist.contains(ipix)
    else:
        observed = np.isin(ipix, ipixlist)
    if observed.all():
        maskcat_pix = cat_pix
    else:
        maskcat_pix = cat_pix[~observed]
    # Sort table
    sortcat1 = maskcat_pix[np.flipud(np.argsort(maskcat_pix["PIXFOVPROB"]))]

    # Mask occulted pixels for this round without affecting ipixlist and ipixlistHR
    sortcat2 = sortcat1[np.isin(sortcat1["PIX"], ipixlistOcc, invert=True)]
    # Sort table
    sortcat = sortcat2[np.flipud(np.argsort(sortcat2["PIXFOVPROB"]))]

    # Chose highest
    P_GW = sortcat["PIXFOVPROB"][:1]

    if len(P_GW) == 0:
        logger.warning(
            f"No valid pixels found for time {time}. "
            "This may be due to all pixels being occulted or already observed."
        )
        return 0.0, None, ipixlist, ipixlistHR

    # From here on P_GW is a plain float and targetCoord a scalar SkyCoord.
    P_GW = float(P_GW[0])
    targetCoord = co.SkyCoord(
        sortcat["PIXRA"][0], sortcat["PIXDEC"][0], frame="icrs", unit=(u.deg, u.deg)
    )

    logger.debug(
        f"Time: {time}, Max Probability in FoV: {P_GW:.6f}, "
        f"Target RA: {targetCoord.ra.deg:.6f}, Target Dec: {targetCoord.dec.deg:.6f}"
    )

    if P_GW >= minProbcut:
        phip = float(np.deg2rad(targetCoord.ra.deg))
        thetap = float(0.5 * np.pi - np.deg2rad(targetCoord.dec.deg))
        xyz = hp.ang2vec(thetap, phip)

        mark_covered(
            ipixlistHR,
            hp.query_disc(HRnside, xyz, np.deg2rad(radius), nest=is_nested),
            xyz,
            np.deg2rad(radius),
            HRnside,
        )
        ipix_disc = hp.query_disc(reducedNside, xyz, np.deg2rad(radius), nest=is_nested)
        mark_covered(ipixlist, ipix_disc)

        ##################################
        # PLOT THE RESULTS
        if plot:
            path = Path(f"{dirName}/EvolutionPlot")
            if not path.exists():
                path.mkdir(parents=True)
            # nside = 1024

            # hp.mollview(highres,title="With FoV circle")

            hp.mollview(prob, title=str(time), nest=is_nested)

            hp.graticule()

            ipix_discplot = hp.query_disc(
                HRnside, xyz, np.deg2rad(radius), nest=is_nested
            )
            tt, pp = hp.pix2ang(HRnside, ipix_discplot, nest=is_nested)
            ra2 = np.rad2deg(pp)
            dec2 = np.rad2deg(0.5 * np.pi - tt)
            skycoord = co.SkyCoord(ra2, dec2, frame="icrs", unit=(u.deg, u.deg))

            # hp.visufunc.projplot(skycoord.ra, skycoord.dec, 'y.', lonlat=True, coord="C")
            # plt.show()
            # observatory = co.EarthLocation(lat=-23.271333 * u.deg, lon=16.5 * u.deg, height=1800 * u.m)

            hp.visufunc.projscatter(
                sortcat["PIXRA"][:1],
                sortcat["PIXDEC"][:1],
                marker=".",
                color="r",
                lonlat=True,
                coord="C",
            )
            MaxCoord = SkyCoord(
                sortcat["PIXRA"][:1],
                sortcat["PIXDEC"][:1],
                frame="icrs",
                unit=(u.deg, u.deg),
            )
            separations = skycoord.separation(MaxCoord)
            tempmask = separations < (radius + 0.05 * radius) * u.deg
            tempmask2 = separations > (radius - 0.05 * radius) * u.deg
            hp.visufunc.projscatter(
                skycoord[tempmask & tempmask2].ra.deg,
                skycoord[tempmask & tempmask2].dec.deg,
                marker=".",
                color="r",
                lonlat=True,
                coord="C",
            )

            if ipixlistOcc is not None:
                try:
                    tt, pp = hp.pix2ang(reducedNside, ipixlistOcc, nest=is_nested)
                    ra2 = np.rad2deg(pp)
                    dec2 = np.rad2deg(0.5 * np.pi - tt)
                    skycoord = co.SkyCoord(ra2, dec2, frame="icrs", unit=(u.deg, u.deg))
                    hp.visufunc.projscatter(
                        skycoord.ra.deg,
                        skycoord.dec.deg,
                        marker=".",
                        color="g",
                        lonlat=True,
                        coord="C",
                    )
                except Exception as e:  # noqa: BLE001
                    logger.error(f"{e}: no occulted pixel")

            plt.savefig(f"{path}/Zoom_Pointing_{counter:g}.png")
            # for i in range(0,1):
            #    altcoord.fill(90-(maxZenith-5*i))
            #    RandomCoord = SkyCoord(azcoord, altcoord, frame='altaz', unit=(u.deg, u.deg), obstime=time,location=observatory)
            #    RandomCoord_radec = RandomCoord.transform_to('fk5')
            #    hp.visufunc.projplot(RandomCoord_radec.ra, RandomCoord_radec.dec, 'b.', lonlat=True, coord="C")
            # plt.show()
            # plt.savefig('%s/Pointing-zencut_%g.png' % (path,counter))
            plt.close()

    return P_GW, targetCoord, ipixlist, ipixlistHR


def PointingOverlapsRegion(coord, regionPix, nside, FOV, is_nested):
    """
    Check whether the FoV of a pointing overlaps a credible region.

    The region is given as the list of pixel indices covering it (at ``nside``,
    in the scheme indicated by ``is_nested``), so the test is exact and does not
    depend on the resolution the pointings were computed at. The FoV is used
    rather than the centre alone because a pointing centred just outside the
    region (e.g. on a galaxy of the catalogue) still observes part of it.

    Parameters
    ----------
    coord : astropy.coordinates.SkyCoord
        Centre of the pointing.
    regionPix : array-like of int
        Pixel indices covering the credible region.
    nside : int
        HEALPix nside the pixels of ``regionPix`` are defined at.
    FOV : float
        Radius of the field of view, in degrees.
    is_nested : bool
        True if the pixels are in the NESTED scheme.

    Returns
    -------
    bool
        True if the FoV of the pointing overlaps the region.

    """
    xyz = hp.ang2vec(0.5 * np.pi - coord.dec.rad, coord.ra.rad)
    # inclusive=True so that a FoV smaller than the pixel size still returns
    # the pixels it touches
    ipix_fov = hp.query_disc(
        nside, xyz, np.deg2rad(FOV), nest=is_nested, inclusive=True
    )
    return bool(np.isin(ipix_fov, regionPix).any())


def previous_fields(filename, obspar, region, nside, is_nested, counts=None):
    """
    Read accepted fields once, retaining the site and FoV of each exposure.

    The file is a schedule as tilepy writes it: columns separated by spaces,
    one header line. The coordinates are taken from the columns ``RA[deg]``
    and ``DEC[deg]`` or, without them, from the two columns that follow the
    time. The radius of a field is its ``FoV`` column, and the FoV of
    ``obspar`` if the file has none or the value is not a positive number.

    Raises
    ------
    ValueError
        If the coordinates of a line cannot be read; the message gives the
        file and the line.
    """
    seen = set()
    with open(filename, encoding="utf-8") as stream:
        rows = csv.reader(stream, delimiter=" ", skipinitialspace=True)
        header = next(rows, [])
        for row in rows:
            if not row or row[0].startswith("#"):
                continue
            # Also accept older unquoted date/time pairs.
            if len(row) > 1 and ":" in row[1] and ":" not in row[0]:
                row = [row[0] + " " + row[1], *row[2:]]
            fields = dict(zip(header, row))
            try:
                if "RA[deg]" in fields and "DEC[deg]" in fields:
                    ra, dec = fields["RA[deg]"], fields["DEC[deg]"]
                else:
                    ra, dec = row[1:3] if ":" in row[0] else row[2:4]
                if "h" in ra:
                    coord = co.SkyCoord(
                        ra if " " in ra else ra + " " + dec, frame="icrs"
                    )
                else:
                    coord = co.SkyCoord(float(ra), float(dec), unit="deg")
            except ValueError as error:
                raise ValueError(
                    f"Cannot read the coordinates of line {rows.line_num} of "
                    f"{filename} (columns must be separated by spaces): {error}"
                ) from error
            site = fields.get("ObsName")
            try:
                radius = float(fields.get("FoV", obspar.FOV))
            except ValueError:
                radius = float("nan")
            if not radius > 0:
                radius = obspar.FOV
            key = (site, coord.ra.deg, coord.dec.deg, radius)
            if key in seen:
                continue
            seen.add(key)
            if (
                not obspar.countSubtractedPointingsOutside
                and not PointingOverlapsRegion(coord, region, nside, radius, is_nested)
            ):
                continue
            if counts is not None:
                counts[site] += 1
            yield coord, radius


def SubtractPointings2D(
    tpointingFile,
    prob,
    is_nested,
    obspar,
    pixlist,
    pixlistHR,
    regionPix,
    nside=None,
    HRnside=None,
    counts=None,
):
    """
    Mark the pixels covered by the pointings of ``tpointingFile`` as observed.

    ``nside`` is the resolution of ``prob``, ``pixlist`` and ``regionPix``,
    ``HRnside`` the one of ``pixlistHR``. They default to
    ``obspar.reducedNside`` and ``obspar.HRnside`` and need to be given when
    the maps are at another resolution (see ``GetBestNSIDE``).
    """
    nside = obspar.reducedNside if nside is None else nside
    HRnside = obspar.HRnside if HRnside is None else HRnside
    P_GW = []
    for coord, radius in previous_fields(
        tpointingFile, obspar, regionPix, nside, is_nested, counts
    ):
        t = 0.5 * np.pi - coord.dec.rad
        p = coord.ra.rad
        # Get the pixels for the ipix_disc (low res)
        xyz = hp.ang2vec(t, p)
        ipix_disc = hp.query_disc(nside, xyz, np.deg2rad(radius), nest=is_nested)
        effectiveipix_disc = uncovered(pixlist, ipix_disc)
        mark_covered(pixlist, ipix_disc)
        P_GW.append(prob[effectiveipix_disc].sum())

        # Save the ipixels in HR
        ipix_discHR = hp.query_disc(HRnside, xyz, np.deg2rad(radius), nest=is_nested)
        mark_covered(pixlistHR, uncovered(pixlistHR, ipix_discHR))

    return pixlist, pixlistHR, np.sum(P_GW), len(P_GW)


def TransformRADec(vra, vdec):
    if "h" in vra[0]:
        ra = []
        dec = []
        for i in range(len(vra)):
            coord = SkyCoord(vra[i].split('"')[1], vdec[i].split('"')[0], frame="icrs")
            # print(coord)
            ra.append(coord.ra.deg)
            dec.append(coord.dec.deg)
    else:
        ra = vra.astype(float)
        dec = vdec.astype(float)

    coordinates = co.SkyCoord(ra, dec, frame="icrs", unit=(u.deg, u.deg))
    return coordinates


def TransformRADecToPix(radecs, is_nested, nside):
    pix_ra = radecs.ra.deg
    pix_dec = radecs.dec.deg
    phipix = np.deg2rad(pix_ra)
    thetapix = 0.5 * np.pi - np.deg2rad(pix_dec)
    ipix = hp.ang2pix(nside, thetapix, phipix, nest=is_nested)
    newpix = ipix
    return newpix


def TransformPixToRaDec(pix, is_nested, nside):
    tt, pp = hp.pix2ang(nside, pix, nest=is_nested)
    ra2 = np.rad2deg(pp)
    dec2 = np.rad2deg(0.5 * np.pi - tt)
    pixradec = co.SkyCoord(ra2, dec2, frame="icrs", unit=(u.deg, u.deg))
    return pixradec


def FindMatchingPixList(pix1, list2):
    return list2[np.isin(list2["PIX"], pix1)]


def FindMatchingCoords(option, radec1, radec2, is_nested, reducedNside):
    if option == 1:
        # Rows of radec1 that are not at the centre of one of the pixels
        # radec2, within a small tolerance for "common" (1 arcsec). Pixels are
        # much larger than that, so only the centre of the pixel a row falls
        # in can be that close: no need to search all of radec2 for the
        # closest centre.
        tolerance = 1.0 / 3600.0
        ra = np.asarray(radec1["PIXRA"], dtype=float)
        dec = np.asarray(radec1["PIXDEC"], dtype=float)
        pix = hp.ang2pix(reducedNside, ra, dec, nest=is_nested, lonlat=True)
        centre_ra, centre_dec = hp.pix2ang(
            reducedNside, pix, nest=is_nested, lonlat=True
        )
        match = np.isin(pix, np.asarray(radec2, dtype=np.int64))
        match &= separation_deg(ra, dec, centre_ra, centre_dec) <= tolerance

        # Get matching rows
        unmatched_rows = radec1[~match]

    if option == 2:
        idx, sep2d, _ = radec2.match_to_catalog_sky(radec1)
        # Define a small tolerance for "common" (e.g. 1 arcsec)
        tolerance = 1.0 * u.arcsec
        mask = sep2d < tolerance

        # Get matching rows
        unmatched_rows = radec1[idx[mask]]

    return unmatched_rows


def _read_catalogue(tgalFile, columns, rows_per_block=100_000):
    """
    Columns of the galaxy catalogue as an Astropy Table.

    The table is read in blocks of rows: the catalogue has about 25 columns,
    among them the names of the galaxies, and reading it whole takes several
    times the memory of the columns that are used.
    """
    with tables.open_file(tgalFile, mode="r") as h5file:
        catalogue = h5file.root.catalog
        selected = {
            name: np.empty(catalogue.nrows, dtype=catalogue.dtype[name])
            for name in columns
        }
        for start in range(0, catalogue.nrows, rows_per_block):
            block = catalogue.read(start, start + rows_per_block)
            for name in columns:
                selected[name][start : start + len(block)] = block[name]
    return Table(selected, copy=False)


def LoadGalaxies(tgalFile):
    """
    Load galaxy catalog as an Astropy Table
    """

    logger.info(f"Loading galaxy catalogue from {tgalFile}")

    tcat = _read_catalogue(tgalFile, ["no_GLADE", "RA", "Dec", "d_L", "B_mag"])

    # Rename column to match naming scheme
    tcat.rename_columns(
        ["RA", "Dec", "d_L", "B_mag"], ["RAJ2000", "DEJ2000", "Dist", "Bmag"]
    )

    return tcat


def LoadGalaxies_SteMgal(tgalFile):
    """
    Load galaxy catalog as an Astropy Table
    """

    logger.info(f"Loading galaxy catalogue from {tgalFile}")

    tcat = _read_catalogue(tgalFile, ["no_GLADE", "RA", "Dec", "d_L", "B_mag", "mass"])

    # Rename column to match naming scheme
    tcat.rename_columns(
        ["RA", "Dec", "d_L", "B_mag", "mass"],
        ["RAJ2000", "DEJ2000", "Dist", "Bmag", "SteMgal"],
    )

    return tcat


def valid_galaxies(catalog):
    """Exclude missing or negative weights before filtering or normalizing."""
    weights = np.asarray(catalog["dp_dV"])
    valid = np.isfinite(weights) & (weights >= 0)
    if not valid.all():
        logger.warning(
            "Ignoring %d galaxies with invalid weights", np.count_nonzero(~valid)
        )
        return catalog[valid]
    return catalog


def FilterGalaxies(catalog, MinimumProbCutForCatalogue):
    """Keep weights above the relative cut in descending order."""
    catalog = valid_galaxies(catalog)
    weights = np.asarray(catalog["dp_dV"])
    selected = catalog[weights > MinimumProbCutForCatalogue * weights.max(initial=0)]
    return selected[np.argsort(selected["dp_dV"])[::-1]]


def MangroveGalaxiesProbabilities(catalog):
    """Mix equal positional and mass-weighted contributions at fixed total weight."""
    if not len(catalog):
        return catalog
    log_mass = np.asarray(catalog["SteMgal"], dtype=float)
    known = np.isfinite(log_mass)
    if not known.any():
        return catalog
    # Subtract the maximum before exponentiating to avoid overflow.
    mass = np.zeros(len(catalog))
    mass[known] = 10.0 ** (log_mass[known] - log_mass[known].max())
    position = np.asarray(catalog["dp_dV"])
    weighted = position * mass
    total = weighted.sum()
    if total > 0:
        catalog["dp_dV"] = 0.5 * (position + (weighted / total) * position.sum())
        catalog = catalog[np.argsort(catalog["dp_dV"])[::-1]]
    return catalog


def prepare_galaxies(skymap, catalog, obspar):
    """Share the same full-catalogue denominator across all 3D scheduling paths."""
    catalog = valid_galaxies(skymap.computeGalaxyProbability(catalog))
    total = float(catalog["dp_dV"].sum())
    if not np.isfinite(total) or total <= 0:
        raise ValueError("No finite positive galaxy probability in the catalogue")
    selected = FilterGalaxies(catalog, obspar.minimumProbCutForCatalogue)
    if obspar.mangrove:
        selected = MangroveGalaxiesProbabilities(selected)
    selected.meta["sum_dP_dV"] = total
    return selected


def ComputeProbGalTargeted(
    prob,
    is_nested,
    time,
    finalGals,
    visiGals,
    allGals,
    tsum_dP_dV,
    talreadysumipixarray,
    nside,
    thisminz,
    obspar,
    counter,
    dirName,
):
    """
    Compute the galaxy and GW probabilities in FoV, excluding already observed regions,
    and optionally plot the sky coverage and galaxy positions.

    This function avoids recounting previously observed zones and returns the probability of galaxies (P_Gal)
    and GW signal (P_GW) in the current FoV, the galaxies outside the current FoV but within the LIGO signal region,
    and the updated list of observed pixels.

    Returns
    -------
    P_Gal : float
        Probability of galaxies within FoV in the LIGO signal region.
    P_GW : float
        Total probability within the FoV of the LIGO signal.
    noncircleGal : astropy.table.Table
        Table of galaxies outside the current FoV but within the LIGO signal region.
    talreadysumipixarray : list
        Updated list of observed HEALPix pixel indices.

    """

    observatory = obspar.location
    maxZenith = obspar.maxZenith
    FOV = obspar.FOV
    doPlot = obspar.doPlot

    targetCoord = co.SkyCoord(
        finalGals["RAJ2000"][:1],
        finalGals["DEJ2000"][:1],
        frame="icrs",
        unit=(u.deg, u.deg),
    )

    targetCoord2 = co.SkyCoord(
        visiGals["RAJ2000"], visiGals["DEJ2000"], frame="icrs", unit=(u.deg, u.deg)
    )

    targetCoord3 = co.SkyCoord(
        allGals["RAJ2000"], allGals["DEJ2000"], frame="icrs", unit=(u.deg, u.deg)
    )

    dp_dVfinal = visiGals["dp_dV"]

    # Array of indices of pixels inside circle of  FoV

    radius = FOV

    t = 0.5 * np.pi - targetCoord[0].dec.rad
    p = targetCoord[0].ra.rad
    xyz = hp.ang2vec(t, p)

    ipix_disc = hp.query_disc(nside, xyz, np.deg2rad(radius), nest=is_nested)

    # Pixels of the disc that no earlier pointing covered
    effectiveipix_disc = uncovered(talreadysumipixarray, ipix_disc)
    mark_covered(talreadysumipixarray, ipix_disc)

    P_GW = prob[effectiveipix_disc].sum()

    P_Gal = (
        dp_dVfinal[targetCoord2.separation(targetCoord).deg < radius].sum() / tsum_dP_dV
    )
    noncircleGal = allGals[targetCoord3.separation(targetCoord).deg > radius]

    if doPlot:
        path = Path(f"{dirName}/EvolutionPlot")
        if not path.exists():
            path.mkdir(parents=True)

        tt, pp = hp.pix2ang(nside, ipix_disc, nest=is_nested)
        ra2 = np.rad2deg(pp)
        dec2 = np.rad2deg(0.5 * np.pi - tt)

        skycoord = co.SkyCoord(ra2, dec2, frame="icrs", unit=(u.deg, u.deg))

        separations = skycoord.separation(targetCoord)
        tempmask = separations < (radius + 0.05 * radius) * u.deg
        tempmask2 = separations > (radius - 0.05 * radius) * u.deg

        hp.gnomview(
            prob,
            xsize=500,
            ysize=500,
            rot=[targetCoord.ra.deg, targetCoord.dec.deg],
            reso=5.0,
            nest=is_nested,
        )

        hp.graticule()
        # plt.savefig("%s/ExampleGW_%g.png" % (tname,j))

        # draw all galaxies within zenith-angle cut
        # hp.visufunc.projscatter(allGalsaftercuts['RAJ2000'], allGalsaftercuts['DEJ2000'], lonlat=True, marker='.',color='g', linewidth=0.1)
        # plt.savefig("%s/ExampleGW_Galaxies_%g.png" % (tname,j))

        # If I want to plot all gals, plot also the ones that are out of the circle
        # hp.visufunc.projscatter(noncircleGal['RAJ2000'], noncircleGal['DEJ2000'], lonlat=True, marker='*', color='g')

        # draw observation position, which is equivalent to galaxy with highest
        # probability
        # hp.visufunc.projscatter(finalGals['RAJ2000'][:1], finalGals['DEJ2000'][:1], lonlat=True, marker='.', color='r',linewidth=0.1)

        # draw circle of FoV around best fit position

        hp.visufunc.projscatter(
            skycoord[tempmask & tempmask2].ra.deg,
            skycoord[tempmask & tempmask2].dec.deg,
            marker=".",
            color="r",
            lonlat=True,
            coord="C",
        )

        # Draw H.E.S.S. visibility

        altcoord = np.empty(4000)

        altcoord.fill(90.0 - maxZenith)

        azcoord = np.random.rand(4000) * 360

        RandomCoord = SkyCoord(
            azcoord,
            altcoord,
            frame="altaz",
            unit=(u.deg, u.deg),
            obstime=time,
            location=observatory,
        )

        RandomCoord_radec = RandomCoord.transform_to("icrs")

        hp.visufunc.projscatter(
            RandomCoord_radec.ra.deg,
            RandomCoord_radec.dec.deg,
            marker=".",
            color="b",
            lonlat=True,
            coord="C",
        )
        # MOON

        # Draw MinZ area

        altcoordmin = np.empty(4000)
        altcoordmin.fill(90 - thisminz)

        plt.savefig(f"{path}/Zoom_Pointing_{counter:g}.png")
        plt.close()

    return P_Gal, P_GW, noncircleGal, talreadysumipixarray


def SubtractPointings(
    tpointingFile,
    galaxies,
    talreadysumipixarray,
    tsum_dP_dV,
    prob,
    is_nested,
    obspar,
    nside,
    regionPix,
    counts=None,
):
    rap, decP = [], []
    PGW, PGAL = [], []
    updatedGalaxies = galaxies
    for coord, FOV in previous_fields(
        tpointingFile, obspar, regionPix, obspar.reducedNside, is_nested, counts
    ):
        ral, decl = coord.ra.deg, coord.dec.deg
        rap.append(ral)
        decP.append(decl)
        updatedGalaxies, pgwcircle, pgalcircle, talreadysumipixarray = (
            SubtractGalaxiesCircle(
                updatedGalaxies,
                ral,
                decl,
                talreadysumipixarray,
                tsum_dP_dV,
                FOV,
                prob,
                is_nested,
                nside,
            )
        )
        PGW.append(pgwcircle)
        PGAL.append(pgalcircle)

        logger.info(
            f"Subtracting coordinates ra: {ral:.4f}, dec: {decl:.4f}, Pgw: {pgwcircle:.6f}, PGAL: {pgalcircle:.6f}"
        )

    return (
        np.asarray(rap),
        np.asarray(decP),
        updatedGalaxies,
        PGW,
        PGAL,
        talreadysumipixarray,
        len(PGW),
    )


def SubtractGalaxiesCircle(
    galaux, ra, dec, talreadysumipixarray, tsum_dP_dV, FOV, prob, is_nested, nside
):
    radius = FOV
    coordinates = co.SkyCoord(ra, dec, frame="icrs", unit=(u.deg, u.deg))

    targetCoord = co.SkyCoord(
        galaux["RAJ2000"], galaux["DEJ2000"], frame="icrs", unit=(u.deg, u.deg)
    )
    dp_dVfinal = galaux["dp_dV"]

    t = 0.5 * np.pi - coordinates.dec.rad
    p = coordinates.ra.rad
    xyz = hp.ang2vec(t, p)
    ipix_disc = hp.query_disc(nside, xyz, np.deg2rad(radius), nest=is_nested)
    # Pixels of the disc that no earlier pointing covered
    effectiveipix_disc = uncovered(talreadysumipixarray, ipix_disc)
    mark_covered(talreadysumipixarray, ipix_disc)

    P_GW = prob[effectiveipix_disc].sum()
    P_Gal = (
        dp_dVfinal[targetCoord.separation(coordinates).deg < radius].sum() / tsum_dP_dV
    )

    logger.info(f"PGW: {P_GW}, P_GAL: {P_Gal}")

    newgalaxies = galaux[targetCoord.separation(coordinates).deg > radius]

    return newgalaxies, P_GW, P_Gal, talreadysumipixarray


def ComputePGalinFOV(prob, cat, galpix, FOV, totaldPdV, n_sides, UsePix):
    """
    Computes probability Pgal in FoV
    """
    if UsePix:
        try:
            targetCoord = co.SkyCoord(
                galpix["PIXRA"], galpix["PIXDEC"], frame="icrs", unit=(u.deg, u.deg)
            )
        except Exception:  # noqa: BLE001
            targetCoord = galpix
    else:
        targetCoord = co.SkyCoord(
            galpix["RAJ2000"], galpix["DEJ2000"], frame="icrs", unit=(u.deg, u.deg)
        )

    targetCoord2 = co.SkyCoord(
        cat["RAJ2000"], cat["DEJ2000"], frame="icrs", unit=(u.deg, u.deg)
    )

    dp_dV = cat["dp_dV"]

    # Array of indices of pixels inside circle of HESS-I FoV

    radius = FOV

    # translate pixel indices to coordinates
    if n_sides == 0:
        separation = targetCoord2.separation(targetCoord).deg
        Pgal_inFoV = dp_dV[separation <= radius].sum() / totaldPdV
        return Pgal_inFoV, cat[separation > radius]

    elif n_sides > 0:
        # Containment is tested on the sphere, with the same great-circle
        # polygon that healpy.query_polygon uses for the 2D path. A polygon in
        # flat RA/Dec breaks across RA 0/360 and near the poles.
        vertices = Tools.get_regular_polygon_vertices(
            targetCoord.ra.deg, targetCoord.dec.deg, radius, n_sides, 0
        )
        inside_mask = Tools.points_in_spherical_polygon(
            vertices, targetCoord2.cartesian.xyz.value.T
        )

        Pgal_inFoV = dp_dV[inside_mask].sum() / totaldPdV

        return Pgal_inFoV, cat[~inside_mask]

    else:
        raise ValueError("Shape must be 'circle' or 'polygon'.")


def ModifyCatalogue(prob, cat, FOV, totaldPdV, n_sides=0, contributors=None):
    """
    Computes the integrated Pgal in FoV for a list of values using Pgal in FoV and sorts the catalog
    using that quantity as a criteria

    n_sides is the shape of the FoV used for the ranking, as in
    ComputePGalinFOV: 0 (the default) for the circle of radius FOV, which is
    also the region that ComputeProbPGALIntegrateFoV counts and subtracts for
    the chosen pointing, or n > 0 for a regular polygon.
    """
    # A galaxy outside a centre cut can still contribute to a nearby field.
    if contributors is None:
        contributors = cat
    lengthSG = 100
    # Only the first galaxies of the catalogue are tried as centres
    n_centres = min(lengthSG, len(cat))
    dp_dV_FOV = np.zeros(len(cat), dtype=float)

    if n_sides == 0:
        # Same sums as ComputePGalinFOV, without building the coordinates of
        # the catalogue and a copy of the table for every centre
        dp_dV_FOV[:n_centres] = (
            sums_in_circles(
                np.asarray(contributors["RAJ2000"]),
                np.asarray(contributors["DEJ2000"]),
                np.asarray(contributors["dp_dV"]),
                np.asarray(cat["RAJ2000"][:n_centres]),
                np.asarray(cat["DEJ2000"][:n_centres]),
                FOV,
            )
            / totaldPdV
        )
    else:
        SelectedGals = cat[:lengthSG]
        for element in range(n_centres):
            dp_dV_FOV[element], _galax = ComputePGalinFOV(
                prob,
                contributors,
                SelectedGals[element],
                FOV,
                totaldPdV,
                n_sides,
                UsePix=False,
            )

    cat["dp_dV_FOV"] = dp_dV_FOV

    tcat = cat[np.flipud(np.argsort(cat["dp_dV_FOV"]))]

    return tcat


def ComputeProbPGALIntegrateFoV(
    prob,
    is_nested,
    time,
    observatory,
    centerPoint,
    UsePix,
    visiGals,
    allGalsaftercuts,
    tsum_dP_dV,
    talreadysumipixarray,
    nside,
    thisminz,
    obspar,
    counter,
    tname,
    dirName,
    doPlot,
):
    """
    Same as ComputeProbGalTargetted but it does not return circle coordinates.
    """
    maxZenith = obspar.maxZenith
    FOV = obspar.FOV
    if UsePix:
        try:
            targetCoord = co.SkyCoord(
                centerPoint["PIXRA"][:1],
                centerPoint["PIXDEC"][:1],
                frame="icrs",
                unit=(u.deg, u.deg),
            )
        except Exception:  # noqa: BLE001
            targetCoord = centerPoint

    else:
        targetCoord = co.SkyCoord(
            centerPoint["RAJ2000"][:1],
            centerPoint["DEJ2000"][:1],
            frame="icrs",
            unit=(u.deg, u.deg),
        )

    targetCoord2 = co.SkyCoord(
        visiGals["RAJ2000"], visiGals["DEJ2000"], frame="icrs", unit=(u.deg, u.deg)
    )

    targetCoord3 = co.SkyCoord(
        allGalsaftercuts["RAJ2000"],
        allGalsaftercuts["DEJ2000"],
        frame="icrs",
        unit=(u.deg, u.deg),
    )

    dp_dVfinal = visiGals["dp_dV"]

    # Array of indices of pixels inside circle of FoV

    radius = FOV
    t = 0.5 * np.pi - targetCoord[0].dec.rad

    p = targetCoord[0].ra.rad

    xyz = hp.ang2vec(t, p)

    # translate pixel indices to coordinates

    ipix_disc = hp.query_disc(nside, xyz, np.deg2rad(radius), nest=is_nested)

    # Pixels of the disc that no earlier pointing covered
    effectiveipix_disc = uncovered(talreadysumipixarray, ipix_disc)
    mark_covered(talreadysumipixarray, ipix_disc)

    P_GW = prob[effectiveipix_disc].sum()

    P_Gal = (
        dp_dVfinal[targetCoord2.separation(targetCoord).deg < radius].sum() / tsum_dP_dV
    )

    # all galaxies inside the current observation circle

    # all galaxies outside the current observation circle, no visibility selection

    noncircleGal = allGalsaftercuts[targetCoord3.separation(targetCoord).deg > radius]

    if doPlot:
        path = Path(f"{dirName}/EvolutionPlot")
        if not path.exists():
            path.mkdir(parents=True)

        tt, pp = hp.pix2ang(nside, ipix_disc, nest=is_nested)
        ra2 = np.rad2deg(pp)
        dec2 = np.rad2deg(0.5 * np.pi - tt)

        skycoord = co.SkyCoord(ra2, dec2, frame="icrs", unit=(u.deg, u.deg))

        separations = skycoord.separation(targetCoord)
        tempmask = separations < (radius + 0.05 * radius) * u.deg
        tempmask2 = separations > (radius - 0.05 * radius) * u.deg

        hp.gnomview(
            prob,
            xsize=500,
            ysize=500,
            rot=[targetCoord.ra.deg, targetCoord.dec.deg],
            reso=5.0,
            nest=is_nested,
        )

        hp.graticule()
        # draw circle of FoV around best fit position

        hp.visufunc.projscatter(
            skycoord[tempmask & tempmask2].ra.deg,
            skycoord[tempmask & tempmask2].dec.deg,
            marker=".",
            color="r",
            lonlat=True,
            coord="C",
        )

        # Draw H.E.S.S. visibility

        altcoord = np.empty(4000)

        altcoord.fill(90.0 - maxZenith)

        azcoord = np.random.rand(4000) * 360

        RandomCoord = SkyCoord(
            azcoord,
            altcoord,
            frame="altaz",
            unit=(u.deg, u.deg),
            obstime=time,
            location=observatory,
        )

        RandomCoord_radec = RandomCoord.transform_to("icrs")

        hp.visufunc.projscatter(
            RandomCoord_radec.ra.deg,
            RandomCoord_radec.dec.deg,
            marker=".",
            color="b",
            lonlat=True,
            coord="C",
        )
        # MOON

        altcoordmin = np.empty(4000)

        altcoordmin.fill(90 - thisminz)

        plt.savefig(f"{path}/Zoom_Pointing_{counter:g}.png")
        plt.close()

    return P_Gal, P_GW, noncircleGal, talreadysumipixarray


def GetRegionPixReduced(hpxx, percentage, Nnside, scheme):
    nside = Nnside  # size of map used for contour determination
    hpx = hp.ud_grade(
        hpxx, nside_out=nside, power=-2, order_in=scheme, order_out="NESTED"
    )

    credible_levels = find_greedy_credible_levels(hpx)
    percentage_list = list(np.where(credible_levels <= percentage)[0])
    area = len(percentage_list) * hp.nside2pixarea(nside, degrees=True)

    # ud_grade is called with order_out="NESTED", so the pixel indices are always
    # NESTED, whatever the scheme of the input map (RING, NESTED or NUNIQ)
    theta, phi = hp.pix2ang(nside, percentage_list, nest=True)

    # converting these to right ascension and declination in degrees
    ra = np.rad2deg(phi)
    dec = np.rad2deg(0.5 * np.pi - theta)

    return ra, dec, area


def GetRegionPixGal(hpxx, percentage, Nside):
    hpx = hpxx
    sort = sorted(hpx, reverse=True)
    cumsum = np.cumsum(sort)
    index, _ = min(enumerate(cumsum), key=lambda x: abs(x[1] - percentage))

    # finding ipix indices confined in a given percentage
    index_hpx = range(len(hpx))
    hpx_index = np.c_[hpx, index_hpx]

    sort_2array = sorted(hpx_index, key=lambda x: x[0], reverse=True)
    value_contour = sort_2array[0:index]

    j = 1
    table_ipix_contour = []

    for i in range(len(value_contour)):
        ipix_contour = int(value_contour[i][j])
        table_ipix_contour.append(ipix_contour)
    return table_ipix_contour


def IsSourceInside(Pointings, Sources, FOV, nside, is_nested):
    tt = 0.5 * np.pi - Sources.dec.rad
    tp = Sources.ra.rad
    txyz = hp.ang2pix(nside, tt, tp, nest=is_nested)
    Npoiting = ""
    Found = False
    try:
        for i in range(len(Pointings)):
            t = 0.5 * np.pi - Pointings[i].dec.rad
            p = Pointings[i].ra.rad
            xyz = hp.ang2vec(t, p)
            try:
                ipix_disc = hp.query_disc(nside, xyz, np.deg2rad(FOV), nest=is_nested)
            except Exception:  # noqa: BLE001
                ipix_disc = hp.query_disc(
                    nside, xyz[0], np.deg2rad(FOV), nest=is_nested
                )
            if txyz in ipix_disc:
                logger.info(f"Found in pointing number {i}")
                # Npoiting.append(i)
                Npoiting = Npoiting + str(i) + ","
                Found = True
        if not Found:
            logger.info("Source not covered!")
    except TypeError:
        t = 0.5 * np.pi - Pointings.dec.rad
        p = Pointings.ra.rad
        xyz = hp.ang2vec(t, p)
        ipix_disc = hp.query_disc(nside, xyz, np.deg2rad(FOV), nest=is_nested)
        if txyz in ipix_disc:
            Npoiting = "0,"
            Found = True
            logger.info("Found in pointing number 0")
        else:
            logger.info("Source not covered!")
    # Reformat output
    if Found:
        Npoiting = Npoiting[:-1]
    return Found, Npoiting


def FillSummary(
    outfilename,
    ID,
    doneObservations,
    totalPoswindow,
    foundFirst,
    nP,
    totalProb,
    ObsInfo,
):
    with open(outfilename, "w") as f:
        f.write(
            "ID"
            + " "
            + "TotalObservations"
            + " "
            + "TotalPossible"
            + " "
            + "FirstCovered"
            + " "
            + "TimesFound"
            + " "
            + "TotalProb"
            + " "
            + "ObsInfo"
            + "\n"
        )
        f.write(
            str(ID)
            + " "
            + str(doneObservations)
            + " "
            + str(totalPoswindow)
            + " "
            + str(foundFirst)
            + " "
            + str(nP)
            + " "
            + str(totalProb)
            + " "
            + str(ObsInfo)
            + "\n"
        )


class NextWindowTools:
    @classmethod
    def _NextWindow(cls, visible, time, obspar):
        """
        Find the start of a visible interval, then check its duration. The
        interval of *starts* can be much shorter than the observing window.
        """
        second = datetime.timedelta(seconds=1)
        minimum = datetime.timedelta(minutes=obspar.minDuration)
        step = min(60, max(1, int(minimum.total_seconds()))) if minimum else 60
        was_visible = visible(time, obspar)
        if was_visible and visible(time + minimum, obspar):
            return time
        last = 0
        while last < 86400 - 1:
            offset = min(last + step, 86400 - 1)
            now_visible = visible(time + offset * second, obspar)
            if now_visible and not was_visible:
                first = offset
                while first - last > 1:
                    middle = (last + first) // 2
                    if visible(time + middle * second, obspar):
                        first = middle
                    else:
                        last = middle
                start = time + first * second
                if visible(start + minimum, obspar):
                    return start
            was_visible = now_visible
            last = offset
        return False

    @classmethod
    def NextObservationWindow(cls, time, obspar):
        """
        Return the first time from ``time`` at which a dark window is open.

        A window is open when it is dark and still dark ``obspar.minDuration``
        later (``Tools.CheckWindow``): the end of a night is left to the next
        one if less than that remains.

        Parameters
        ----------
        time : datetime.datetime
            Earliest time of the observations (UTC).
        obspar : ObservationParameters
            Parameters of the observatory.

        Returns
        -------
        datetime.datetime or bool
            ``time`` if a window is open then, otherwise the first second
            within the next 24 hours at which one is. False if there is none
            in these 24 hours.

        """
        return NextWindowTools._NextWindow(Tools.IsDarkness, time, obspar)

    @classmethod
    def NextObservationWindowGrey(cls, time, obspar):
        """
        Return the first time from ``time`` at which a dark or grey window is open.

        Same as ``NextObservationWindow`` with ``Tools.CheckWindowGrey``.
        """
        return NextWindowTools._NextWindow(Tools.IsGreyness, time, obspar)

    @classmethod
    def AddRunDuration_to_StartingTime(cls, obspar):
        previousTime = np.genfromtxt(
            obspar.pointingsFile, usecols=(0), skip_header=1, unpack=True, dtype="str"
        )
        obspar.obsTime = datetime.datetime.strptime(
            str(previousTime), "%Y-%m-%dT%H:%M:%S"
        ) + datetime.timedelta(minutes=np.float64(obspar.duration))


def GetExcludedTimeWindows(vetoWindowsFile):
    """
    Read the time windows to exclude from the observations.

    The file has one window per line, given by its start and its stop in UTC
    separated by a comma. Empty lines and what follows a ``#`` are ignored::

        2025-12-19 00:01:00,2025-12-19 00:20:00
        2025-12-19 01:06:00,2025-12-19 04:34:00

    Parameters
    ----------
    vetoWindowsFile : str
        Path to the file.

    Returns
    -------
    list
        The ``[start, stop]`` pair of strings of each window.

    Raises
    ------
    ValueError
        If a line is not made of two times.

    """
    logger.info(f"Reading time windows to exclude from {vetoWindowsFile}")
    excluded_time_windows = []
    with open(vetoWindowsFile) as f:
        for number, line in enumerate(f, start=1):
            line = line.split("#")[0].strip()
            if not line:
                continue
            time_window = [item.strip() for item in line.split(",")]
            try:
                if len(time_window) != 2:
                    raise ValueError("Expected 'start,stop'.")
                tstart, tstop = map(Observer._as_utc_datetime, time_window)
            except ValueError as err:
                raise ValueError(
                    f"{vetoWindowsFile}, line {number}: {line!r} is not a time window. "
                    f"{err}"
                ) from err
            if tstop <= tstart:
                logger.warning(
                    f"The time window {time_window[0]} -- {time_window[1]} "
                    "does not end after its start and is ignored."
                )
                continue
            excluded_time_windows.append(time_window)

    logger.info("The following time windows will be excluded from the computation:")
    for time_window in excluded_time_windows:
        logger.info(f"{time_window[0]} -- {time_window[1]}")

    return excluded_time_windows
