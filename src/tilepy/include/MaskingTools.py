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
##################################################################################################
#                           Low-level tools to mask skymaps                                     #
##################################################################################################


import datetime
import logging
from pathlib import Path

#####################################################################
# Packages
import astropy.coordinates as co
import healpy as hp
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord, get_body
from astropy.table import Table
from astropy.time import Time
from numpy import ma

from ._fast import (
    MARGIN,
    horizon_coordinates,
    mark_covered,
    moon_separation_limits,
    pixel_grid,
    uncovered,
    unit_vectors,
    visible_from_ground,
    within_circle,
)
from .PointingTools import GetSatelliteTime, Tools
from .UserConstraints import EvaluateUserConstraints

__all__ = [
    "FulfillsRequirement",
    "FulfillsRequirementGreyObservations",
    "GetBestGridPos2D",
    "GetBestGridPos3D",
    "GetEarthOccultedPix",
    "GetMoonOccultedPix",
    "GetSunOccultedPix",
    "OccultationCut",
    "SAA_Times",
    "VisibleAtTime",
    "ZenithAngleCut",
]

logger = logging.getLogger(__name__)


def ZenithAngleCut(prob, is_nested, time, obspar):
    """
    Mask the pixels that cannot be observed at ``time``: those with a zenith
    angle larger than ``obspar.maxZenith`` and, if grey time is used and the
    Moon is up, those closer to the Moon than
    ``obspar.minMoonSourceSeparation`` or further from it than
    ``obspar.maxMoonSourceSeparation``.

    Returns
    -------
    ObsBool : bool
        Whether the probability left is at least ``obspar.minProbcut``.
    yprob : numpy.ma.MaskedArray
        The map with the pixels that cannot be observed masked.
    """
    # The grid of the map given: in a schedule for several observatories it is
    # the one of the first observatory, whatever obspar.reducedNside is
    nside = hp.npix2nside(len(prob))
    minProbcut = obspar.minProbcut

    pprob = prob

    # Exact where it matters, i.e. next to the cuts (see horizon_coordinates)
    ra, dec, xyz = pixel_grid(nside, is_nested)
    yprob = ma.masked_array(pprob, ~visible_from_ground(ra, dec, xyz, time, obspar))

    ObsBool = not np.sum(yprob) < minProbcut

    return ObsBool, yprob


def VisibleAtTime(time, galaxies, obspar):
    """
    Determine if prompt or afterglow follow-up is possible by checking if there are galaxies
    with non-negligible probability of hosting the NSM in the FoV.

    Process:
        1. Check if any galaxy is visible; if not, follow-up is 'AFTERGLOW'.
        2. Loop over zenith angle and select subsets of galaxies.
        3. Stop if maximum p-value of this subset is smaller than 75% of the previous subset.
        4. Otherwise, apply a stricter zenith cut and repeat.
        5. Select the galaxy with highest p-value fulfilling both criteria as the target.

    Returns
    -------
    is_vis : bool
        True if a galaxy is visible now, False otherwise.
    alt_az : numpy.ndarray
        Altitude and azimuth locations of galaxies.

    """

    # observatory time and location to look up visibility of objects

    # observatory = co.EarthLocation(lat=-23.271333 * u.deg,lon=16.5 * u.deg, height=1800 * u.m)
    maxz = obspar.maxZenith
    observatory = obspar.location
    frame = co.AltAz(obstime=time, location=observatory)
    # print('galaxies',galaxies)
    # print('galaxies',len(galaxies['RAJ2000']))
    radecs = co.SkyCoord(
        galaxies["RAJ2000"], galaxies["DEJ2000"], frame="icrs", unit=(u.deg, u.deg)
    )
    if len(radecs) > 0:
        thisaltaz = radecs.transform_to(frame)

        # add altitude to topGals array
        # already sorted by descending probability value

        galaxies["Alt"] = thisaltaz.alt.value

        # check if any galaxy is visible at the moment
        thismask = thisaltaz.alt.value > 90 - maxz

        nGals = len(galaxies[thismask])

        # print('nGals',nGals)

        if nGals == 0:
            # print("No galaxies visible within {0} deg zenith angle --> AFTERGLOW".format(maxz))

            return False, thisaltaz, galaxies
        else:
            # print("{0} galaxies are visible within {1} deg zenith angle ""--> Test for prompt follow up".format(nGals, maxz))

            return True, thisaltaz, galaxies
    else:
        thisaltaz = []
        return False, thisaltaz, galaxies


def FulfillsRequirement(theseGals, obspar, UsePix, time=None):
    """
    Apply filter criteria to visible galaxy sample and compares them to get the best option of zenith angle

    If ``time`` is given and user-defined constraints are set in
    ``obspar.userConstraints``, galaxies not fulfilling them at that time are
    excluded as well (see `~tilepy.include.UserConstraints.EvaluateUserConstraints`).
    """

    maxz = obspar.maxZenith
    FOV = obspar.FOV
    zenithWeighting = obspar.zenithWeighting

    maxp = 1
    # Boolean array (not the integer 0), so that an empty selection yields an
    # empty table instead of indexing row 0 of the catalogue.
    mask = np.zeros(len(theseGals), dtype=bool)
    thisminz = 0

    alt = theseGals["Alt"]

    # Optional user-defined constraints
    usermask = None
    if time is not None and getattr(obspar, "userConstraints", None):
        usermask = EvaluateUserConstraints(
            time,
            co.SkyCoord(
                theseGals["RAJ2000"],
                theseGals["DEJ2000"],
                frame="icrs",
                unit=(u.deg, u.deg),
            ),
            obspar,
        )

    if obspar.strategy == "targeted":
        testedProba = "dp_dV"
    elif obspar.strategy == "integrated":
        testedProba = "dp_dV_FOV"
    else:
        raise ValueError(
            f"strategy must be 'integrated' or 'targeted', got {obspar.strategy!r}"
        )

    for minz_aux in range(int(maxz), 5, -5):
        tmpmask = alt > 90 - (minz_aux)
        if usermask is not None:
            tmpmask = tmpmask & usermask
        tmpGals = theseGals.copy()

        if len(tmpGals[tmpmask]) > 0:
            cur_maxp = (
                tmpGals[tmpmask][testedProba].max() / theseGals[testedProba].max()
            )
            if maxz == minz_aux:
                maxp = cur_maxp
                mask = tmpmask
                thisminz = minz_aux
            if cur_maxp > zenithWeighting * maxp:
                mask = tmpmask
                thisminz = minz_aux
            else:
                thisminz = minz_aux + 5
                break
    if UsePix:
        mask = alt > 90 - (thisminz + FOV)
        if usermask is not None:
            mask = mask & usermask
    return mask, thisminz


def FulfillsRequirementGreyObservations(time, theseGals, obspar):
    """
    Galaxies at an allowed distance from the Moon at ``time``: between
    ``obspar.minMoonSourceSeparation`` and ``obspar.maxMoonSourceSeparation``
    while the Moon is above ``obspar.moonDown``, all of them otherwise.
    """
    limits = moon_separation_limits(time, obspar)
    if limits is None:
        return np.ones(len(theseGals), dtype=bool)

    ra = np.asarray(theseGals["RAJ2000"], dtype=float)
    dec = np.asarray(theseGals["DEJ2000"], dtype=float)
    _, separations = horizon_coordinates(
        ra, dec, unit_vectors(ra, dec), time, obspar.location, moon_cuts=limits
    )

    # Mask
    greymask = (separations > limits[0]) & (separations < limits[1])
    return greymask


def GetEarthOccultedPix(
    nside,
    is_nested,
    time,
    earth_radius,
    earth_sep,
    satellitePosition,
    satelliteLocation,
):
    # The centre of the Earth is seen from the satellite in the direction
    # opposite to the geocentric position of the satellite. That position is
    # given along the axes of the ICRS, so the angles of the opposite vector
    # are a right ascension and a declination. (They were taken for an azimuth
    # and an altitude at the satellite, which put the Earth some 90 deg away
    # from the nadir.) ``time`` and ``satelliteLocation`` are not needed.
    distance_to_satellite = np.linalg.norm(satellitePosition)
    earth_dec = np.arcsin(-satellitePosition[2] / distance_to_satellite)
    earth_ra = np.arctan2(-satellitePosition[1], -satellitePosition[0])

    angle_of_occlusion = np.arcsin(earth_radius / distance_to_satellite)

    earthCoord_equatorial = SkyCoord(earth_ra * u.rad, earth_dec * u.rad, frame="icrs")

    earth_phipix = np.deg2rad(earthCoord_equatorial.ra.deg)
    earth_thetapix = 0.5 * np.pi - np.deg2rad(earthCoord_equatorial.dec.deg)
    earth_xyzpix = hp.ang2vec(earth_thetapix, earth_phipix)
    earth_occulted_pix = hp.query_disc(
        nside,
        earth_xyzpix,
        np.deg2rad(np.rad2deg(angle_of_occlusion) + earth_sep),
        nest=is_nested,
    )
    return earth_occulted_pix, earthCoord_equatorial


def _direction_of_body(name, time, satellitePosition=None):
    """
    Direction in which the Sun or the Moon is seen, along the axes of the ICRS.

    Parameters
    ----------
    name : str
        "sun" or "moon".
    time : datetime.datetime or astropy.time.Time
        Time of the observation.
    satellitePosition : array-like, optional
        Geocentric position of the observer in km, along the axes of the ICRS
        (as given by `GetSatellitePositions`). Without it the body is seen
        from the centre of the Earth, which moves the Moon by up to 1 deg for
        a satellite in low Earth orbit.

    Returns
    -------
    astropy.coordinates.SkyCoord
        The direction, without distance.
    """
    # Geocentric position. Its angles are those seen from the Earth; the
    # position must not be transformed to the ICRS, whose origin is the
    # barycentre of the solar system: from there the Moon is seen opposite to
    # the Sun, and the Sun anywhere.
    body = get_body(name, Time(time))
    xyz = body.cartesian.xyz.to_value(u.km)
    if satellitePosition is not None:
        xyz = xyz - np.asarray(satellitePosition, dtype=float)
    return SkyCoord(
        np.arctan2(xyz[1], xyz[0]) * u.rad,
        np.arcsin(xyz[2] / np.linalg.norm(xyz)) * u.rad,
        frame="icrs",
    )


def GetMoonOccultedPix(nside, is_nested, moon_sep, time, satellitePosition=None):
    """
    Pixels within ``moon_sep`` degrees of the Moon, and the direction of the
    Moon, seen from ``satellitePosition`` (see `_direction_of_body`).
    """
    MoonCoord_equatorial = _direction_of_body("moon", time, satellitePosition)
    phipix_moon = np.deg2rad(MoonCoord_equatorial.ra.deg)
    thetapix_moon = 0.5 * np.pi - np.deg2rad(MoonCoord_equatorial.dec.deg)
    moon_xyzpix = hp.ang2vec(thetapix_moon, phipix_moon)
    moon_occulted_pix = hp.query_disc(
        nside, moon_xyzpix, np.deg2rad(moon_sep), nest=is_nested
    )
    return moon_occulted_pix, MoonCoord_equatorial


def GetSunOccultedPix(nside, is_nested, sun_sep, time, satellitePosition=None):
    """
    Pixels within ``sun_sep`` degrees of the Sun, and the direction of the
    Sun, seen from ``satellitePosition`` (see `_direction_of_body`).
    """
    SunCoord_equatorial = _direction_of_body("sun", time, satellitePosition)
    phipix_sun = np.deg2rad(SunCoord_equatorial.ra.deg)
    thetapix_sun = 0.5 * np.pi - np.deg2rad(SunCoord_equatorial.dec.deg)
    sun_xyzpix = hp.ang2vec(thetapix_sun, phipix_sun)
    sun_occulted_pix = hp.query_disc(
        nside, sun_xyzpix, np.deg2rad(sun_sep), nest=is_nested
    )
    return sun_occulted_pix, SunCoord_equatorial


def OccultationCut(
    prob,
    is_nested,
    nside,
    time,
    obspar,
    satellitePosition,
    satelliteLocation,
):
    """
    Mask in the pixels that are occulted by Earth, Sun and Moon
    """
    minProbcut = obspar.minProbcut
    sun_sep = obspar.sunDown
    moon_sep = obspar.moonDown
    earth_sep = obspar.EarthDown

    pixlist = []
    pprob = prob

    mOcc = hp.ma(pprob)
    maskOcc = np.zeros(hp.nside2npix(nside), dtype=bool)
    mpixels = []

    mEarth, _posEarth = GetEarthOccultedPix(
        nside, is_nested, time, 6371, earth_sep, satellitePosition, satelliteLocation
    )
    mpixels.extend(mEarth)

    mSun, _posSun = GetSunOccultedPix(
        nside, is_nested, sun_sep, time, satellitePosition
    )
    mpixels.extend(mSun)

    mMoon, _poSMoon = GetMoonOccultedPix(
        nside, is_nested, moon_sep, time, satellitePosition
    )
    mpixels.extend(mMoon)

    pixlist.extend(mpixels)

    maskOcc[mSun] = 1
    maskOcc[mMoon] = 1
    maskOcc[mEarth] = 1

    mOcc.mask = maskOcc

    yprob = ma.masked_array(pprob, mOcc.mask)

    if np.sum(yprob) < minProbcut:
        ObsBool = False
    else:
        ObsBool = True

    return ObsBool, yprob, pixlist


def SAA_Times(
    duration,
    start_time,
    current_time,
    SatelliteName,
    saa,
    SatTimes,
    step,
    doPlot,
    dirName,
    datasetDir,
    SAAThreshold,
    igrfcoeffs=None,
):
    SatTimes = []
    i = 0
    saa = []
    while current_time <= start_time + datetime.timedelta(minutes=duration):
        SatelliteTime = GetSatelliteTime(SatelliteName, current_time)

        saa.append(
            Tools.is_in_saa_opt(
                SatelliteName, SatelliteTime, SAAThreshold, datasetDir, igrfcoeffs
            )
        )
        SatTimes.append(current_time)

        current_time += step
        i += 1

    saa_numeric = [1 if value else 0 for value in saa]
    # Plot
    if doPlot:
        path = Path(f"{dirName}/SAAPlot")
        if not path.exists():
            path.mkdir(parents=True)
        plt.figure(figsize=(12, 6))
        plt.plot(
            SatTimes, saa_numeric, drawstyle="steps-post", label="SAA (True=1, False=0)"
        )
        # plt.title("SAA Times")
        plt.xlabel("Time")
        plt.ylabel("SAA Status")
        plt.ylim(-0.1, 1.1)  # Set limits to make binary values clear
        plt.legend()
        plt.grid(True)
        plt.savefig(f"{path}/SAA_Times.png")
    return SatTimes, saa


def GetBestGridPos2D(
    prob,
    is_nested,
    highres,
    HRnside,
    reducedNside,
    newpix,
    radius,
    maxRuns,
    Occultedpixels,
    doPlot,
    dirName,
    n_sides,
    ipixlistHR,
    minProbcut,
):
    dp_dV_FOV = []
    ra = []
    dec = []
    newpixfinal = []
    sum_PGW = []
    prob1 = prob[newpix]
    newpix = newpix[np.argsort(prob1)[::-1]]
    rotation = 0

    for i in range(len(newpix)):
        if n_sides == 0:
            xyzpix = hp.pix2vec(reducedNside, newpix[i], nest=is_nested)
            # xyzpix = np.column_stack(xyzpix1)
            ipix_discfull = hp.query_disc(
                HRnside, xyzpix, np.deg2rad(radius), nest=is_nested
            )
        elif n_sides > 0:
            theta, phi = hp.pix2ang(reducedNside, newpix[i], nest=is_nested)
            ra_center = np.rad2deg(phi)
            dec_center = 90 - np.rad2deg(theta)
            vertices = Tools.get_regular_polygon_vertices(
                ra_center, dec_center, radius, n_sides, rotation
            )
            ipix_discfull = hp.query_polygon(
                HRnside, vertices, inclusive=True, nest=is_nested
            )
        else:
            raise ValueError("Shape must be 'circle' or 'polygon'.")

        # Probability in the pixels that no earlier position covers, and in
        # the whole field of view
        m_ipix_discfull = uncovered(ipixlistHR, ipix_discfull)
        HRprob = highres[m_ipix_discfull].sum()
        HRprobf = highres[ipix_discfull].sum()

        if HRprob > minProbcut:
            # Only a position that is kept covers its pixels
            mark_covered(ipixlistHR, m_ipix_discfull)
            sum_PGW.append(HRprob)
            dp_dV_FOV.append(HRprobf)
            newpixfinal.append(newpix[i])
            theta, phi = hp.pix2ang(reducedNside, newpix[i], nest=is_nested)
            ra.append(np.degrees(phi))  # RA in degrees
            dec.append(90 - np.degrees(theta))

    if len(dp_dV_FOV) > 0:
        logger.info(f"Sum_PGW: {sum(sum_PGW)}")
        cat_pix = Table(
            [newpixfinal, ra, dec, dp_dV_FOV],
            names=("PIX", "PIXRA", "PIXDEC", "PIXFOVPROB"),
        )

        sortcat1 = cat_pix[np.flipud(np.argsort(cat_pix["PIXFOVPROB"]))]
        first_values = sortcat1[:maxRuns]

    else:
        raise ValueError("No pointing were found with current minProbCut")

    if doPlot:
        hp.gnomview(
            highres,
            rot=(first_values["PIXRA"][0], first_values["PIXDEC"][0]),
            xsize=500,
            ysize=500,
            nest=is_nested,
        )

        path = Path(f"{dirName}/GridPlot")
        if not path.exists():
            path.mkdir(parents=True)

        if n_sides > 0:
            for ra1, dec1 in zip(first_values["PIXRA"], first_values["PIXDEC"]):
                # Get unit vector vertices (assumed in Cartesian coords)
                vertices_radec = Tools.get_regular_polygon_vertices(
                    ra1, dec1, radius, n_sides, rotation
                )
                # Convert Cartesian to angular (theta, phi)
                theta, phi = hp.vec2ang(vertices_radec)  # in radians
                ra_deg = np.degrees(phi)
                dec_deg = 90 - np.degrees(theta)

                hp.projplot(
                    ra_deg,
                    dec_deg,
                    "r",
                    markersize=4,
                    lonlat=True,
                    coord="C",  # RA/Dec mode
                )
                hp.projplot(
                    np.append(ra_deg, ra_deg[0]),
                    np.append(dec_deg, dec_deg[0]),
                    "r-",
                    linewidth=1,
                    lonlat=True,
                    coord="C",
                )

        hp.graticule()
        try:
            tt, pp = hp.pix2ang(reducedNside, Occultedpixels, nest=is_nested)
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
            logger.error(f"{e}: no occulted pix")

        hp.visufunc.projscatter(
            first_values["PIXRA"],
            first_values["PIXDEC"],
            marker=".",
            color="b",
            lonlat=True,
            coord="C",
        )

        plt.savefig(f"{path}/Grid_Pointing.png", bbox_inches="tight")
        plt.close()

    return first_values


def GetBestGridPos3D(
    prob,
    is_nested,
    cat,
    galpix,
    newpix,
    FOV,
    totaldPdV,
    HRnside,
    n_sides,
    maxRuns,
    doPlot,
    dirName,
    reducedNside,
    Occultedpixels,
    minProbCut,
):
    prob1 = prob[newpix]
    galpix = galpix[np.argsort(prob1)[::-1]]
    SelectedGals = galpix
    dp_dV_FOV = []
    BestGalsRA = []
    BestGalsDec = []

    # Positions and weights of the galaxies, computed once. The loop below
    # gives the same sums as ComputePGalinFOV on a catalogue from which the
    # galaxies of the accepted positions are removed one after the other.
    galaxies = co.SkyCoord(
        cat["RAJ2000"], cat["DEJ2000"], frame="icrs", unit=(u.deg, u.deg)
    )
    lon, lat = galaxies.ra.deg, galaxies.dec.deg
    xyz = unit_vectors(lon, lat)
    if n_sides > 0:
        galaxies_xyz = galaxies.cartesian.xyz.value.T
    weights = np.asarray(cat["dp_dV"])
    # Galaxies that are in none of the accepted fields of view
    remaining = np.ones(len(cat), dtype=bool)

    centre_lon, centre_lat = SelectedGals.ra.deg, SelectedGals.dec.deg
    for element in range(len(SelectedGals)):
        if n_sides == 0:
            inside = within_circle(
                lon, lat, xyz, centre_lon[element], centre_lat[element], FOV
            )
        elif n_sides > 0:
            # The vertices are at FOV from the centre: only galaxies within
            # that distance can be inside the polygon
            near = np.flatnonzero(
                xyz @ unit_vectors(centre_lon[element], centre_lat[element])
                >= np.cos(np.deg2rad(FOV) + MARGIN)
            )
            vertices = Tools.get_regular_polygon_vertices(
                centre_lon[element], centre_lat[element], FOV, n_sides, 0
            )
            inside = near[
                Tools.points_in_spherical_polygon(vertices, galaxies_xyz[near])
            ]
        else:
            raise ValueError("Shape must be 'circle' or 'polygon'.")

        new = inside[remaining[inside]]
        if weights[new].sum() / totaldPdV > minProbCut:
            dp_dV_FOV.append(weights[inside].sum() / totaldPdV)
            BestGalsRA.append(centre_lon[element])
            BestGalsDec.append(centre_lat[element])
            remaining[inside] = False

    # As before, the plot below shows the galaxies left outside these positions
    cat = cat[remaining]

    if len(dp_dV_FOV) > 0:
        logger.info(f"sum(dp_dV_FOV) {sum(dp_dV_FOV)}")
        cat_pix = Table(
            [BestGalsRA, BestGalsDec, dp_dV_FOV],
            names=("PIXRA", "PIXDEC", "PIXFOVPROB"),
        )

        sortcat = cat_pix[np.flipud(np.argsort(cat_pix["PIXFOVPROB"]))]
        first_values = sortcat[:maxRuns]

    else:
        raise ValueError("No pointing were found with current minProbCut")

    if doPlot:
        path = Path(f"{dirName}/GridPlot")
        if not path.exists():
            path.mkdir(parents=True)

        # mpl.rcParams.update({'font.size':14})
        hp.gnomview(
            prob,
            rot=(first_values["PIXRA"][0], first_values["PIXDEC"][0]),
            xsize=500,
            ysize=500,
            nest=is_nested,
        )
        hp.graticule()

        # Filter out rows with NaN in dp_dV
        mask = ~np.isnan(cat["dp_dV"])
        cat_clean = cat[mask]

        # Sort descending by dp_dV
        cat_sorted = cat_clean.copy()
        cat_sorted.sort("dp_dV", reverse=True)
        # Select top 100 galaxies with highest dp_dV
        top100 = cat_sorted[:500]

        # One collection for all points: projplot makes a line per point
        hp.visufunc.projscatter(
            top100["RAJ2000"],
            top100["DEJ2000"],
            marker=".",
            color="r",
            lonlat=True,
            coord="C",
        )

        try:
            tt, pp = hp.pix2ang(reducedNside, Occultedpixels, nest=is_nested)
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
            logger.error(f"{e}: No occulted pix")

        hp.visufunc.projscatter(
            first_values["PIXRA"],
            first_values["PIXDEC"],
            marker=".",
            color="b",
            lonlat=True,
            coord="C",
        )
        plt.savefig(f"{path}/Grid_Pointing.png")
        plt.close()

    return first_values
