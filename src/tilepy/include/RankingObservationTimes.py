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
#           Tools to rank the observations from the largest to the lowest probability covered,
#           adding the observability window of each of them, which gives a comprehensive view
##################################################################################################

import datetime
import logging
import re
from collections import namedtuple
from pathlib import Path

import astropy.coordinates as co
import healpy as hp
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import AltAz, SkyCoord, get_body
from astropy.io import ascii
from astropy.table import Table
from astropy.time import Time
from matplotlib import cm
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from sklearn.cluster import AgglomerativeClustering

from .PointingTools import FilterGalaxies, LoadGalaxies, Tools

__all__ = [
    "EvolutionPlot",
    "GetObservationPeriod",
    "GetVisibility",
    "LoadPointingFile",
    "PGGPGalinFOV",
    "PGinFOV",
    "PlotAccRegionTimePix",
    "PlotAccRegionTimeRadec",
    "ProbabilitiesinPointings2D",
    "ProbabilitiesinPointings3D",
    "RankingTimes",
    "RankingTimes_2D",
    "Ranking_Space",
    "Ranking_Space_AI",
    "Sortingby",
    "VisibilityWindow",
]

logger = logging.getLogger(__name__)


def LoadPointingFile(tpointingFile):
    """
    Load pointings from a file.

    Reads a pointings file with columns for time, RA, and Dec, returning an
    astropy Table with the loaded pointings.

    Parameters
    ----------
    tpointingFile : str
        Path to the pointing file to load.

    Returns
    -------
    Pointings : astropy.table.Table
        Table containing the pointings with columns: 'Pointing', 'Time',
        'RA[deg]', and 'DEC[deg]'.

    Notes
    -----
    The input file should contain the following columns (whitespace-delimited):
        - time1: Date part of the timestamp (string)
        - time2: Time part of the timestamp (string, may include fractional seconds)
        - ra: Right ascension in degrees (string/float)
        - dec: Declination in degrees (string/float)

    """

    logger.info(f"Loading pointings from {tpointingFile}")
    (
        time1,
        time2,
        ra,
        dec,
    ) = np.genfromtxt(
        tpointingFile,
        usecols=(0, 1, 2, 3),
        dtype="str",
        skip_header=1,
        delimiter=" ",
        unpack=True,
    )  # ra, dec in degrees
    time1 = np.atleast_1d(time1)
    time2 = np.atleast_1d(time2)

    ra = np.atleast_1d(ra)
    dec = np.atleast_1d(dec)

    time = []
    for i, t1 in enumerate(time1):
        t2 = time2[i]
        time.append(
            (t1 + " " + t2.split(":")[0] + ":" + t2.split(":")[1]).split('"')[1]
        )

    ra = ra.astype(float)
    dec = dec.astype(float)

    index_list = list(range(len(ra)))
    Pointings = Table(
        [index_list, time, ra, dec], names=("Pointing", "Time", "RA[deg]", "DEC[deg]")
    )

    return Pointings


def _parse_pointing_time(time):
    """Time of a pointing file as a datetime: the seconds are optional."""
    try:
        return datetime.datetime.strptime(time, "%Y-%m-%d %H:%M:%S.%f")
    except ValueError:
        try:
            return datetime.datetime.strptime(time, "%Y-%m-%d %H:%M:%S")
        except ValueError:
            return datetime.datetime.strptime(time, "%Y-%m-%d %H:%M")


def _step_altitudes(times, sources, obsLoc):
    """
    Altitude of positions at the start of each pointing of a schedule.

    Parameters
    ----------
    times : list of datetime.datetime
        Start of the pointings.
    sources : astropy.coordinates.SkyCoord
        The positions.
    obsLoc : astropy.coordinates.EarthLocation
        Location of the observatory.

    Returns
    -------
    altitudes : numpy.ndarray
        Altitudes in degrees at each time and 30 minutes after the last one,
        along the last axis. The first axes are the ones of ``sources``.
    """
    steps = Time([*times, times[-1] + datetime.timedelta(minutes=30)])
    # A single transformation for all the positions and times
    frame = AltAz(obstime=steps, location=obsLoc)
    return sources.reshape((*sources.shape, 1)).transform_to(frame).alt.deg


def VisibilityWindow(ObservationTime, Pointing, obspar, dirName):
    """
    Compute visibility windows and zenith angles for each pointing.

    Parameters
    ----------
    ObservationTime : datetime.datetime
        Not used, the windows are computed from the time of the first pointing.
        Kept for backward compatibility.
    Pointing : astropy.table.Table
        Table with pointing information (columns: 'Time', 'RA[deg]', 'DEC[deg]').
    obspar : object
        Observation parameters (must have 'duration', 'maxZenith', 'location').
    dirName : str
        Not used. Kept for backward compatibility.

    Returns
    -------
    Pointing : astropy.table.Table
        The input Table with added columns:
        'Observation window', 'Array of zenith angles', 'Zenith angles in steps'.

    """

    source = SkyCoord(
        Pointing["RA[deg]"], Pointing["DEC[deg]"], frame="icrs", unit=(u.deg, u.deg)
    )
    window_arr = []
    zenith_arr = []

    times = [_parse_pointing_time(time) for time in Pointing["Time"]]
    timeInitial = times[0] - datetime.timedelta(minutes=obspar.duration)
    # The Sun and the Moon are the same for all the pointings, and a single
    # transformation gives the horizontal coordinates of all of them
    ephemeris = _period_ephemeris(timeInitial, obspar)
    sourcealtazs = source[:, np.newaxis].transform_to(ephemeris.frame)
    for s, msourcealtazs in zip(source, sourcealtazs):
        window, zenith = GetObservationPeriod(
            timeInitial, s, obspar, ephemeris=ephemeris, msourcealtazs=msourcealtazs
        )
        window_arr.append(window)
        zenith_arr.append(zenith)

    Pointing["Observation window"] = window_arr
    Pointing["Array of zenith angles"] = zenith_arr
    Pointing["Zenith angles in steps"] = _step_altitudes(times, source, obspar.location)

    return Pointing


# Positions of the Sun and the Moon during the search of an observation period
_PeriodEphemeris = namedtuple(
    "_PeriodEphemeris",
    ["times", "frame", "sunAlt", "moonAltAz", "moonAlt", "moonPhase"],
)


def _period_ephemeris(inputtime0, obspar):
    """
    Sun and Moon positions at the times sampled by ``GetObservationPeriod``.

    The times are 1000 per night for ``obspar.maxNights`` nights after
    ``inputtime0``: over 12 hours for the first night if it has started, over
    24 hours otherwise. Neither the times nor the positions depend on the
    position to observe.

    Parameters
    ----------
    inputtime0 : datetime.datetime
        Start of the period to consider.
    obspar : ObservationParameters
        Observation parameters.

    Returns
    -------
    ephemeris : _PeriodEphemeris
        The times, their horizontal frame at the observatory, the altitude of
        the Sun in degrees, the horizontal coordinates of the Moon and its
        altitude in degrees at these times, and the phase of the Moon at
        ``inputtime0`` in percent.
    """
    nights = obspar.maxNights
    inputtime = Time(inputtime0)
    initialframe = AltAz(obstime=inputtime, location=obspar.location)
    suninitial = get_body("sun", inputtime).transform_to(initialframe)

    if suninitial.alt < obspar.sunDown * u.deg:
        hoursinDay = 12
    else:
        hoursinDay = 24
    delta_day = np.linspace(0, hoursinDay + 24 * (nights - 1), 1000 * nights) * u.hour

    times = inputtime + delta_day
    frame = AltAz(obstime=times, location=obspar.location)
    sunaltazs = get_body("sun", times).transform_to(frame)
    moonaltazs = get_body("moon", times).transform_to(frame)

    return _PeriodEphemeris(
        times,
        frame,
        sunaltazs.alt.deg,
        moonaltazs,
        moonaltazs.alt.deg,
        Tools.MoonPhase(inputtime0, obspar),
    )


def GetObservationPeriod(
    inputtime0, msource, obspar, ephemeris=None, msourcealtazs=None
):
    """
    Compute the period during which a position can be observed.

    The period starts at the first and ends at the last time, within
    ``obspar.maxNights`` nights after ``inputtime0``, at which the position is
    above the zenith angle cut during dark time (and grey time, if
    ``obspar.useGreytime`` is set), as defined by the visibility parameters of
    ``obspar``.

    Parameters
    ----------
    inputtime0 : datetime.datetime
        Start of the period to consider.
    msource : astropy.coordinates.SkyCoord
        Position to observe.
    obspar : ObservationParameters
        Observation parameters.
    ephemeris : optional
        Positions of the Sun and the Moon for ``inputtime0`` and ``obspar``,
        computed if not given.
    msourcealtazs : astropy.coordinates.SkyCoord, optional
        Horizontal coordinates of ``msource`` at the times of ``ephemeris``,
        computed if not given. ``VisibilityWindow`` computes both once for
        all its pointings: they take most of the time.

    Returns
    -------
    window : str
        Observation period, as ``"start-->end"``, or ``"[]-->[]"`` if the
        position cannot be observed.
    altitudes : astropy.coordinates.Latitude
        Altitude of the position at the sampled times.
    """
    AltitudeCut = 90.0 - obspar.maxZenith
    moonDown = obspar.moonDown
    sunDown = obspar.sunDown

    if ephemeris is None:
        ephemeris = _period_ephemeris(inputtime0, obspar)
    times = ephemeris.times
    sunAlt = ephemeris.sunAlt
    moonAlt = ephemeris.moonAlt

    if msourcealtazs is None:
        msourcealtazs = msource.transform_to(ephemeris.frame)
    sourceAlt = msourcealtazs.alt.deg

    # Dark time
    selection = (sunAlt < sunDown) & (sourceAlt > AltitudeCut) & (moonAlt < moonDown)
    if obspar.useGreytime:
        MoonDistance = msourcealtazs.separation(ephemeris.moonAltAz).deg
        selectionGreyness = (
            (moonAlt < obspar.moonGrey)
            & (moonAlt > moonDown)
            & (ephemeris.moonPhase < obspar.moonPhase)
            & (sunAlt < sunDown)
            & (MoonDistance > obspar.minMoonSourceSeparation)
            & (MoonDistance < obspar.maxMoonSourceSeparation)
            & (sourceAlt > AltitudeCut)
        )
        selection = selection | selectionGreyness

    selected = np.flatnonzero(selection)
    if len(selected) == 0:
        return "[]-->[]", msourcealtazs.alt

    # First and last of the selected times
    ends = selected[[0, -1]]
    if obspar.useGreytime:
        ScheduledTimes = Time(times.mjd[ends], format="mjd").iso
    else:
        ScheduledTimes = times[ends].iso
    return (
        ScheduledTimes[0].split(".")[0] + "-->" + ScheduledTimes[1].split(".")[0]
    ), msourcealtazs.alt


def GetVisibility(time, radecs, maxZenith, obsLoc):
    """
    Altitude of a position at the start of each pointing of a schedule.

    Parameters
    ----------
    time : sequence of str
        Start of the pointings, as ``"YYYY-MM-DD HH:MM"``, with optional
        seconds.
    radecs : astropy.coordinates.SkyCoord
        The position.
    maxZenith : float
        Maximum zenith angle of the observations, in degrees.
    obsLoc : astropy.coordinates.EarthLocation
        Location of the observatory.

    Returns
    -------
    window : str
        First and last of the times at which the position is above the zenith
        angle cut, as ``"HH:MM:SS-HH:MM:SS"``. Empty if there is none.
    altitude : list of float
        Altitude of the position in degrees at each time, and 30 minutes
        after the last one.
    """
    times = [_parse_pointing_time(t) for t in time]
    altitude = list(np.moveaxis(_step_altitudes(times, radecs, obsLoc), -1, 0))

    # 30 minutes after the last time counts as the last time
    visibility = [
        t for t, alt in zip([*times, times[-1]], altitude) if alt > 90.0 - maxZenith
    ]

    if visibility:
        window = (
            visibility[0].strftime("%H:%M:%S")
            + "-"
            + visibility[-1].strftime("%H:%M:%S")
        )
    else:
        # Never above the zenith angle cut at these times
        window = ""
    return window, altitude


def _unit_vectors(ra, dec):
    """Unit vectors of positions in degrees, as an array of shape (n, 3)."""
    ra = np.deg2rad(np.asarray(ra, dtype=float))
    dec = np.deg2rad(np.asarray(dec, dtype=float))
    cosdec = np.cos(dec)
    return np.column_stack([cosdec * np.cos(ra), cosdec * np.sin(ra), np.sin(dec)])


def ProbabilitiesinPointings3D(
    cat, galPointing, FOV, totaldPdV, prob, is_nested, nside
):
    """
    Add the GW and galaxy probabilities in their field of view to pointings.

    Parameters
    ----------
    cat : astropy.table.Table
        Galaxies, with columns 'RAJ2000', 'DEJ2000' and 'dp_dV'.
    galPointing : astropy.table.Table
        Pointings, with columns 'RA[deg]' and 'DEC[deg]'.
    FOV : float
        Radius of the field of view, in degrees.
    totaldPdV : float
        Normalisation of the galaxy probability.
    prob : numpy.ndarray
        HEALPix map of the GW probability.
    is_nested : bool
        Whether the map is in NESTED ordering.
    nside : int
        Resolution of the map.

    Returns
    -------
    galPointing : astropy.table.Table
        The input table with the columns 'Pgw' and 'Pgal', rounded to 4
        decimals.
    """
    ra = galPointing["RA[deg]"]
    dec = galPointing["DEC[deg]"]
    PGW = []
    PGAL = []

    # The positions of the galaxies are the same for all the pointings
    catVec = _unit_vectors(cat["RAJ2000"], cat["DEJ2000"])
    for i in range(len(ra)):
        pgwcircle, pgalcircle = PGGPGalinFOV(
            cat, ra[i], dec[i], prob, is_nested, totaldPdV, FOV, nside, catVec=catVec
        )
        PGW.append(float(f"{pgwcircle:1.4f}"))
        PGAL.append(float(f"{pgalcircle:1.4f}"))

    galPointing["Pgw"] = PGW
    galPointing["Pgal"] = PGAL

    return galPointing


def PGGPGalinFOV(cat, ra, dec, prob, is_nested, totaldPdV, FOV, nside, catVec=None):
    """
    GW and galaxy probabilities inside the field of view of a pointing.

    Parameters
    ----------
    cat : astropy.table.Table
        Galaxies, with columns 'RAJ2000', 'DEJ2000' and 'dp_dV'.
    ra, dec : float
        Centre of the field of view, in degrees.
    prob : numpy.ndarray
        HEALPix map of the GW probability.
    is_nested : bool
        Whether the map is in NESTED ordering.
    totaldPdV : float
        Normalisation of the galaxy probability.
    FOV : float
        Radius of the field of view, in degrees.
    nside : int
        Resolution of the map.
    catVec : numpy.ndarray, optional
        Unit vectors of the galaxies, of shape (n, 3). They are computed if
        not given; ``ProbabilitiesinPointings3D`` computes them once for all
        its pointings.

    Returns
    -------
    P_GW : float
        Sum of the map over the pixels in the field of view.
    Pgal_inFoV : float
        Sum of ``dp_dV`` over the galaxies in the field of view, divided by
        ``totaldPdV``.
    """
    targetCoordpointing = co.SkyCoord(ra, dec, frame="icrs", unit=(u.deg, u.deg))
    dp_dV = cat["dp_dV"]

    # Array of indices of pixels inside circle of FoV

    radius = FOV
    t = 0.5 * np.pi - targetCoordpointing.dec.rad
    p = targetCoordpointing.ra.rad

    # print('t, p, targetCoord[0].ra.deg, targetCoord[0].dec.deg', t, p, targetCoord.ra.deg, targetCoord.dec.deg)
    xyz = hp.ang2vec(t, p)

    ipix_disc = hp.query_disc(nside, xyz, np.deg2rad(radius), nest=is_nested)
    P_GW = prob[ipix_disc].sum()

    # The separation is only computed for the galaxies around the field of
    # view. They are found with a scalar product, with a margin of 0.01 deg
    # that is far above its rounding errors.
    if catVec is None:
        catVec = _unit_vectors(cat["RAJ2000"], cat["DEJ2000"])
    near = np.flatnonzero(catVec @ xyz >= np.cos(np.deg2rad(min(radius + 0.01, 180.0))))
    targetCoordcat = co.SkyCoord(
        np.asarray(cat["RAJ2000"])[near],
        np.asarray(cat["DEJ2000"])[near],
        frame="icrs",
        unit=(u.deg, u.deg),
    )
    inFoV = np.zeros(len(catVec), dtype=bool)
    inFoV[near] = targetCoordcat.separation(targetCoordpointing).deg <= radius
    Pgal_inFoV = dp_dV[inFoV].sum() / totaldPdV

    return P_GW, Pgal_inFoV


def ProbabilitiesinPointings2D(Pointing, FOV, prob, is_nested, nside):
    ra = Pointing["RA[deg]"]
    dec = Pointing["DEC[deg]"]
    PGW = []
    PGAL = []
    for i in range(len(ra)):
        pgwcircle = PGinFOV(ra[i], dec[i], prob, is_nested, FOV, nside)
        PGW.append(float(f"{pgwcircle:1.4f}"))
        PGAL.append(float(f"{0:1.4f}"))

    Pointing["Pgw"] = PGW
    Pointing["Pgal"] = PGAL

    return Pointing


def PGinFOV(ra, dec, prob, is_nested, radius, nside):
    targetCoordpointing = co.SkyCoord(ra, dec, frame="icrs", unit=(u.deg, u.deg))

    # Array of indices of pixels inside circle of FoV

    t = 0.5 * np.pi - targetCoordpointing.dec.rad
    p = targetCoordpointing.ra.rad

    # print('t, p, targetCoord[0].ra.deg, targetCoord[0].dec.deg', t, p, targetCoord.ra.deg, targetCoord.dec.deg)
    xyz = hp.ang2vec(t, p)

    ipix_disc = hp.query_disc(nside, xyz, np.deg2rad(radius), nest=is_nested)
    P_GW = prob[ipix_disc].sum()

    return P_GW


def Sortingby(galPointing, name, exposure):
    gggalPointing = galPointing[np.flipud(np.argsort(galPointing["Pgal"]))]
    prioritygal = list(range(len(galPointing["Pgal"])))
    ra = gggalPointing["RA[deg]"]
    dec = gggalPointing["DEC[deg]"]
    coord = SkyCoord(ra, dec, unit="deg")
    # print(coord.to_string('hmsdms'))
    gggalPointing["RA(HH:MM:SS) Dec (DD:MM:SS)"] = coord.to_string("hmsdms")
    gggalPointing["PriorityGal"] = prioritygal
    gggalPointing.remove_column("Array of zenith angles")
    gggalPointing.remove_column("Zenith angles in steps")

    # Prepare filename which is going to be complete
    gwgalPointing = gggalPointing[np.flipud(np.argsort(gggalPointing["Pgw"]))]
    prioritygw = list(range(len(galPointing["Pgw"])))
    gwgalPointing["PriorityGW"] = prioritygw

    # gwgalPointing.remove_column('Array of zenith angles')
    # gwgalPointing.remove_column('Zenith angles in steps')
    # print(gwgalPointing)
    outfilename = f"{name}/RankingObservationTimes_Complete.txt"
    ascii.write(
        gwgalPointing[np.argsort(gwgalPointing["Pointing"])],
        outfilename,
        overwrite=True,
    )

    gwgalPointing.remove_column("Pgal")
    gwgalPointing.remove_column("Pgw")
    gwgalPointing.remove_column("PriorityGW")
    gwgalPointing.rename_column("PriorityGal", "Priority")
    gwgalPointing.remove_column("RA(HH:MM:SS) Dec (DD:MM:SS)")
    outfilename = f"{name}/RankingObservationTimes_forShifters.txt"
    ascii.write(
        gwgalPointing[np.argsort(gwgalPointing["Pointing"])],
        outfilename,
        overwrite=True,
    )

    gwgalPointing.remove_column("Observation window")
    gwgalPointing.remove_column("Priority")
    logger.info(f"Name: {name}")

    target = [
        (name.split("/")[-1] + "_{0}").format(element)
        for element in gwgalPointing["Pointing"]
    ]
    gwgalPointing["Target"] = target
    gwgalPointing.rename_column("Pointing", "Id")
    gwgalPointing["Duration"] = exposure

    gwgalPointing_TH = gwgalPointing[
        "Target", "Id", "RA[deg]", "DEC[deg]", "Time", "Duration"
    ]

    # gwgalPointing_TH = gwgalPointing[new_order]
    outfilename = f"{name}/RankingObservationTimes_forAlerter.txt"
    ascii.write(
        gwgalPointing_TH[np.argsort(gwgalPointing_TH["Id"])],
        outfilename,
        overwrite=True,
    )


# Colors of the curves of the altitude vs time plot. The order keeps adjacent
# colors distinguishable with color vision deficiencies.
EVOLUTION_PLOT_COLORS = [
    "#2a78d6",  # blue
    "#eb6834",  # orange
    "#1baf7a",  # aqua
    "#eda100",  # yellow
    "#e87ba4",  # magenta
    "#008300",  # green
    "#6250d6",  # violet
    "#e34948",  # red
]
# Line styles, changed after every full cycle of colors
EVOLUTION_PLOT_LINESTYLES = [
    "-",
    (0, (6, 2)),  # dashed
    (0, (1, 1.5)),  # dotted
    (0, (6, 2, 1, 2)),  # dash-dot
    (0, (12, 3)),  # long dashes
    (0, (6, 2, 1, 2, 1, 2)),  # dash-dot-dot
]
# Distinct (color, line style) combinations, solid lines first
EVOLUTION_PLOT_STYLES = [
    (color, linestyle)
    for linestyle in EVOLUTION_PLOT_LINESTYLES
    for color in EVOLUTION_PLOT_COLORS
]


def EvolutionPlot(galPointing, tname, ObsArray, obspar):
    """
    Plot the altitude of each pointing as a function of time.

    The time axis is continuous, from the start of the first pointing to the
    end of the last one, so that gaps between non-consecutive pointings are
    shown at their true length. The altitude of every pointing is drawn over
    the whole interval, and the time slot during which each pointing is
    scheduled is highlighted on its curve.

    The pointings are ordered by decreasing GW probability, and each one gets
    a distinct combination of color and line style (8 colors, 6 line styles):
    the 8 most probable pointings are drawn with solid lines.

    Parameters
    ----------
    galPointing : astropy.table.Table
        Pointings, with columns 'Time', 'RA[deg]', 'DEC[deg]', 'Pgw' and 'Pgal'.
    tname : str
        Directory where the plot is saved.
    ObsArray : str
        Name of the observatory, used in the name of the plot.
    obspar : ObservationParameters
        Observation parameters (must have 'location' and 'duration', the
        duration of a pointing in minutes).

    Returns
    -------
    fig : matplotlib.figure.Figure
        The figure, saved as ``{tname}/AltitudevsTime_{ObsArray}.png``.
    """
    # Legend ordered by decreasing GW probability
    GWordered = galPointing[np.flipud(np.argsort(galPointing["Pgw"]))]
    sources = SkyCoord(
        GWordered["RA[deg]"], GWordered["DEC[deg]"], frame="icrs", unit=(u.deg, u.deg)
    )
    starts = Time(list(GWordered["Time"]))
    duration = obspar.duration * u.min

    # Continuous time axis, from the start of the first pointing to the end of
    # the last one, sampled at least every minute
    tstart = starts.min()
    tstop = starts.max() + duration
    span = (tstop - tstart).to_value(u.min)
    times = tstart + np.linspace(0, span, int(np.ceil(span)) + 1) * u.min
    altitudes = (
        sources[:, np.newaxis]
        .transform_to(AltAz(obstime=times[np.newaxis, :], location=obspar.location))
        .alt.deg
    )

    # Time slot during which each pointing is scheduled
    slots = starts[:, np.newaxis] + np.linspace(0, 1, 21) * duration
    slot_altitudes = (
        sources[:, np.newaxis]
        .transform_to(AltAz(obstime=slots, location=obspar.location))
        .alt.deg
    )

    fig = plt.figure(figsize=(18, 10))
    ax = fig.add_axes([0.1, 0.1, 0.6, 0.8])
    for i, row in enumerate(GWordered):
        color, linestyle = EVOLUTION_PLOT_STYLES[i % len(EVOLUTION_PLOT_STYLES)]
        ax.plot(
            times.datetime,
            altitudes[i],
            color=color,
            linestyle=linestyle,
            linewidth=2,
            label=f"{starts[i].strftime('%H:%M')} ra:{row['RA[deg]']:.2f} dec:{row['DEC[deg]']:.2f}"
            f" - Pgw:{100 * row['Pgw']:.3f} - Pgal:{100 * row['Pgal']:.3f}",
        )
        ax.plot(slots[i].datetime, slot_altitudes[i], color=color, linewidth=6)

    locator = mdates.AutoDateLocator()
    ax.xaxis.set_major_locator(locator)
    ax.xaxis.set_major_formatter(
        mdates.ConciseDateFormatter(locator, show_offset=False)
    )
    ax.set_xlim(tstart.datetime, tstop.datetime)
    ax.set_ylabel("Altitude (deg)", fontsize=14)
    ax.set_xlabel(f"Time (UTC) from {tstart.strftime('%Y-%m-%d %H:%M')}", fontsize=14)
    ax.grid()
    ax.legend(
        bbox_to_anchor=(1.02, 1),
        loc=2,
        borderaxespad=0.0,
        handlelength=4,
        title="Start of the pointing (thick line: scheduled observation)",
    )
    fig.savefig(f"{tname}/AltitudevsTime_{ObsArray}.png")
    return fig


def _total_galaxy_probability(obspar, skymap, cat):
    """
    Sum of the probabilities of all the galaxies of the catalogue.

    This is the normalisation of the galaxy probability in the schedulers.
    It is computed from the file of the catalogue, as the schedulers do:
    ``cat`` usually only holds the galaxies above
    ``obspar.minimumProbCutForCatalogue``. The sum over ``cat`` is used, with
    a warning, if the file is not available.
    """
    galFile = Path(f"{obspar.datasetDir}/{obspar.galcatName}")
    if not galFile.is_file():
        logger.warning(
            f"Galaxy catalogue {galFile} not found: the galaxy probabilities of "
            "the ranking are normalised with the galaxies given, not with the "
            "whole catalogue"
        )
        return cat["dp_dV"].sum()
    return skymap.computeGalaxyProbability(LoadGalaxies(str(galFile)))["dp_dV"].sum()


def RankingTimes(obspar, skymap, cat, dirName, PointingFile):
    """
    Rank the pointings of a schedule obtained with a galaxy catalogue.

    The GW and galaxy probabilities inside the field of view of each pointing
    and its observation window are computed, and written together with the
    priority of the pointing in ``RankingObservationTimes_Complete.txt``,
    ``RankingObservationTimes_forShifters.txt`` and
    ``RankingObservationTimes_forAlerter.txt``. The altitude of the pointings
    during the schedule is plotted.

    The probabilities are the ones of the whole field of view: unlike in the
    pointing file, the region shared with an earlier pointing is counted for
    both. The galaxy probability is normalised as in the scheduler, with the
    sum over the whole galaxy catalogue.

    Parameters
    ----------
    obspar : ObservationParameters
        Observation parameters. ``datasetDir`` and ``galcatName`` give the
        file of the galaxy catalogue.
    skymap : SkyMap
        The sky map of the event.
    cat : astropy.table.Table
        Galaxies used by the scheduler, as returned by ``PGalinFoV``: the
        galaxies above ``obspar.minimumProbCutForCatalogue`` with their
        probability ``dp_dV``. They are used as they are. For a catalogue
        without ``dp_dV``, the probabilities are computed and the cut is
        applied.
    dirName : str
        Directory where the output files are written.
    PointingFile : str
        File with the pointings of the schedule.
    """
    ObservationTime = obspar.obsTime
    ObsArray = obspar.obs_name
    point = LoadPointingFile(PointingFile)

    ################################################################

    logger.info(
        "\n---------  RANKING THE OBSERVATIONS AND PRODUCING THE OUTPUT FILES   ----------\n"
    )

    nside = obspar.HRnside
    prob = skymap.getMap("prob", obspar.HRnside)

    # Galaxies and probabilities of the scheduler. Computing the probabilities
    # again would drop the weights of the mangrove method.
    if "dp_dV" in cat.colnames:
        tGals = cat
    else:
        cat = skymap.computeGalaxyProbability(cat)
        tGals = FilterGalaxies(cat, obspar.minimumProbCutForCatalogue)
    sum_dP_dV = _total_galaxy_probability(obspar, skymap, cat)
    point = ProbabilitiesinPointings3D(
        tGals, point, obspar.FOV, sum_dP_dV, prob, skymap.is_nested, nside
    )
    point = VisibilityWindow(ObservationTime, point, obspar, dirName)
    EvolutionPlot(point, dirName, ObsArray, obspar)
    Sortingby(point, dirName, obspar.duration)


def RankingTimes_2D(obspar, prob, is_nested, dirName, PointingFile):
    ObservationTime = obspar.obsTime
    ObsArray = obspar.obs_name

    point = LoadPointingFile(PointingFile)

    ################################################################

    logger.info(
        "\n---------  RANKING THE OBSERVATIONS AND PRODUCING THE OUTPUT FILES   ----------\n"
    )

    npix = len(prob)
    nside = hp.npix2nside(npix)

    # In this function, the 2D probability is computed and the 3D probability is set to zero
    point = ProbabilitiesinPointings2D(point, obspar.FOV, prob, is_nested, nside)
    point = VisibilityWindow(ObservationTime, point, obspar, dirName)

    EvolutionPlot(point, dirName, ObsArray, obspar)
    Sortingby(point, dirName, obspar.duration)


# Function to compute 2D distance between two rows
def distance(entry1, entry2):
    ra1, dec1 = entry1["RA[deg]"], entry1["DEC[deg]"]
    ra2, dec2 = entry2["RA[deg]"], entry2["DEC[deg]"]

    # Handle circular distance for RA
    delta_ra = min(abs(ra1 - ra2), 360 - abs(ra1 - ra2))
    delta_dec = abs(dec1 - dec2)

    # Euclidean distance in 2D
    return np.sqrt(delta_ra**2 + delta_dec**2)


# Ranking function
def Ranking_Space(dirName, PointingFile, obspar, alphaR, betaR, skymap):
    # Read the data from the pointing file
    file_path = f"{PointingFile}"
    data = pd.read_csv(file_path, sep=r"\s+")

    # Sort by PGW in descending order
    try:
        data = data.sort_values(by="PGW", ascending=False).reset_index(drop=True)
    except Exception:  # noqa: BLE001
        data = data.sort_values(by="PGal", ascending=False).reset_index(drop=True)

    # Initialize ranked list with the first (highest PGW) entry
    ranked = [data.iloc[0]]
    data = data.iloc[1:].reset_index(drop=True)  # Exclude the first entry

    # Iteratively find the closest entry
    while not data.empty:
        last_entry = ranked[-1]

        # Normalize distance and PGW to 0-1 scale
        distances = data.apply(
            lambda row, last_entry=last_entry: distance(last_entry, row), axis=1
        )
        pgw_values = data["PGW"] if "PGW" in data.columns else data["PGal"]

        max_dist = distances.max()
        max_pgw = pgw_values.max()

        data["distance_norm"] = distances / max_dist
        data["pgw_norm"] = pgw_values / max_pgw

        # Cost function: prioritize close and high probability
        α, β = alphaR, betaR  # tune as needed
        data["score"] = α * data["distance_norm"] - β * data["pgw_norm"]

        best_idx = data["score"].idxmin()
        best_entry = data.loc[best_idx]

        ranked.append(best_entry)
        data = data.drop(index=best_idx).reset_index(drop=True)

    # Output the ranked list
    logger.info("Ranked List:")
    for idx, entry in enumerate(ranked, start=1):
        logger.info(f"Rank {idx}: {entry.to_dict()}")

    # Save the ranked list to a file
    output_file = f"{dirName}/RankingObservations_Space.txt"
    pd.DataFrame(ranked).to_csv(output_file, index=False, sep="\t")
    logger.info(f"Ranked file saved to {output_file}")

    # Read pre- and post-optimization data
    pre_df = pd.read_csv(file_path, sep=r"\s+")
    # For probability coloring (before optimization)
    prob_column = "PGW" if "PGW" in pre_df.columns else "PGal"
    norm_prob = Normalize(
        vmin=np.min(pre_df[prob_column]), vmax=np.max(pre_df[prob_column])
    )
    cmap_prob = cm.autumn
    pre_colors = [cmap_prob(norm_prob(p)) for p in pre_df[prob_column]]

    ranks = np.arange(len(ranked))
    # For rank coloring (after optimization)
    norm_rank = Normalize(vmin=np.min(ranks), vmax=np.max(ranks))
    cmap_rank = cm.autumn
    rank_colors = [cmap_rank(1 - norm_rank(r)) for r in ranks]

    if obspar.doPlot:
        prob = skymap.getMap("prob", obspar.HRnside)

        df = pd.read_csv(output_file, sep="\t")
        ra = df["RA[deg]"].values
        skycoords = SkyCoord(
            ra=df["RA[deg]"].values * u.deg,
            dec=df["DEC[deg]"].values * u.deg,
            frame="icrs",
        )
        ranks = np.arange(len(ra))

        fig = plt.figure(figsize=(10, 6))
        # Plot HEALPix map with its own color map
        hp.gnomview(
            prob,
            rot=(skycoords[0].ra.deg, skycoords[0].dec.deg),
            xsize=500,
            ysize=500,
            nest=skymap.is_nested,
        )

        # Plot each pointing using rank-based color
        for coord, color, rank in zip(skycoords, rank_colors, ranks):
            hp.visufunc.projplot(
                coord.ra.deg,
                coord.dec.deg,
                "o",
                lonlat=True,
                color=color,
                markersize=5,
                markeredgecolor="black",
                markeredgewidth=0.3,
            )

        # Rank colorbar
        sm_rank = ScalarMappable(cmap=cmap_rank, norm=norm_rank)
        sm_rank.set_array([])
        cax_rank = fig.add_axes([0.15, 0.05, 0.7, 0.03])
        cbar_rank = fig.colorbar(sm_rank, cax=cax_rank, orientation="horizontal")
        cbar_rank.set_label("Pointing Rank")

        hp.graticule()

        output_dir_rank = Path(f"{dirName}/Ranked_grid")
        if not output_dir_rank.exists():
            output_dir_rank.mkdir(parents=True)

        # Save the plot
        plt.savefig(f"{output_dir_rank}/RankingObservations_Space.png")
        plt.close()

    if obspar.doPlot:
        try:
            prob_column = "PGW" if "PGW" in pre_df.columns else "PGal"
        except Exception:  # noqa: BLE001
            raise ValueError("Neither PGW nor PGal column found")

        # Coordinates
        pre_coords = SkyCoord(
            ra=pre_df["RA[deg]"].values * u.deg,
            dec=pre_df["DEC[deg]"].values * u.deg,
            frame="icrs",
        )

        # Create side-by-side subplots with same projection
        fig = plt.figure(figsize=(14, 6))

        for i, (coords, colors, title) in enumerate(
            [(pre_coords, pre_colors, "Before Optimization")]
        ):
            fig.add_subplot(1, 2, i + 1, projection="mollweide")
            # Centred on the most probable pointing, as the ranked plot above
            hp.gnomview(
                prob,
                rot=(skycoords[0].ra.deg, skycoords[0].dec.deg),
                xsize=500,
                ysize=500,
                nest=skymap.is_nested,
            )

            for coord, color in zip(coords, colors):
                hp.projplot(
                    coord.ra.deg,
                    coord.dec.deg,
                    lonlat=True,
                    marker="o",
                    markersize=5,
                    color=color,
                    markeredgecolor="black",
                    markeredgewidth=0.3,
                )

        # Probability colorbar
        sm_prob = ScalarMappable(cmap=cmap_prob, norm=norm_prob)
        sm_prob.set_array([])
        cax_prob = fig.add_axes([0.25, 0.07, 0.5, 0.03])
        cbar_prob = fig.colorbar(sm_prob, cax=cax_prob, orientation="horizontal")
        cbar_prob.set_label(f"Probability ({prob_column})")

        hp.graticule()

        output_dir_rank = Path(f"{dirName}/Ranked_grid")
        if not output_dir_rank.exists():
            output_dir_rank.mkdir(parents=True)

        # Save the plot
        plt.savefig(f"{output_dir_rank}/Ranking_BeforeOptimization.png")
        plt.close()


def read_ranked_pointings(file_path):
    ranked_pointings = []
    with open(file_path, "r") as file:
        for line in file:
            match = re.search(r"Rank\s+\d+:\s+(?P<info>\{.*\})", line)
            if match:
                entry = eval(match.group("info"))  # Turn string dict into actual dict
                ranked_pointings.append(entry)
    return ranked_pointings


def Ranking_Space_AI(dirName, PointingFile, obspar, skymap):
    # Convert to DataFrame for easier handling
    file_path = f"{PointingFile}"
    data = pd.read_csv(file_path, sep=r"\s+")
    df = pd.DataFrame(data)

    # Extract RA and DEC for clustering
    coordinates = df[["RA[deg]", "DEC[deg]"]].to_numpy()

    # Clustering with Agglomerative Clustering
    clustering = AgglomerativeClustering(
        n_clusters=None, distance_threshold=1.0
    )  # Distance can be adjusted
    df["Cluster"] = clustering.fit_predict(coordinates)

    # Sort within each cluster by PGW
    ranked_data = []
    for cluster_id in sorted(df["Cluster"].unique()):
        try:
            cluster_data = df[df["Cluster"] == cluster_id].sort_values(
                by="PGW", ascending=False
            )
        except Exception:  # noqa: BLE001
            cluster_data = df[df["Cluster"] == cluster_id].sort_values(
                by="PGal", ascending=False
            )
        ranked_data.append(cluster_data)

    # Combine ranked clusters and reset index
    final_ranked = pd.concat(ranked_data).reset_index(drop=True)

    # Assign global rank starting from 1
    final_ranked["Rank"] = final_ranked.index + 1

    # Save the ranked list to a file
    output_file = f"{dirName}/RankingObservations_AI_Space.txt"
    pd.DataFrame(final_ranked).to_csv(output_file, index=False, sep="\t")
    logger.info(f"Ranked file saved to {output_file}")

    if obspar.doPlot:
        prob = skymap.getMap("prob", obspar.HRnside)

        df = pd.read_csv(output_file, sep="\t")
        skycoords = SkyCoord(
            ra=df["RA[deg]"].values * u.deg,
            dec=df["DEC[deg]"].values * u.deg,
            frame="icrs",
        )
        ranks = df["Rank"].values

        fig = plt.figure(figsize=(10, 6))
        # Plot HEALPix map with its own color map
        hp.gnomview(
            prob,
            rot=(skycoords.ra.deg[0], skycoords.dec.deg[0]),
            xsize=500,
            ysize=500,
            nest=skymap.is_nested,
        )

        # Normalize ranks for colormap
        norm = Normalize(vmin=min(ranks), vmax=max(ranks))
        colors = [cm.autumn(norm(rank)) for rank in ranks]

        # Plot each pointing using rank-based color
        for coord, color, rank in zip(skycoords, colors, ranks):
            hp.visufunc.projplot(
                coord.ra.deg,
                coord.dec.deg,
                "o",
                lonlat=True,
                color=color,
                markersize=5,
                markeredgecolor="black",
                markeredgewidth=0.3,
            )
            # x, y = hp.proj_to_xy(coord.ra.deg, coord.dec.deg, lonlat=True)
            # plt.text(x, y, str(rank), fontsize=6, ha='center', va='center', color='black')
            # hp.projtext(
            #    coord.ra.deg,
            #    coord.dec.deg,
            #    str(rank),
            #    lonlat=True,
            #    ha='center',
            #    va='center',
            #    color='black'
            # )

        # Add colorbar
        sm = ScalarMappable(cmap=cm.autumn, norm=norm)
        sm.set_array([])

        cax = fig.add_axes([0.15, 0.05, 0.7, 0.03])
        cbar = fig.colorbar(sm, cax=cax, orientation="horizontal")
        cbar.set_label("Pointing Rank")

        hp.graticule()

        output_dir_rank = Path(f"{dirName}/Ranked_grid")
        if not output_dir_rank.exists():
            output_dir_rank.mkdir(parents=True)

        # Save the plot
        plt.savefig(f"{output_dir_rank}/RankingObservations_SpaceClustering.png")
        plt.close()


def map_pixel_availability(pixels_by_time, probs_by_time, times):
    """
    Map each pixel to a list of available times and a single aggregated probability.

    Args:
        pixels_by_time: list of lists of pixels available at each time step
        probs_by_time: list of lists of probabilities associated with each pixel at each time step
        times: list of times corresponding to each pixel list

    Returns:
        dict: {pixel: {'times': [time1, time2, ...], 'prob': aggregated_probability}, ...}
    """
    pixel_data = {}

    for time, pixel_list, prob_list in zip(times, pixels_by_time, probs_by_time):
        for pixel, prob in zip(pixel_list, prob_list):
            if pixel not in pixel_data:
                pixel_data[pixel] = {"times": [], "probs": []}
            pixel_data[pixel]["times"].append(time)
            pixel_data[pixel]["probs"].append(prob)

    # Aggregate probabilities (e.g., average)
    for value in pixel_data.values():
        probs = value["probs"]
        avg_prob = sum(probs) / len(probs)
        value["prob"] = avg_prob
        del value["probs"]  # Remove raw list to keep only aggregated value

    return pixel_data


def PlotAccRegionTimePix(dirName, pixels_by_time, ProbaTime, times):
    path = Path(f"{dirName}/Occ_Space_Obs")
    if not path.exists():
        path.mkdir(parents=True)

    pixel_availability = map_pixel_availability(pixels_by_time, ProbaTime, times)

    sorted_pixels = sorted(pixel_availability.items(), key=lambda x: x[1]["prob"])

    plt.figure(figsize=(10, 6))

    # Collect all times where any pixel is available
    all_times = set()
    for pixel, data in sorted_pixels:
        all_times.update(data["times"])
    all_times = sorted(all_times)

    # Plot pixels
    colors = plt.cm.tab20(np.linspace(0, 1, len(sorted_pixels)))
    for y_index, (pixel, data) in enumerate(sorted_pixels):
        times = data["times"]
        color = colors[y_index]
        y_values = [y_index] * len(times)
        plt.scatter(times, y_values, color=color, s=20)

    # Y-axis labels
    plt.yticks(
        range(len(sorted_pixels)),
        [f"{pixel} (p={data['prob']:.2f})" for pixel, data in sorted_pixels],
    )
    plt.xlabel("Time")
    plt.ylabel("Pixels sorted by ascending probability")
    # plt.title("Pixel Availability with Occulted Regions")
    plt.grid(True)
    plt.tight_layout()

    # Format x-axis to show only time (HH:MM)
    plt.gca().xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    plt.gcf().autofmt_xdate()

    plt.savefig(f"{path}/Acc_Pointing_Times_Pix.png", bbox_inches="tight")
    plt.close()


def PlotAccRegionTimeRadec(
    dirName, pixels_by_time, ProbaTime, times, nside, is_nested=False
):
    """
    Plot when each pixel of the grid can be observed, labelled by RA and Dec.

    ``nside`` and ``is_nested`` describe the pixels of ``pixels_by_time``.
    """
    path = Path(f"{dirName}/Occ_Space_Obs")
    if not path.exists():
        path.mkdir(parents=True)

    # Map pixel availability with times and probabilities
    pixel_availability = map_pixel_availability(pixels_by_time, ProbaTime, times)
    sorted_pixels = sorted(pixel_availability.items(), key=lambda x: x[1]["prob"])

    plt.figure(figsize=(10, 6))

    # Collect all times where any pixel is available
    all_times = set()
    for _, data in sorted_pixels:
        all_times.update(data["times"])
    all_times = sorted(all_times)

    yticks = []
    yticklabels = []

    colors = plt.cm.tab20(np.linspace(0, 1, len(sorted_pixels)))

    for y_index, (pixel, data) in enumerate(sorted_pixels):
        theta, phi = hp.pix2ang(nside, pixel, nest=is_nested)
        ra = np.degrees(phi)
        dec = 90 - np.degrees(theta)

        times = data["times"]
        color = colors[y_index]
        y_values = [y_index] * len(times)

        plt.scatter(times, y_values, color=color, s=20)

        yticks.append(y_index)
        yticklabels.append(f"{ra:.1f}, {dec:.1f} (p={data['prob']:.2f})")

    plt.yticks(yticks, yticklabels)
    plt.xlabel("Time of Day")
    plt.ylabel("RA, Dec of Pixels (sorted by ascending probability)")
    # plt.title("Pixel Availability with Occulted Regions")
    plt.grid(True)
    plt.tight_layout()

    # Format x-axis to only show time (HH:MM)
    plt.gca().xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    plt.gcf().autofmt_xdate()

    plt.savefig(f"{path}/Acc_Pointing_Times_Radec.png", bbox_inches="tight")
    plt.close()
