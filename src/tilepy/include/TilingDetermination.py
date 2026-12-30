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
#       Mid-level functions use to obtain the tiling observation scheduling
##################################################################################################


import datetime
import heapq
import logging
from collections import Counter

import astropy.coordinates as co
import healpy as hp
import numpy as np
from astropy import units as u
from astropy.table import Table

from tilepy.progress import report

from ._fast import CoveredPixels
from .CampaignDefinition import check_durations
from .MaskingTools import (
    FulfillsRequirement,
    FulfillsRequirementGreyObservations,
    GetBestGridPos2D,
    GetBestGridPos3D,
    OccultationCut,
    SAA_Times,
    VisibleAtTime,
    ZenithAngleCut,
)
from .PointingTools import (
    ComputePGalinFOV,
    ComputeProbability2D,
    ComputeProbGalTargeted,
    ComputeProbPGALIntegrateFoV,
    GetBestNSIDE,
    GetExcludedTimeWindows,
    GetRegionPixReduced,
    GetSatelliteName,
    GetSatellitePositions,
    GetSatelliteTime,
    LoadGalaxies,
    LoadGalaxies_SteMgal,
    ModifyCatalogue,
    NextWindowTools,
    NightDarkObservation,
    NightDarkObservationwithGreyTime,
    Observer,
    SubtractPointings,
    SubtractPointings2D,
    Tools,
    TransformRADecToPix,
    exposure_minutes,
    prepare_galaxies,
    previous_fields,
    saa_passages,
)
from .UserConstraints import EvaluateUserConstraints

############################################

#              General definitions              #

############################################

__all__ = [
    "ObservationStartperObs",
    "PGWinFoV",
    "PGWinFoV_NObs",
    "PGWinFoV_Space_NObs",
    "PGalinFoV",
    "PGalinFoV_NObs",
]

logger = logging.getLogger(__name__)

GALAXY_STRATEGIES = ("integrated", "targeted")


# How every schedule writes a time: UTC, to the second
TIME_FORMAT = "%Y-%m-%d %H:%M:%S"


def _check_strategy(obspar):
    """The 3D schedulers need to know how galaxies are turned into pointings."""
    if obspar.strategy not in GALAXY_STRATEGIES:
        raise ValueError(
            f"The 3D algorithm needs 'strategy = integrated' or 'strategy = targeted' "
            f"in the [tiling] section of the configuration of {obspar.obs_name}, "
            f"got {obspar.strategy!r}."
        )


def _space_time_step(obspar):
    """
    Time between two evaluations of the satellite constraints.

    The duration is divided in maxRuns steps of whole minutes, but never less
    than one minute: a zero step (maxRuns > duration) made the loops over the
    observation window run forever.
    """
    if obspar.maxRuns <= 0:
        raise ValueError(f"maxRuns must be positive, got {obspar.maxRuns}")
    return datetime.timedelta(minutes=max(1, int(obspar.duration / obspar.maxRuns)))


def PGWinFoV(skymap, nameEvent, obspar, dirName, task_id=None):
    """
    Mid-level function that is called by GetSchedule to compute a observation schedule based on a 2D method.

    Parameters
    ----------
    skymap : SkyMap
        The object containing the sky maps.
    nameEvent : str
        The name of the event.
    obspar : ObservationParameters
        Observation parameters, including:
        - obsTime (datetime): Desired time for scheduling to start.
        - pointingsFile (str): Path to file with previous pointings.
        - ... (other parameters as needed)
        Class containing the telescope configuration parameters.
    dirName : str
        Output directory for schedules and plots.

    Returns
    -------
    SuggestedPointings : astropy.table.Table
        Table of scheduled pointings.
    ObservationTime0 : str
        the desired time for scheduling to start.

    """

    # report(task_id, progress=0.1, message="Starting the pointing calculation", status="in_progress")
    ObservationTime0 = obspar.obsTime
    PointingFile = obspar.pointingsFile
    # Main parameters

    logger.info(f"Obspar:\n{obspar}")
    check_durations(obspar)

    RAarray = []
    DECarray = []
    # Pixels covered by the pointings, at the two resolutions, for both rounds
    pixlist = CoveredPixels.for_nside(obspar.reducedNside)
    pixlistHR = CoveredPixels.for_nside(obspar.HRnside)
    pixlist1 = CoveredPixels.for_nside(obspar.reducedNside)
    pixlistHR1 = CoveredPixels.for_nside(obspar.HRnside)
    P_GWarray = []
    ObservationTimearray = []
    Round = []
    Fov_obs = []
    ObsName = []
    Duration = []

    logger.info("\n-------------------   NEW EVENT   --------------------\n")

    # Retrieve maps
    prob = skymap.getMap("prob", obspar.reducedNside)
    highres = skymap.getMap("prob", obspar.HRnside)

    # Create table for 2D probability at percentageMOC containment
    rapix, decpix, _ = GetRegionPixReduced(
        prob, obspar.percentageMOC, obspar.reducedNside, skymap.scheme
    )
    radecs = co.SkyCoord(rapix, decpix, frame="icrs", unit=(u.deg, u.deg))
    # Pixels of the percentageMOC region, used to check whether a previously
    # observed pointing overlaps the region before subtracting it
    regionPix = skymap.getPixIdArea(obspar.percentageMOC, obspar.reducedNside)

    report(
        task_id,
        progress=0.1,
        message="Finished retrieving the skymap and preparing the pixel list",
        status="in_progress",
    )
    # Add observed pixels to pixlist
    maxRuns = obspar.maxRuns
    if PointingFile is not None:
        logger.info(
            "==========================================================================================="
        )
        pixlist, pixlistHR, sumPGW, doneObs = SubtractPointings2D(
            PointingFile, prob, skymap.is_nested, obspar, pixlist, pixlistHR, regionPix
        )
        if obspar.countPrevious:
            maxRuns = max(0, obspar.maxRuns - doneObs)
        # report(task_id, progress=0.45, message="Finished subtracting previous pointings", status="in_progress")
        logger.info(f"Total GW probability already covered: {sumPGW}")
        logger.info(
            f"Count Previous = {obspar.countPrevious}, Number of pointings already done: {doneObs}, "
            f"Max Runs was {obspar.maxRuns}, now is {maxRuns}"
        )
        logger.info(
            "==========================================================================================="
        )

    #######################################################

    logger.info("----------   NEW FOLLOW-UP ATTEMPT   ----------")

    if obspar.useGreytime:  # todo: add monitoring but not right now
        NightDarkRuns = NightDarkObservationwithGreyTime(
            ObservationTime0, obspar, with_duration=True
        )
    else:
        NightDarkRuns = NightDarkObservation(
            ObservationTime0, obspar, with_duration=True
        )

    report(
        task_id,
        progress=0.2,
        message="Finished calculating night and dark time windows",
        status="in_progress",
    )

    counter = 0
    for j, (ObservationTime, duration) in enumerate(NightDarkRuns):
        if len(ObservationTimearray) < maxRuns:
            ObsBool, yprob = ZenithAngleCut(
                prob, skymap.is_nested, ObservationTime, obspar
            )
            if ObsBool:
                # Round 1
                P_GW, TC, pixlist, pixlistHR = ComputeProbability2D(
                    obspar,
                    prob,
                    skymap.is_nested,
                    highres,
                    radecs,
                    ObservationTime,
                    pixlist,
                    pixlistHR,
                    counter,
                    dirName,
                )
                if not obspar.secondRound and P_GW <= obspar.minProbcut:
                    logger.info(
                        f"Condition not met at {ObservationTime}: Pgw= {P_GW:.4f} must be greater than ({obspar.minProbcut:.4f})"
                    )
                if (P_GW <= obspar.minProbcut) and obspar.secondRound:
                    # Try Round 2
                    # print('The minimum probability cut being', minProbcut * 100, '% is, unfortunately, not reached.')
                    yprob1 = highres
                    P_GW, TC, pixlist1, pixlistHR1 = ComputeProbability2D(
                        obspar,
                        prob,
                        skymap.is_nested,
                        yprob1,
                        radecs,
                        ObservationTime,
                        pixlist1,
                        pixlistHR1,
                        counter,
                        dirName,
                    )
                    if P_GW <= obspar.minProbcut:
                        logger.info(
                            f"Condition not met at {ObservationTime}: Pgw= {P_GW:.4f} must be greater than ({obspar.minProbcut:.4f})"
                        )
                    else:
                        Round.append(2)
                        P_GWarray.append(float(f"{float(P_GW):1.4f}"))
                        RAarray.append(float(f"{float(TC.ra.deg):3.4f}"))
                        DECarray.append(float(f"{float(TC.dec.deg):3.4f}"))
                        ObservationTimearray.append(
                            ObservationTime.strftime(TIME_FORMAT)
                        )
                        ObsName.append(obspar.obs_name)
                        Duration.append(duration)
                        Fov_obs.append(obspar.FOV)
                        counter = counter + 1
                elif TC is not None and P_GW >= obspar.minProbcut:
                    Round.append(1)
                    P_GWarray.append(float(f"{float(P_GW):1.4f}"))
                    RAarray.append(float(f"{float(TC.ra.deg):3.4f}"))
                    DECarray.append(float(f"{float(TC.dec.deg):3.4f}"))
                    ObservationTimearray.append(ObservationTime.strftime(TIME_FORMAT))
                    ObsName.append(obspar.obs_name)
                    Duration.append(duration)
                    Fov_obs.append(obspar.FOV)
                    counter = counter + 1
            else:
                logger.info(
                    f"Condition not met at {ObservationTime}: probability after zenith cuts {np.sum(yprob):.4f} must be greater than {obspar.minProbcut:.4f}"
                )
        else:
            break
        report(
            task_id,
            progress=0.2 + 0.72 * ((j + 1) / len(NightDarkRuns)),
            message=f"Processing night/dark time window {j + 1} of {len(NightDarkRuns)}",
            status="in_progress",
        )
        # todo: add monitoring for each process
    logger.info(
        f"\nTotal GW probability covered: {float(sum(P_GWarray)):1.4f}\nNumber of runs that fulfill darkness condition: {len(NightDarkRuns)}\nNumber of effective pointings: {len(ObservationTimearray)}"
    )

    # List of suggested pointings
    SuggestedPointings = Table(
        [
            ObservationTimearray,
            RAarray,
            DECarray,
            P_GWarray,
            Round,
            ObsName,
            Duration,
            Fov_obs,
        ],
        names=[
            "Time[UTC]",
            "RA[deg]",
            "DEC[deg]",
            "PGW",
            "Round",
            "ObsName",
            "Duration",
            "FoV",
        ],
    )

    if len(SuggestedPointings) != 0:
        logger.info(
            "\n================================= Tiling found ============================================="
        )
        logger.info(SuggestedPointings)
        report(task_id, progress=1.0, message="Tiling found", status="completed")
        logger.info(
            "============================================================================================\n"
        )
        logger.info(f"The total probability PGW: {np.sum(P_GWarray):.4f}")
        # todo: add report for the final results 100%
    else:
        logger.info(
            "\n================================= No tiling found ============================================="
        )
        report(
            task_id,
            progress=1.0,
            message="No tiling found that fulfills the conditions",
            status="completed",
        )
        logger.info(
            "============================================================================================\n"
        )
    return (SuggestedPointings, ObservationTime0)


def _to_the_second(time):
    """``time`` without timezone and fraction of a second, as a datetime (times are UTC)."""
    return time.replace(tzinfo=None, microsecond=0)


class _GalaxySchedule:
    """
    A 3D schedule in the making: the pointings chosen so far and, for each of
    the two rounds, the galaxies left to observe and the pixels covered.

    ``observe`` chooses the pointing of one observatory at one time. It is what
    PGalinFoV and PGalinFoV_NObs do at each time step, for both strategies.
    """

    COLUMNS = (
        "Time[UTC]",
        "RA[deg]",
        "DEC[deg]",
        "PGW",
        "Pgal",
        "Round",
        "ObsName",
        "Duration",
        "FoV",
    )

    def __init__(
        self, skymap, prob, nside, galaxies, sum_dP_dV, covered, nameEvent, dirName
    ):
        self.is_nested = skymap.is_nested
        self.prob = prob
        self.nside = nside
        self.sum_dP_dV = sum_dP_dV
        self.nameEvent = nameEvent
        self.dirName = dirName
        # The galaxies that can be scheduled, the most probable one first
        self.catalogue = galaxies
        # Per round: the galaxies left and the pixels covered
        self.galaxies = {1: galaxies, 2: galaxies}
        self.covered = {1: covered[0], 2: covered[1]}
        self.rows = []

    def __len__(self):
        return len(self.rows)

    def table(self):
        """The pointings chosen so far, one row each."""
        columns = [list(column) for column in zip(*self.rows)]
        return Table(columns or [[] for _ in self.COLUMNS], names=self.COLUMNS)

    def _select(self, observing_round, time, obspar):
        """
        The galaxies of a round that ``obspar`` can observe at ``time``.

        Returns the galaxies in the slightly enlarged visibility window, those
        of them that fulfil all the requirements and the minimum zenith angle,
        or None if no galaxy of the round is visible.
        """
        visible, altaz, galaxies = VisibleAtTime(
            time, self.galaxies[observing_round], obspar
        )
        self.galaxies[observing_round] = galaxies
        if not visible:
            return None
        visiMask = altaz.alt.value > 90.0 - (obspar.maxZenith + obspar.FOV)
        visiGals = galaxies[visiMask]
        # Apply centre constraints before shortlisting the best 100 galaxies.
        # Keep the enlarged region for computing the probability inside a FoV.
        eligible = visiGals["Alt"] > 90 - obspar.maxZenith
        if obspar.useGreytime:
            eligible &= FulfillsRequirementGreyObservations(time, visiGals, obspar)
        if getattr(obspar, "userConstraints", None):
            coords = co.SkyCoord(visiGals["RAJ2000"], visiGals["DEJ2000"], unit="deg")
            eligible &= EvaluateUserConstraints(time, coords, obspar)
        centres = visiGals[eligible]
        if not len(centres):
            return None
        if obspar.strategy == "integrated":
            centres = ModifyCatalogue(
                self.prob, centres, obspar.FOV, self.sum_dP_dV, contributors=visiGals
            )
        mask, minz = FulfillsRequirement(centres, obspar, UsePix=False)
        return visiGals, centres[mask], minz

    def observe(self, time, obspar, time_label, duration):
        """
        Choose the pointing of ``obspar`` at ``time`` and add it to the schedule.

        ``time_label`` is the time as it is written in the schedule. Returns
        True if a pointing was added, False if no galaxy is worth observing.
        """
        selection = self._select(1, time, obspar)
        if selection is None:
            return False
        visiGals, finalGals, minz = selection
        if not len(finalGals):
            logger.info(f"Condition not met at {time}: no surviving galaxies.")
            return False

        integrated = obspar.strategy == "integrated"
        if integrated:
            # Probability of the galaxies in the FoV around the best galaxy
            name, best = "dp/dV_FOV", finalGals["dp_dV_FOV"][0]
            threshold = obspar.minProbcut
        else:
            # Probability of the best galaxy, relative to the best one of all
            name, best = "dp/dV", finalGals["dp_dV"][0]
            threshold = self.catalogue["dp_dV"][0] * obspar.minProbcut
        if not best > threshold:
            logger.info(
                f"Condition not met at {time}: {name} = {best} "
                f"must be greater than {threshold}"
            )
            return False

        observing_round = 1
        if (
            (best < (2 * obspar.minProbcut))
            and (sum(row[3] for row in self.rows) > 0.40)
            and obspar.secondRound
        ):
            second = self._select(2, time, obspar)
            # No round-2 candidate left: fall back to round 1
            score = "dp_dV_FOV" if integrated else "dp_dV"
            if (
                second is not None
                and len(second[1])
                and second[1][score][0] > threshold
            ):
                observing_round = 2
                visiGals, finalGals, minz = second

        galaxies = self.galaxies[observing_round]
        covered = self.covered[observing_round]
        counter = len(self.rows)
        if integrated:
            p_gal, p_gw, galaxies, covered = ComputeProbPGALIntegrateFoV(
                self.prob,
                self.is_nested,
                time,
                obspar.location,
                finalGals,
                False,
                visiGals,
                galaxies,
                self.sum_dP_dV,
                covered,
                self.nside,
                minz,
                obspar,
                counter,
                self.nameEvent,
                self.dirName,
                obspar.doPlot,
            )
        else:
            p_gal, p_gw, galaxies, covered = ComputeProbGalTargeted(
                self.prob,
                self.is_nested,
                time,
                finalGals,
                visiGals,
                galaxies,
                self.sum_dP_dV,
                covered,
                self.nside,
                minz,
                obspar,
                counter,
                self.dirName,
            )
        self.galaxies[observing_round] = galaxies
        self.covered[observing_round] = covered

        self.rows.append(
            (
                time_label,
                float("{:3.4f}".format(float(finalGals["RAJ2000"][0]))),
                float("{:3.4f}".format(float(finalGals["DEJ2000"][0]))),
                float(f"{p_gw:1.4f}"),
                float(f"{p_gal:1.4f}"),
                observing_round,
                obspar.obs_name,
                duration,
                obspar.FOV,
            )
        )
        return True


def PGalinFoV(skymap, nameEvent, galFile, obspar, dirName, task_id=None):
    """
    Compute an observation schedule based on a 3D (galaxy-weighted) method.

    This mid-level function is called by :func:`tilepy.include.observationschedule.GetSchedule`
    and produces a suggested schedule of pointings for the given observatory,
    using either the target galaxy strategy or the integrated galaxy probability strategy,
    depending on user input and the telescope field of view.

    Parameters
    ----------
    skymap : SkyMap
        The object storing sky maps.
    nameEvent : str
        The name of the event.
    galFile : str
        Path to the galaxy catalog.
    obspar : ObservationParameters
        Telescope configuration parameters used in the scheduling.
    dirName : str
        Path to the output directory where the schedules and plots will be saved.

    Returns
    -------
    SuggestedPointings : astropy.table.Table
        Table of suggested pointings (with time, coordinates, probability, etc.).
    tGals0 : astropy.table.Table
        Filtered and ranked list of galaxies for scheduling.

    """

    # The desired time for scheduling to start
    ObservationTime0 = obspar.obsTime
    # The path to the text file containing the pointings that have already been performed before the scheduling
    PointingFile = obspar.pointingsFile

    # Main Parameters
    logger.info(f"Obspar:\n{obspar}")
    _check_strategy(obspar)
    check_durations(obspar)

    # load galaxy catalog from local file
    if not obspar.mangrove:
        cat = LoadGalaxies(galFile)
    else:
        cat = LoadGalaxies_SteMgal(galFile)

    nside = obspar.HRnside
    prob = skymap.getMap("prob", obspar.HRnside)

    # Pixels of the percentageMOC region, used to check whether a previously
    # observed pointing overlaps the region before subtracting it
    regionPix = skymap.getPixIdArea(obspar.percentageMOC, obspar.reducedNside)

    if skymap.is3D:
        logger.info("Skymap is 3D")
    else:
        logger.info("Skymap is 2D")

    tGals0 = prepare_galaxies(skymap, cat, obspar)
    sum_dP_dV = tGals0.meta["sum_dP_dV"]
    del cat
    report(
        task_id,
        progress=0.1,
        message="Finished loading and filtering the galaxy catalog",
        status="in_progress",
    )

    # Pixels covered by the pointings of the two rounds
    alreadysumipixarray1 = CoveredPixels.for_nside(nside)
    alreadysumipixarray2 = CoveredPixels.for_nside(nside)

    #########################
    maxRuns = obspar.maxRuns
    if PointingFile is None:
        tGals = tGals0
        logger.info("No pointings were given to be subtracted")
    else:
        (
            _ra,
            _dec,
            tGals,
            AlreadyObservedPgw,
            AlreadyObservedPgal,
            alreadysumipixarray1,
            doneObs,
        ) = SubtractPointings(
            PointingFile,
            tGals0,
            alreadysumipixarray1,
            sum_dP_dV,
            prob,
            skymap.is_nested,
            obspar,
            nside,
            regionPix,
        )
        sumPGW = sum(AlreadyObservedPgw)
        sumPGAL = sum(AlreadyObservedPgal)
        # for second round
        # ra, dec, tGals, AlreadyObservedPgw, AlreadyObservedPgal,alreadysumipixarray2, doneObs = SubtractPointings(PointingFile, tGals0,alreadysumipixarray1,sum_dP_dV,prob, obspar, nside)
        if obspar.countPrevious:
            maxRuns = max(0, obspar.maxRuns - doneObs)
        logger.info(
            "==========================================================================================="
        )
        logger.info(
            f"Total GW probability already covered: {sumPGW}, "
            f"Total Gal probability already covered: {sumPGAL}"
        )
        logger.info(
            f"Count Previous = {obspar.countPrevious}, Number of pointings already done: {doneObs}, "
            f"Max Runs was {obspar.maxRuns}, now is {maxRuns}"
        )
        logger.info(
            "==========================================================================================="
        )
    ##########################

    schedule = _GalaxySchedule(
        skymap,
        prob,
        nside,
        tGals,
        sum_dP_dV,
        (alreadysumipixarray1, alreadysumipixarray2),
        nameEvent,
        dirName,
    )
    logger.info("----------   NEW FOLLOW-UP ATTEMPT   ----------")
    logger.info(
        f"maxRuns: {maxRuns}, MinimumProbCutForCatalogue: {obspar.minimumProbCutForCatalogue}"
    )

    if obspar.useGreytime:
        NightDarkRuns = NightDarkObservationwithGreyTime(
            ObservationTime0, obspar, with_duration=True
        )
    else:
        NightDarkRuns = NightDarkObservation(
            ObservationTime0, obspar, with_duration=True
        )

    report(
        task_id,
        progress=0.2,
        message="Finished calculating night and dark time windows",
        status="in_progress",
    )

    for j, (ObservationTime, duration) in enumerate(NightDarkRuns):
        if len(schedule) >= maxRuns:
            break
        schedule.observe(
            ObservationTime,
            obspar,
            ObservationTime.strftime(TIME_FORMAT),
            duration,
        )
        report(
            task_id,
            progress=0.2 + 0.72 * (j / len(NightDarkRuns)),
            message=f"Processing night/dark time window {j + 1} of {len(NightDarkRuns)}",
            status="in_progress",
        )

    # List of suggested pointings
    SuggestedPointings = schedule.table()
    if len(SuggestedPointings) != 0:
        logger.info(
            "\n================================= Tiling found ============================================="
        )
        logger.info(SuggestedPointings)
        report(
            task_id,
            progress=1.0,
            message="Finished the pointing calculation",
            status="completed",
        )

        logger.info(
            "============================================================================================\n"
        )
        logger.info(
            f"The total probability PGal: {np.sum(SuggestedPointings['Pgal']):.4f}"
        )
        logger.info(
            f"The total probability PGW: {np.sum(SuggestedPointings['PGW']):.4f}"
        )
    else:
        logger.info(
            "\n================================= No tiling found ============================================="
        )
        report(
            task_id,
            progress=1.0,
            message="Finished the pointing calculation",
            status="completed",
        )
        logger.info(
            "============================================================================================\n"
        )
    return SuggestedPointings, tGals0


def ObservationStartperObs(obsparameters, ObservationTime0):
    """
    Compute the first observation time for each observatory involved in the scheduling.

    This mid-level function is called by Nobs Tiling functions to determine the first available observation
    time for each observatory and whether each observatory can observe on the same night.

    An observatory on the ground can start when it is dark (or grey time, if it
    uses it) and still ``minDuration`` later. It starts at the first such time
    of the 24 hours that follow ``ObservationTime0``, and it is left out if
    there is none. An observatory in space starts at ``ObservationTime0``.

    Parameters
    ----------
    obsparameters : list of ObservationParameters
        A list of sets of parameters for each observatory needed to launch the tiling scheduler.
    ObservationTime0 : datetime.datetime
        The desired start time for scheduling to begin. UTC is assumed if it has no timezone.

    Returns
    -------
    obs_time : datetime
        The desired start time, with the UTC timezone.
    SameNight : numpy.ndarray of bool
        One flag per observatory of ``NewActiveObs``, set to True: the schedulers
        clear it when the night of the observatory is over.
    NewActiveObs : numpy.ndarray of ObservationParameters
        The observatories that are available to observe, sorted by their first observation time.
    NewActiveObsStart : numpy.ndarray of datetime
        The sorted first observation times of these observatories.

    """

    logger.info(f"ObservationTime0: {ObservationTime0}")

    logger.info(f"obsparameters: {len(obsparameters)}")
    obs_time = ObservationTime0
    obs_time = Observer._as_utc_datetime(obs_time)

    # Finding the start time for each observatory and checking if it's now
    ActiveObsStart = []
    ActiveObs = []

    for obspar in obsparameters:
        if obspar.base == "space":
            start = obs_time
        elif obspar.useGreytime:
            start = NextWindowTools.NextObservationWindowGrey(
                time=obs_time, obspar=obspar
            )
        else:
            start = NextWindowTools.NextObservationWindow(time=obs_time, obspar=obspar)

        if start is False:
            logger.info(
                f"{obspar.obs_name} cannot observe within 24 hours of {obs_time}"
            )
            continue
        ActiveObsStart.append(start)
        ActiveObs.append(obspar)

    # The schedulers loop over the active observatories only
    SameNight = np.full(len(ActiveObs), True, dtype=bool)

    # Sorting observatories according to their first observation time available
    ind = np.argsort(ActiveObsStart, kind="stable")
    NewActiveObsStart = np.array(ActiveObsStart, dtype=object)[ind]
    NewActiveObs = np.array(ActiveObs, dtype=object)[ind]

    return obs_time, SameNight, NewActiveObs, NewActiveObsStart


def _vetoes(obs):
    if not obs.vetoWindowsFile:
        return []
    return sorted(
        tuple(map(Observer._as_utc_datetime, pair))
        for pair in GetExcludedTimeWindows(obs.vetoWindowsFile)
    )


def _saa_passages(obs, start, stop):
    """Passages of the satellite ``obs`` through the SAA between two times."""
    if not obs.SAAThreshold:
        return []
    return saa_passages(
        GetSatelliteName(obs.obs_name, obs.stationsurl),
        start,
        stop,
        obs.SAAThreshold,
        obs.datasetDir,
        getattr(obs, "igrfcoeffs", None),
    )


def _blocked(intervals):
    """The union of time intervals, as a sorted list of separate intervals."""
    merged = []
    for left, right in sorted(intervals):
        if merged and left <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], right))
        else:
            merged.append((left, right))
    return merged


def _site_runs(obs, start, deadline, remaining, step=None, blocked=()):
    """
    Yield the exposures of one observatory, as ``(start, obs, minutes)``.

    Exposures follow each other from ``start`` to ``deadline``. One rule holds
    for everything that interrupts them: the veto windows of the observatory,
    the intervals of ``blocked`` (the passages of a satellite through the SAA)
    and, on the ground, the end of the dark or grey time. An exposure that
    would run into an interruption is shortened to end where it starts if at
    least ``minDuration`` is left, and otherwise the next exposure starts
    where the interruption ends. A satellite without ``minDuration`` only
    takes complete exposures.

    Parameters
    ----------
    obs : ObservationParameters
        The observatory.
    start, deadline : datetime.datetime
        First possible start and latest possible end, with a timezone.
    remaining : dict
        Number of exposures each observatory may still take. The caller
        lowers it when an exposure is used; the generator stops at zero.
    step : datetime.timedelta, optional
        Length of a complete exposure, ``obs.duration`` minutes by default.
    blocked : iterable of (datetime.datetime, datetime.datetime), optional
        Intervals without observation, in addition to the veto windows.
    """
    if step is None:
        step = datetime.timedelta(minutes=obs.duration)
    if step <= datetime.timedelta(0):
        raise ValueError("Observation duration must be positive")
    space = obs.base == "space"
    minimum = datetime.timedelta(minutes=obs.minDuration or 0)
    if space and not obs.minDuration:
        minimum = step
    minimum = min(minimum, step)
    nominal = step.total_seconds() / 60
    blocked = _blocked([*_vetoes(obs), *blocked])
    check = Tools.CheckWindowGrey if obs.useGreytime else Tools.CheckWindow
    visible = Tools.IsGreyness if obs.useGreytime else Tools.IsDarkness
    while remaining[obs] > 0 and start < deadline:
        if not space and not check(start, obs):
            break
        end = min(start + step, deadline)
        for left, right in blocked:
            if start < right and end > left:
                if left > start and left - start >= minimum:
                    end = left
                else:
                    start = right
                    end = None
                break
        if end is None:
            continue
        if not space and not visible(end, obs):
            # The minimum fits, but the full exposure would cross dawn/moonrise.
            lo, hi = 0, int((end - start).total_seconds())
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if visible(start + datetime.timedelta(seconds=mid), obs):
                    lo = mid
                else:
                    hi = mid
            end = start + datetime.timedelta(seconds=lo)
        if end <= start or end - start < minimum:
            break
        minutes = (end - start).total_seconds() / 60
        yield start, obs, exposure_minutes(minutes, obs, nominal)
        start = end


def _campaign_runs(obsparameters, requested, previous, remaining):
    """Merge site timelines stably. Only a committed pointing uses a run."""
    for site in obsparameters:
        check_durations(site)
    initial, _, sites, starts = ObservationStartperObs(obsparameters, requested)
    runs = []
    for site, start in zip(sites, starts):
        # Unlabelled history applies to all sites, as in single-site files.
        charged = previous[site.obs_name] + previous[None] if site.countPrevious else 0
        remaining[site] = max(0, site.maxRuns - charged)
        # A site that starts late in the 24-hour search can still complete its night.
        space = site.base == "space"
        deadline = (initial if space else start) + datetime.timedelta(days=1)
        passages = _saa_passages(site, start, deadline) if space else ()
        runs.append(_site_runs(site, start, deadline, remaining, blocked=passages))
    return heapq.merge(*runs, key=lambda run: run[0])


def PGWinFoV_NObs(
    skymap, nameEvent, ObservationTime0, PointingFile, obsparameters, dirName
):
    """
    Compute an observation schedule for multiple telescopes/observatories based on a 2D method.

    This mid-level function is called by `GetSchedule` (see :func:`tilepy.include.ObservationScheduler.GetSchedule`)
    and produces a suggested schedule of pointings for each observatory, given the input sky map,
    pointings already performed, and observation parameters.

    Parameters
    ----------
    skymap : SkyMap
        The object storing sky maps.
    nameEvent : str
        The name of the event.
    ObservationTime0 : str
        The desired start time for scheduling.
    PointingFile : str
        Path to the text file containing pointings already performed before scheduling.
    obsparameters : list of ObservationParameters
        Parameters for each observatory needed to launch the tiling scheduler.
    dirName : str
        Path to the output directory where the schedules and plots will be saved.

    Returns
    -------
    SuggestedPointings : astropy.table.Table
        Table of suggested pointings for all observatories.
    obsparameters : list of ObservationParameters
        (Possibly updated) list of parameters for each observatory.

    """

    previous = Counter()
    remaining = {}

    # START
    #################################################################################################################################################
    RAarray = []
    DECarray = []
    # Pixels covered by the pointings, at the two resolutions, for both rounds
    pixlist = CoveredPixels.for_nside(obsparameters[0].reducedNside)
    pixlistHR = CoveredPixels.for_nside(obsparameters[0].HRnside)
    pixlist1 = CoveredPixels.for_nside(obsparameters[0].reducedNside)
    pixlistHR1 = CoveredPixels.for_nside(obsparameters[0].HRnside)
    P_GWarray = []
    ObservationTimearray = []
    Round = []
    ObsName = []
    Duration = []
    Fov_obs = []
    #################################################################################################################################################
    obspar = obsparameters[0]

    # Retrieve maps
    # The maps, the candidate positions and the observed pixels are on the
    # grids of the first observatory for all of them
    reducedNside = obspar.reducedNside
    prob = skymap.getMap("prob", obspar.reducedNside)
    highres = skymap.getMap("prob", obspar.HRnside)

    # Create table for 2D probability at percentageMOC containment
    rapix, decpix, _ = GetRegionPixReduced(
        prob, obspar.percentageMOC, obspar.reducedNside, skymap.scheme
    )
    radecs = co.SkyCoord(rapix, decpix, frame="icrs", unit=(u.deg, u.deg))
    # Pixels of the percentageMOC region, used to check whether a previously
    # observed pointing overlaps the region before subtracting it
    regionPix = skymap.getPixIdArea(obspar.percentageMOC, obspar.reducedNside)
    if PointingFile is not None:
        SubtractPointings2D(
            PointingFile,
            prob,
            skymap.is_nested,
            obspar,
            pixlist,
            pixlistHR,
            regionPix,
            counts=previous,
        )

    satellites = {}
    for time, obspar, duration in _campaign_runs(
        obsparameters, ObservationTime0, previous, remaining
    ):
        occulted = None
        if obspar.base == "space":
            key = (obspar.obs_name, obspar.stationsurl)
            if key not in satellites:
                satellites[key] = GetSatelliteName(*key)
            satellite = satellites[key]
            # No exposure of the satellite overlaps a passage through the SAA
            sat_time = GetSatelliteTime(satellite, time)
            position, location = GetSatellitePositions(satellite, sat_time)
            visible, _, occulted = OccultationCut(
                prob, skymap.is_nested, reducedNside, time, obspar, position, location
            )
        else:
            visible, _ = ZenithAngleCut(prob, skymap.is_nested, time, obspar)
        if not visible:
            continue
        rounds = [(pixlist, pixlistHR)]
        if obspar.secondRound:
            rounds.append((pixlist1, pixlistHR1))
        for number, (covered, covered_hr) in enumerate(rounds, 1):
            score, centre, _, _ = ComputeProbability2D(
                obspar,
                prob,
                skymap.is_nested,
                highres,
                radecs,
                time,
                covered,
                covered_hr,
                len(Round),
                dirName,
                occulted,
            )
            if centre is None or score <= obspar.minProbcut:
                continue
            Round.append(number)
            P_GWarray.append(float(f"{score:1.4f}"))
            RAarray.append(float(f"{centre.ra.deg:3.4f}"))
            DECarray.append(float(f"{centre.dec.deg:3.4f}"))
            ObservationTimearray.append(_to_the_second(time))
            ObsName.append(obspar.obs_name)
            Duration.append(duration)
            Fov_obs.append(obspar.FOV)
            remaining[obspar] -= 1
            break

    SuggestedPointings = Table(
        [
            ObservationTimearray,
            RAarray,
            DECarray,
            P_GWarray,
            Round,
            ObsName,
            Duration,
            Fov_obs,
        ],
        names=[
            "Time[UTC]",
            "RA[deg]",
            "DEC[deg]",
            "PGW",
            "Round",
            "ObsName",
            "Duration",
            "FoV",
        ],
    )
    logger.info(f"The total probability PGW: {np.sum(P_GWarray):.4f}")

    return SuggestedPointings, obsparameters


def PGalinFoV_NObs(
    skymap, nameEvent, ObservationTime0, PointingFile, galFile, obsparameters, dirName
):
    """
    Compute the optimal observation schedule based on galaxy probability and gravitational wave data for multiple observatories.
    """
    for obspar in obsparameters:
        _check_strategy(obspar)

    previous = Counter()
    remaining = {}
    # START
    #################################################################################################################################################
    # Pixels covered by the pointings of the two rounds
    alreadysumipixarray1 = CoveredPixels.for_nside(obsparameters[0].HRnside)
    alreadysumipixarray2 = CoveredPixels.for_nside(obsparameters[0].HRnside)
    #################################################################################################################################################
    obspar = obsparameters[0]

    nside = obspar.HRnside
    prob = skymap.getMap("prob", obspar.HRnside)

    # Pixels of the percentageMOC region, used to check whether a previously
    # observed pointing overlaps the region before subtracting it
    regionPix = skymap.getPixIdArea(obspar.percentageMOC, obspar.reducedNside)

    # load galaxy catalogue
    if not obspar.mangrove:
        cat = LoadGalaxies(galFile)
    else:
        cat = LoadGalaxies_SteMgal(galFile)

    tGals0 = prepare_galaxies(skymap, cat, obspar)
    sum_dP_dV = tGals0.meta["sum_dP_dV"]
    del cat

    # Add observed pixels to pixlist
    tGals = tGals0
    if PointingFile is not None:
        _, _, tGals, _, _, alreadysumipixarray1, _ = SubtractPointings(
            PointingFile,
            tGals0,
            alreadysumipixarray1,
            sum_dP_dV,
            prob,
            skymap.is_nested,
            obspar,
            nside,
            regionPix,
            counts=previous,
        )

    schedule = _GalaxySchedule(
        skymap,
        prob,
        nside,
        tGals,
        sum_dP_dV,
        (alreadysumipixarray1, alreadysumipixarray2),
        nameEvent,
        dirName,
    )
    #################################################################################################################################################
    for time, obspar, duration in _campaign_runs(
        obsparameters, ObservationTime0, previous, remaining
    ):
        label = (
            _to_the_second(time)
            if obspar.strategy == "integrated"
            else time.strftime(TIME_FORMAT)
        )
        if schedule.observe(time, obspar, label, duration):
            remaining[obspar] -= 1

    SuggestedPointings = schedule.table()
    logger.info(f"The total probability PGal: {np.sum(SuggestedPointings['Pgal'])}")
    logger.info(f"The total probability PGW: {np.sum(SuggestedPointings['PGW'])}")
    return SuggestedPointings, tGals0, obsparameters


def _space_visibility(obs, start, prob, nside, nested, pixels, directory):
    """
    The exposures of a satellite and the candidate centres visible in each.

    The exposures are those of `_site_runs`: one per time step from ``start``
    until ``duration`` minutes later, outside the veto windows and the
    passages through the SAA. A centre can be observed in an exposure if it
    is not occulted when the exposure starts and when it ends.

    Returns
    -------
    times, saa : list
        The regular time samples and their SAA flags, for the SAA plot and
        table (`SAA_Times`).
    runs : list of (datetime.datetime, float)
        Start and length in minutes of each exposure.
    slots : numpy.ndarray of bool
        ``slots[i, j]``: centre ``pixels[j]`` can be observed in exposure i.
    occulted : numpy.ndarray of int
        Pixels occulted at the start or the end of at least one exposure.
    """
    satellite = GetSatelliteName(obs.obs_name, obs.stationsurl)
    step = _space_time_step(obs)
    times, saa = SAA_Times(
        obs.duration,
        start,
        start,
        satellite,
        [],
        [],
        step,
        obs.doPlot,
        directory,
        obs.datasetDir,
        obs.SAAThreshold,
        getattr(obs, "igrfcoeffs", None),
    )
    first = Observer._as_utc_datetime(start)
    stop = first + datetime.timedelta(minutes=obs.duration)
    runs = [
        (begin, minutes)
        for begin, _, minutes in _site_runs(
            obs, first, stop, {obs: 1}, step, _saa_passages(obs, first, stop)
        )
    ]

    occulted = np.zeros(len(prob), dtype=bool)
    hidden = {}  # the end of an exposure is often the start of the next one

    def hidden_at(time):
        if time not in hidden:
            position, location = GetSatellitePositions(
                satellite, GetSatelliteTime(satellite, time)
            )
            _, masked, _ = OccultationCut(
                prob, nested, nside, time, obs, position, location
            )
            occulted[masked.mask] = True
            hidden[time] = masked.mask[pixels]
        return hidden[time]

    slots = np.zeros((len(runs), len(pixels)), dtype=bool)
    for i, (begin, minutes) in enumerate(runs):
        end = begin + datetime.timedelta(minutes=minutes)
        slots[i] = ~(hidden_at(begin) | hidden_at(end))
    return times, saa, runs, slots, np.flatnonzero(occulted)


def _grid(skymap, obs, history, directory, gal_file=None, start=None):
    """Build the same grid for standalone tiling and for a satellite campaign."""
    if start is not None:
        check_durations(obs, space=True)
    nested = skymap.is_nested
    high_nside, nside = GetBestNSIDE(obs.reducedNside, obs.HRnside, obs.FOV)
    prob = skymap.getMap("prob", nside)
    ra, dec, _ = GetRegionPixReduced(prob, obs.percentageMOC, nside, skymap.scheme)
    coords = co.SkyCoord(ra, dec, unit="deg")
    pixels = TransformRADecToPix(coords, nested, nside)
    budget = obs.maxRuns
    previous = []
    if history is not None:
        region = skymap.getPixIdArea(obs.percentageMOC, nside)
        previous = list(previous_fields(history, obs, region, nside, nested))
        if obs.countPrevious:
            budget = max(0, budget - len(previous))

    if budget <= 0:
        names = (
            ("PIXRA", "PIXDEC", "PIXFOVPROB")
            if gal_file is not None
            else ("PIX", "PIXRA", "PIXDEC", "PIXFOVPROB", "PIXGAIN")
        )
        grid = Table(
            names=names, dtype=[int if name == "PIX" else float for name in names]
        )
        if start is None:
            return grid
        return _assign_space_slots(
            grid,
            obs,
            nside,
            nested,
            gal_file,
            [],
            [],
            [],
            np.empty((0, 0), bool),
            np.array([], int),
            np.array([], int),
        )

    occulted = np.array([], dtype=int)
    if start is not None:
        times, saa, runs, slots, occulted = _space_visibility(
            obs, start, prob, nside, nested, pixels, directory
        )
        # Exclude permanently unavailable centres before they can consume a
        # place in the grid or mark a neighbouring field's pixels as covered.
        usable = slots.any(axis=0)
        coords, pixels, slots = coords[usable], pixels[usable], slots[:, usable]

    if gal_file is None:
        high = skymap.getMap("prob", high_nside)
        covered = CoveredPixels.for_nside(high_nside)
        for centre, radius in previous:
            if obs.numberSides:
                vertices = Tools.get_regular_polygon_vertices(
                    centre.ra.deg, centre.dec.deg, radius, obs.numberSides, 0
                )
                covered.extend(
                    hp.query_polygon(high_nside, vertices, inclusive=True, nest=nested)
                )
            else:
                covered.extend(
                    hp.query_disc(
                        high_nside,
                        centre.cartesian.xyz.value,
                        np.deg2rad(radius),
                        nest=nested,
                    )
                )
        grid = GetBestGridPos2D(
            prob,
            nested,
            high,
            high_nside,
            nside,
            pixels,
            obs.FOV,
            budget,
            occulted,
            obs.doPlot,
            directory,
            obs.numberSides,
            covered,
            obs.minProbcut,
        )
    else:
        load = LoadGalaxies_SteMgal if obs.mangrove else LoadGalaxies
        galaxies = prepare_galaxies(skymap, load(gal_file), obs)
        total = galaxies.meta["sum_dP_dV"]
        for centre, radius in previous:
            _, galaxies = ComputePGalinFOV(
                prob, galaxies, centre, radius, total, obs.numberSides, UsePix=True
            )
        grid = GetBestGridPos3D(
            prob,
            nested,
            galaxies,
            coords,
            pixels,
            obs.FOV,
            total,
            high_nside,
            obs.numberSides,
            budget,
            obs.doPlot,
            directory,
            nside,
            occulted,
            obs.minProbcut,
        )
    if start is None:
        return grid
    return _assign_space_slots(
        grid, obs, nside, nested, gal_file, times, saa, runs, slots, pixels, occulted
    )


def _assign_space_slots(
    grid, obs, nside, nested, gal_file, times, saa, runs, slots, pixels, occulted
):
    """
    Choose one unused field per exposure, retaining the visibility diagnostics.

    ``TestTime``, ``AvailablePixPerTime`` and ``ProbaTime`` of the result have
    one entry per exposure of ``runs``; ``SatTimes`` and ``saa`` are the
    regular time samples of the SAA table.
    """
    grid_pixels = hp.ang2pix(
        nside, grid["PIXRA"], grid["PIXDEC"], nest=nested, lonlat=True
    )
    order = np.argsort(pixels)
    indices = order[np.searchsorted(pixels[order], grid_pixels)]
    available = slots[:, indices]
    weights = np.asarray(grid["PIXFOVPROB"])
    used = np.zeros(len(grid), dtype=bool)
    chosen, starts, durations = [], [], []
    for i, mask in enumerate(available):
        options = np.flatnonzero(mask & ~used)
        if len(options):
            best = options[0]  # grid is already in priority order
            used[best] = True
            chosen.append(best)
            begin, minutes = runs[i]
            starts.append(_to_the_second(begin).strftime(TIME_FORMAT))
            durations.append(minutes)
    fields = grid[np.asarray(chosen, dtype=int)]
    score = "PGal" if gal_file is not None else "PGW"
    pointings = Table(
        [
            np.repeat(obs.obs_name, len(fields)),
            fields["PIXRA"],
            fields["PIXDEC"],
            fields["PIXFOVPROB"],
            np.asarray(starts, dtype=str),
            np.asarray(durations, dtype=float),
        ],
        names=["ObsName", "RA[deg]", "DEC[deg]", score, "Time[UTC]", "Duration"],
    )
    result = {
        "SatTimes": times,
        "saa": saa,
        "first_values1": grid,
        "first_values": fields,
        "TestTime": [_to_the_second(begin) for begin, _ in runs],
        "AvailablePixPerTime": [grid_pixels[mask] for mask in available],
        "ProbaTime": [weights[mask] for mask in available],
        "Occultedpixels": occulted,
        "reducedNside": nside,
    }
    return pointings, result


def GetBestTiles2D(skymap, nameEvent, PointingFile, obsparameters, dirName):
    """
    Select tiles by the probability they add to the tiles already selected.

    ``PGW`` is the probability in the whole field, overlap with other tiles
    included, as before. The added probability of each tile is the ``PIXGAIN``
    column of the grid table (``first_values1`` of the space schedulers); it
    is not written to the schedule.
    """
    grid = _grid(skymap, obsparameters[0], PointingFile, dirName)
    return Table(
        [grid["PIXRA"], grid["PIXDEC"], grid["PIXFOVPROB"]],
        names=["RA[deg]", "DEC[deg]", "PGW"],
    )


def GetBestTiles3D(skymap, nameEvent, PointingFile, galFile, obsparameters, dirName):
    """Select fields on the grid using galaxies outside previous observations."""
    obs = obsparameters[0]
    grid = _grid(skymap, obs, PointingFile, dirName, galFile)
    return Table(
        [
            np.repeat(obs.obs_name, len(grid)),
            grid["PIXRA"],
            grid["PIXDEC"],
            grid["PIXFOVPROB"],
        ],
        names=["ObsName", "RA[deg]", "DEC[deg]", "PGal"],
    )


def PGWinFoV_Space_NObs(
    skymap, nameEvent, ObservationTime0, PointingFile, obsparameters, dirName
):
    """Schedule 2D grid fields in usable satellite time slots and return diagnostics."""
    return _grid(
        skymap, obsparameters[0], PointingFile, dirName, start=ObservationTime0
    )


def PGalinFoV_Space_NObs(
    skymap, nameEvent, ObservationTime0, PointingFile, galFile, obsparameters, dirName
):
    """Schedule 3D grid fields in usable satellite time slots and return diagnostics."""
    return _grid(
        skymap, obsparameters[0], PointingFile, dirName, galFile, ObservationTime0
    )
