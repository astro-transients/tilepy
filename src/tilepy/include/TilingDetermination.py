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
import logging

import astropy.coordinates as co
import healpy as hp
import numpy as np
import pytz
from astropy import units as u
from astropy.table import Table

from tilepy.progress import report

from ._fast import CoveredPixels, pairs_closer_than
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
    ComputeProbability2D,
    ComputeProbGalTargeted,
    ComputeProbPGALIntegrateFoV,
    FilterGalaxies,
    FindMatchingCoords,
    FindMatchingPixList,
    GetBestNSIDE,
    GetRegionPixReduced,
    GetSatelliteName,
    GetSatellitePositions,
    GetSatelliteTime,
    LoadGalaxies,
    LoadGalaxies_SteMgal,
    MangroveGalaxiesProbabilities,
    ModifyCatalogue,
    NextWindowTools,
    NightDarkObservation,
    NightDarkObservationwithGreyTime,
    SubtractPointings,
    SubtractPointings2D,
    Tools,
    TransformPixToRaDec,
    TransformRADecToPix,
)

utc = pytz.UTC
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


def _check_strategy(obspar):
    """The 3D schedulers need to know how galaxies are turned into pointings."""
    if obspar.strategy not in GALAXY_STRATEGIES:
        raise ValueError(
            f"The 3D algorithm needs 'strategy = integrated' or 'strategy = targeted' "
            f"in the [tiling] section of the configuration of {obspar.obs_name}, "
            f"got {obspar.strategy!r}."
        )


def _flatten_pixel_lists(pixel_lists):
    """The pixels of all the lists, one after the other, as one list."""
    if len(pixel_lists) == 0:
        return []
    return np.concatenate(
        [np.asarray(pixels, dtype=np.int64) for pixels in pixel_lists]
    ).tolist()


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
            maxRuns = obspar.maxRuns - doneObs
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
        NightDarkRuns = NightDarkObservationwithGreyTime(ObservationTime0, obspar)
    else:
        NightDarkRuns = NightDarkObservation(ObservationTime0, obspar)

    report(
        task_id,
        progress=0.2,
        message="Finished calculating night and dark time windows",
        status="in_progress",
    )

    counter = 0
    for j, NightDarkRun in enumerate(NightDarkRuns):
        if len(ObservationTimearray) < maxRuns:
            ObservationTime = NightDarkRun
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
                            ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                        )
                        ObsName.append(obspar.obs_name)
                        Duration.append(obspar.duration)
                        Fov_obs.append(obspar.FOV)
                        counter = counter + 1
                elif TC is not None and P_GW >= obspar.minProbcut:
                    Round.append(1)
                    P_GWarray.append(float(f"{float(P_GW):1.4f}"))
                    RAarray.append(float(f"{float(TC.ra.deg):3.4f}"))
                    DECarray.append(float(f"{float(TC.dec.deg):3.4f}"))
                    ObservationTimearray.append(
                        ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                    )
                    ObsName.append(obspar.obs_name)
                    Duration.append(obspar.duration)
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

    # correlate GW map with galaxy catalog, retrieve ordered list
    if not obspar.mangrove:
        cat = skymap.computeGalaxyProbability(cat)
        tGals0 = FilterGalaxies(cat, obspar.minimumProbCutForCatalogue)
        sum_dP_dV = cat["dp_dV"].sum()
    else:
        cat = skymap.computeGalaxyProbability(cat)
        tGals0 = FilterGalaxies(cat, obspar.minimumProbCutForCatalogue)
        tGals0 = MangroveGalaxiesProbabilities(tGals0)
        sum_dP_dV = cat["dp_dV"].sum()
    # For the ranking, which only gets the galaxies above the cut
    tGals0.meta["sum_dP_dV"] = float(sum_dP_dV)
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
            maxRuns = obspar.maxRuns - doneObs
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

    tGals_aux = tGals
    tGals_aux2 = tGals

    P_GALarray = []
    P_GWarray = []
    ObservationTimearray = []
    RAarray = []
    DECarray = []
    ObsName = []
    Duration = []
    Fov_obs = []

    Round = []
    logger.info("----------   NEW FOLLOW-UP ATTEMPT   ----------")
    logger.info(
        f"maxRuns: {maxRuns}, MinimumProbCutForCatalogue: {obspar.minimumProbCutForCatalogue}"
    )

    if obspar.useGreytime:
        NightDarkRuns = NightDarkObservationwithGreyTime(ObservationTime0, obspar)
    else:
        NightDarkRuns = NightDarkObservation(ObservationTime0, obspar)

    report(
        task_id,
        progress=0.2,
        message="Finished calculating night and dark time windows",
        status="in_progress",
    )

    counter = 0
    if obspar.strategy == "integrated":
        for j, NightDarkRun in enumerate(NightDarkRuns):
            if len(ObservationTimearray) < maxRuns:
                ObservationTime = NightDarkRun
                visible, altaz, tGals_aux = VisibleAtTime(
                    ObservationTime, tGals_aux, obspar
                )
                if visible:
                    # select galaxies within the slightly enlarged visibility window
                    visiMask = altaz.alt.value > 90.0 - (obspar.maxZenith + obspar.FOV)
                    visiGals = tGals_aux[visiMask]
                    visiGals = ModifyCatalogue(prob, visiGals, obspar.FOV, sum_dP_dV)
                    mask, minz = FulfillsRequirement(
                        visiGals, obspar, UsePix=False, time=ObservationTime
                    )
                    if obspar.useGreytime:
                        maskgrey = FulfillsRequirementGreyObservations(
                            ObservationTime, visiGals, obspar
                        )
                        finalGals = visiGals[mask & maskgrey]
                    if not obspar.useGreytime:
                        finalGals = visiGals[mask]
                    if not len(finalGals["dp_dV_FOV"]):
                        logger.info(
                            f"Condition not met at {ObservationTime}: no surviving galaxies."
                        )
                        continue
                    if finalGals["dp_dV_FOV"][0] > obspar.minProbcut:
                        # final galaxies within the FoV
                        # print(f"Condition met at {ObservationTime}: dp/dV_FOV = {finalGals['dp_dV_FOV'][0]} is greater than {obspar.minProbcut}")
                        if (
                            (finalGals["dp_dV_FOV"][0] < (2 * obspar.minProbcut))
                            and (sum(P_GWarray) > 0.40)
                            and obspar.secondRound
                        ):
                            visible, altaz, tGals_aux2 = VisibleAtTime(
                                ObservationTime, tGals_aux2, obspar
                            )
                            if visible:
                                visiMask = altaz.alt.value > 90.0 - (
                                    obspar.maxZenith + obspar.FOV
                                )
                                visiGals2 = tGals_aux2[visiMask]
                                visiGals2 = ModifyCatalogue(
                                    prob, visiGals2, obspar.FOV, sum_dP_dV
                                )

                                mask, minz = FulfillsRequirement(
                                    visiGals2,
                                    obspar,
                                    UsePix=False,
                                    time=ObservationTime,
                                )

                                if obspar.useGreytime:
                                    maskgrey = FulfillsRequirementGreyObservations(
                                        ObservationTime, visiGals2, obspar
                                    )
                                    finalGals2 = visiGals2[mask & maskgrey]
                                if not obspar.useGreytime:
                                    finalGals2 = visiGals2[mask]
                                # No round-2 candidate left: fall back to round 1
                                visible = len(finalGals2) > 0
                            if visible:
                                p_gal, p_gw, tGals_aux2, alreadysumipixarray2 = (
                                    ComputeProbPGALIntegrateFoV(
                                        prob,
                                        skymap.is_nested,
                                        ObservationTime,
                                        obspar.location,
                                        finalGals2,
                                        False,
                                        visiGals2,
                                        tGals_aux2,
                                        sum_dP_dV,
                                        alreadysumipixarray2,
                                        nside,
                                        minz,
                                        obspar,
                                        counter,
                                        nameEvent,
                                        dirName,
                                        obspar.doPlot,
                                    )
                                )

                                RAarray.append(
                                    float(
                                        "{:3.4f}".format(
                                            float(finalGals2["RAJ2000"][0])
                                        )
                                    )
                                )
                                DECarray.append(
                                    float(
                                        "{:3.4f}".format(
                                            float(finalGals2["DEJ2000"][0])
                                        )
                                    )
                                )
                                Round.append(2)
                                P_GALarray.append(float(f"{p_gal:1.4f}"))
                                P_GWarray.append(float(f"{p_gw:1.4f}"))
                                ObservationTimearray.append(
                                    ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                                )
                                ObsName.append(obspar.obs_name)
                                Duration.append(obspar.duration)
                                Fov_obs.append(obspar.FOV)
                                counter = counter + 1

                            else:
                                p_gal, p_gw, tGals_aux, alreadysumipixarray1 = (
                                    ComputeProbPGALIntegrateFoV(
                                        prob,
                                        skymap.is_nested,
                                        ObservationTime,
                                        obspar.location,
                                        finalGals,
                                        False,
                                        visiGals,
                                        tGals_aux,
                                        sum_dP_dV,
                                        alreadysumipixarray1,
                                        nside,
                                        minz,
                                        obspar,
                                        counter,
                                        nameEvent,
                                        dirName,
                                        obspar.doPlot,
                                    )
                                )
                                RAarray.append(
                                    float(
                                        "{:3.4f}".format(float(finalGals["RAJ2000"][0]))
                                    )
                                )
                                DECarray.append(
                                    float(
                                        "{:3.4f}".format(float(finalGals["DEJ2000"][0]))
                                    )
                                )
                                Round.append(1)
                                P_GALarray.append(float(f"{p_gal:1.4f}"))
                                P_GWarray.append(float(f"{p_gw:1.4f}"))
                                ObservationTimearray.append(
                                    ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                                )
                                ObsName.append(obspar.obs_name)
                                Duration.append(obspar.duration)
                                Fov_obs.append(obspar.FOV)
                                counter = counter + 1
                        else:
                            # print("We are in round 1")
                            # print("\n=================================")
                            # print("TARGET COORDINATES AND DETAILS...")
                            # print("=================================")
                            p_gal, p_gw, tGals_aux, alreadysumipixarray1 = (
                                ComputeProbPGALIntegrateFoV(
                                    prob,
                                    skymap.is_nested,
                                    ObservationTime,
                                    obspar.location,
                                    finalGals,
                                    False,
                                    visiGals,
                                    tGals_aux,
                                    sum_dP_dV,
                                    alreadysumipixarray1,
                                    nside,
                                    minz,
                                    obspar,
                                    counter,
                                    nameEvent,
                                    dirName,
                                    obspar.doPlot,
                                )
                            )

                            RAarray.append(
                                float("{:3.4f}".format(float(finalGals["RAJ2000"][0])))
                            )
                            DECarray.append(
                                float("{:3.4f}".format(float(finalGals["DEJ2000"][0])))
                            )
                            Round.append(1)
                            P_GALarray.append(float(f"{p_gal:1.4f}"))
                            P_GWarray.append(float(f"{p_gw:1.4f}"))
                            ObservationTimearray.append(
                                ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                            )
                            ObsName.append(obspar.obs_name)
                            Duration.append(obspar.duration)
                            Fov_obs.append(obspar.FOV)
                            counter = counter + 1

                    else:
                        logger.info(
                            f"Condition not met at {ObservationTime}: dp/dV_FOV = {finalGals['dp_dV_FOV'][0]} must be greater than {obspar.minProbcut}"
                        )
                report(
                    task_id,
                    progress=0.2 + 0.72 * (j / len(NightDarkRuns)),
                    message=f"Processing night/dark time window {j + 1} of {len(NightDarkRuns)}",
                    status="in_progress",
                )

            else:
                break
    if obspar.strategy == "targeted":
        for j, NightDarkRun in enumerate(NightDarkRuns):
            if len(ObservationTimearray) < maxRuns:
                ObservationTime = NightDarkRun
                visible, altaz, tGals_aux = VisibleAtTime(
                    ObservationTime, tGals_aux, obspar
                )
                if visible:
                    # select galaxies within the slightly enlarged visibility window
                    visiMask = altaz.alt.value > 90.0 - (obspar.maxZenith + obspar.FOV)
                    visiGals = tGals_aux[visiMask]
                    mask, minz = FulfillsRequirement(
                        visiGals, obspar, UsePix=False, time=ObservationTime
                    )
                    if obspar.useGreytime:
                        maskgrey = FulfillsRequirementGreyObservations(
                            ObservationTime, visiGals, obspar
                        )
                        finalGals = visiGals[mask & maskgrey]
                    if not obspar.useGreytime:
                        finalGals = visiGals[mask]
                    if not len(finalGals["dp_dV"]):
                        logger.info(
                            f"Condition not met at {ObservationTime}: no surviving galaxies."
                        )
                        continue
                    # print('finalGals', finalGals,tGals['dp_dV'][:1]*obspar.minProbcut)
                    if finalGals["dp_dV"][0] > tGals["dp_dV"][0] * obspar.minProbcut:
                        # print(f"Condition met at {ObservationTime}: dp/dV_FOV = {finalGals['dp_dV'][0]} is greater than {obspar.minProbcut}")
                        if (
                            (finalGals["dp_dV"][0] < (2 * obspar.minProbcut))
                            and (sum(P_GWarray) > 0.40)
                            and obspar.secondRound
                        ):
                            visible, altaz, tGals_aux2 = VisibleAtTime(
                                ObservationTime, tGals_aux2, obspar
                            )
                            if visible:
                                visiMask = altaz.alt.value > 90.0 - (
                                    obspar.maxZenith + obspar.FOV
                                )
                                visiGals2 = tGals_aux2[visiMask]
                                mask, minz = FulfillsRequirement(
                                    visiGals2,
                                    obspar,
                                    UsePix=False,
                                    time=ObservationTime,
                                )

                                if obspar.useGreytime:
                                    maskgrey = FulfillsRequirementGreyObservations(
                                        ObservationTime, visiGals2, obspar
                                    )
                                    finalGals2 = visiGals2[mask & maskgrey]
                                if not obspar.useGreytime:
                                    finalGals2 = visiGals2[mask]
                                # No round-2 candidate left: fall back to round 1
                                visible = len(finalGals2) > 0
                            if visible:
                                p_gal, p_gw, tGals_aux2, alreadysumipixarray2 = (
                                    ComputeProbGalTargeted(
                                        prob,
                                        skymap.is_nested,
                                        ObservationTime,
                                        finalGals2,
                                        visiGals2,
                                        tGals_aux2,
                                        sum_dP_dV,
                                        alreadysumipixarray2,
                                        nside,
                                        minz,
                                        obspar,
                                        counter,
                                        dirName,
                                    )
                                )

                                RAarray.append(
                                    float(
                                        "{:3.4f}".format(
                                            float(finalGals2["RAJ2000"][0])
                                        )
                                    )
                                )
                                DECarray.append(
                                    float(
                                        "{:3.4f}".format(
                                            float(finalGals2["DEJ2000"][0])
                                        )
                                    )
                                )
                                Round.append(2)
                                P_GALarray.append(float(f"{p_gal:1.4f}"))
                                P_GWarray.append(float(f"{p_gw:1.4f}"))
                                ObservationTimearray.append(
                                    ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                                )
                                ObsName.append(obspar.obs_name)
                                Duration.append(obspar.duration)
                                Fov_obs.append(obspar.FOV)
                                counter = counter + 1

                            else:
                                p_gal, p_gw, tGals_aux, alreadysumipixarray1 = (
                                    ComputeProbGalTargeted(
                                        prob,
                                        skymap.is_nested,
                                        ObservationTime,
                                        finalGals,
                                        visiGals,
                                        tGals_aux,
                                        sum_dP_dV,
                                        alreadysumipixarray1,
                                        nside,
                                        minz,
                                        obspar,
                                        counter,
                                        dirName,
                                    )
                                )
                                RAarray.append(
                                    float(
                                        "{:3.4f}".format(float(finalGals["RAJ2000"][0]))
                                    )
                                )
                                DECarray.append(
                                    float(
                                        "{:3.4f}".format(float(finalGals["DEJ2000"][0]))
                                    )
                                )
                                Round.append(1)
                                P_GALarray.append(float(f"{p_gal:1.4f}"))
                                P_GWarray.append(float(f"{p_gw:1.4f}"))
                                ObservationTimearray.append(
                                    ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                                )
                                ObsName.append(obspar.obs_name)
                                Duration.append(obspar.duration)
                                Fov_obs.append(obspar.FOV)
                                counter = counter + 1
                        else:
                            # print("We are in round 1")
                            p_gal, p_gw, tGals_aux, alreadysumipixarray1 = (
                                ComputeProbGalTargeted(
                                    prob,
                                    skymap.is_nested,
                                    ObservationTime,
                                    finalGals,
                                    visiGals,
                                    tGals_aux,
                                    sum_dP_dV,
                                    alreadysumipixarray1,
                                    nside,
                                    minz,
                                    obspar,
                                    counter,
                                    dirName,
                                )
                            )
                            RAarray.append(
                                float("{:3.4f}".format(float(finalGals["RAJ2000"][0])))
                            )
                            DECarray.append(
                                float("{:3.4f}".format(float(finalGals["DEJ2000"][0])))
                            )
                            Round.append(1)
                            P_GALarray.append(float(f"{p_gal:1.4f}"))
                            P_GWarray.append(float(f"{p_gw:1.4f}"))
                            ObservationTimearray.append(
                                ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                            )
                            ObsName.append(obspar.obs_name)
                            Duration.append(obspar.duration)
                            Fov_obs.append(obspar.FOV)
                            counter = counter + 1

                    else:
                        logger.info(
                            f"Condition not met at {ObservationTime}: dp/dV = {finalGals['dp_dV'][0]} must be greater than {obspar.minProbcut}"
                        )

                report(
                    task_id,
                    progress=0.2 + 0.72 * (j / len(NightDarkRuns)),
                    message=f"Processing night/dark time window {j + 1} of {len(NightDarkRuns)}",
                    status="in_progress",
                )

            else:
                break

    # List of suggested pointings
    SuggestedPointings = Table(
        [
            ObservationTimearray,
            RAarray,
            DECarray,
            P_GWarray,
            P_GALarray,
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
            "Pgal",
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
        report(
            task_id,
            progress=1.0,
            message="Finished the pointing calculation",
            status="completed",
        )

        logger.info(
            "============================================================================================\n"
        )
        logger.info(f"The total probability PGal: {np.sum(P_GALarray):.4f}")
        logger.info(f"The total probability PGW: {np.sum(P_GWarray):.4f}")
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
    if obs_time.tzinfo is None:
        obs_time = utc.localize(obs_time)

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

    obs_time, SameNight, NewActiveObs, NewActiveObsStart = ObservationStartperObs(
        obsparameters, ObservationTime0
    )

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
    maxRuns = obspar.maxRuns
    # Add observed pixels to pixlist
    if PointingFile is not None:
        pixlist, pixlistHR, sumPGW, doneObs = SubtractPointings2D(
            PointingFile, prob, skymap.is_nested, obspar, pixlist, pixlistHR, regionPix
        )

        if obspar.countPrevious:
            maxRuns = obspar.maxRuns - doneObs
        logger.info(
            "==========================================================================================="
        )
        logger.info(f"Total GW probability already covered: {sumPGW}")
        logger.info(
            f"Count Previous = {obspar.countPrevious}, Number of pointings already done: {doneObs}, "
            f"Max Runs was {obspar.maxRuns}, now is {maxRuns}"
        )
        logger.info(
            "==========================================================================================="
        )
    #################################################################################################################################################
    ITERATION_OBS = 0
    TIME_MIN_ALL = []
    TIME_MIN = obs_time + datetime.timedelta(hours=12)
    if TIME_MIN.tzinfo is None:
        TIME_MIN = utc.localize(TIME_MIN)
    NewActiveObsTime = NewActiveObsStart
    NUMBER_OBS = np.zeros(len(NewActiveObs))
    #################################################################################################################################################
    counter = 0
    i = 0
    couter_per_obs = np.zeros(len(NewActiveObs))
    satellites = {}
    logger.info(
        "Observatories that can observe, by start time: "
        f"{[obs.obs_name for obs in NewActiveObs]}"
    )
    while (i < 500) & any(SameNight):
        for j, obs in enumerate(NewActiveObs):
            obspar = obs
            logger.info(f"Observatory: {obspar.obs_name}")
            ObservationTime = NewActiveObsTime[j]
            if ITERATION_OBS == len(obsparameters):
                TIME_MIN_ALL = []
                ITERATION_OBS = 0
            ITERATION_OBS += 1

            if obspar.base == "space":
                # Read the orbital elements once per satellite, not at every step
                satellite_key = (obspar.obs_name, obspar.stationsurl)
                if satellite_key not in satellites:
                    satellites[satellite_key] = GetSatelliteName(*satellite_key)
                SatelliteName = satellites[satellite_key]

            if couter_per_obs[j] >= maxRuns:
                SameNight[j] = False
            if (TIME_MIN >= NewActiveObsTime[j]) & SameNight[j]:
                pixlistHROcc = None
                if obspar.base == "space":
                    SatelliteTime = GetSatelliteTime(SatelliteName, ObservationTime)
                    satellitePosition, satelliteLocation = GetSatellitePositions(
                        SatelliteName, SatelliteTime
                    )
                    ObsBool, _yprob, pixlistHROcc = OccultationCut(
                        prob,
                        skymap.is_nested,
                        reducedNside,
                        ObservationTime,
                        obspar,
                        satellitePosition,
                        satelliteLocation,
                    )
                else:
                    ObsBool, _yprob = ZenithAngleCut(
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
                        pixlistHROcc,
                    )
                    # print(P_GW, obspar.name)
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
                            pixlistHROcc,
                        )
                        if P_GW <= obspar.minProbcut:
                            logger.info(
                                f"Tile Pgw= {P_GW} is smaller than the minProbCut "
                                f"({obspar.minProbcut}) => skip this tile"
                            )
                        else:
                            Round.append(2)
                            P_GWarray.append(float(f"{float(P_GW):1.4f}"))
                            RAarray.append(float(f"{float(TC.ra.deg):3.4f}"))
                            DECarray.append(float(f"{float(TC.dec.deg):3.4f}"))
                            ObservationTime = str(ObservationTime).split("+")[0]
                            try:
                                ObservationTime = datetime.datetime.strptime(
                                    ObservationTime, "%Y-%m-%d %H:%M:%S"
                                )
                            except ValueError:
                                ObservationTime = str(ObservationTime).split(".")[0]
                                ObservationTime = datetime.datetime.strptime(
                                    ObservationTime, "%Y-%m-%d %H:%M:%S"
                                )
                            ObservationTimearray.append(ObservationTime)
                            ObsName.append(obspar.obs_name)
                            counter = counter + 1
                            couter_per_obs[j] += 1
                            Duration.append(obspar.duration)
                            Fov_obs.append(obspar.FOV)

                    elif TC is not None and P_GW >= obspar.minProbcut:
                        Round.append(1)
                        P_GWarray.append(float(f"{float(P_GW):1.4f}"))
                        RAarray.append(float(f"{float(TC.ra.deg):3.4f}"))
                        DECarray.append(float(f"{float(TC.dec.deg):3.4f}"))
                        ObservationTime = str(ObservationTime).split("+")[0]
                        try:
                            ObservationTime = datetime.datetime.strptime(
                                ObservationTime, "%Y-%m-%d %H:%M:%S"
                            )
                        except ValueError:
                            ObservationTime = str(ObservationTime).split(".")[0]
                            ObservationTime = datetime.datetime.strptime(
                                ObservationTime, "%Y-%m-%d %H:%M:%S"
                            )
                        ObservationTimearray.append(ObservationTime)
                        ObsName.append(obspar.obs_name)
                        counter = counter + 1
                        couter_per_obs[j] += 1
                        Duration.append(obspar.duration)
                        Fov_obs.append(obspar.FOV)

                # HERE WE DETERMINE THE OBSERVATION DURATION ... FOR NOW WE USE 30 MINS FOR ALL
                NewActiveObsTime[j] = NewActiveObsTime[j] + datetime.timedelta(
                    minutes=obspar.duration
                )

                # HERE WE DETERMINE IF WE ARE STILL IN THE SAME NIGHT FOR THIS OBSERVATORY
                # if (NewActiveObsTime[j] > Tools.NextSunrise(obsstart, obspar)) | (obsstart > Tools.NextMoonrise(obsstart, obspar)):

                if obspar.base == "space":
                    if NewActiveObsTime[j] > obs_time + datetime.timedelta(hours=24):
                        SameNight[j] = False
                else:
                    if not obspar.useGreytime and not Tools.CheckWindow(
                        NewActiveObsTime[j], obspar
                    ):
                        SameNight[j] = False
                    if obspar.useGreytime and not Tools.CheckWindowGrey(
                        NewActiveObsTime[j], obspar
                    ):
                        SameNight[j] = False
                    obs_time_limit = obs_time + datetime.timedelta(hours=24)
                    if obspar.sunDown > 10 and NewActiveObsTime[j] > obs_time_limit:
                        SameNight[j] = False

                NUMBER_OBS[j] += 1

            if SameNight[j]:
                TIME_MIN = NewActiveObsTime[j]
                TIME_MIN_ALL.append(TIME_MIN)
                TIME_MIN = np.min(TIME_MIN_ALL)
            else:
                TIME_MIN = TIME_MIN + datetime.timedelta(hours=12)

        i += 1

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

    obs_time, SameNight, NewActiveObs, NewActiveObsStart = ObservationStartperObs(
        obsparameters, ObservationTime0
    )
    # START
    #################################################################################################################################################
    P_GALarray = []
    P_GWarray = []
    ObservationTimearray = []
    RAarray = []
    DECarray = []
    # Pixels covered by the pointings of the two rounds
    alreadysumipixarray1 = CoveredPixels.for_nside(obsparameters[0].HRnside)
    alreadysumipixarray2 = CoveredPixels.for_nside(obsparameters[0].HRnside)
    Round = []
    ObsName = []
    Duration = []
    Fov_obs = []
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

    # correlate GW map with galaxy catalog, retrieve ordered list
    if not obspar.mangrove:
        cat = skymap.computeGalaxyProbability(cat)
        tGals0 = FilterGalaxies(cat, obspar.minimumProbCutForCatalogue)
        sum_dP_dV = cat["dp_dV"].sum()
    else:
        cat = skymap.computeGalaxyProbability(cat)
        tGals0 = FilterGalaxies(cat, obspar.minimumProbCutForCatalogue)
        tGals0 = MangroveGalaxiesProbabilities(tGals0)
        sum_dP_dV = cat["dp_dV"].sum()
    # For the ranking, which only gets the galaxies above the cut
    tGals0.meta["sum_dP_dV"] = float(sum_dP_dV)

    # Add observed pixels to pixlist
    maxRuns = obspar.maxRuns
    if PointingFile is None:
        tGals = tGals0
        logger.info("No pointings were given to be subtracted")
    else:
        # tGals_aux = tGals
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
        if obspar.countPrevious:
            maxRuns = obspar.maxRuns - doneObs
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

    tGals_aux = tGals
    tGals_aux2 = tGals
    #################################################################################################################################################
    ITERATION_OBS = 0
    TIME_MIN_ALL = []
    TIME_MIN = obs_time + datetime.timedelta(hours=12)
    if TIME_MIN.tzinfo is None:
        TIME_MIN = utc.localize(TIME_MIN)
    NewActiveObsTime = NewActiveObsStart
    NUMBER_OBS = np.zeros(len(NewActiveObs))
    #################################################################################################################################################

    counter = 0
    i = 0
    couter_per_obs = np.zeros(len(NewActiveObs))
    while (i < 5000) & any(SameNight):
        for j, obs in enumerate(NewActiveObs):
            obspar = obs
            ObservationTime = NewActiveObsTime[j]
            if ITERATION_OBS == len(obsparameters):
                TIME_MIN_ALL = []
                ITERATION_OBS = 0

            ITERATION_OBS += 1
            if couter_per_obs[j] >= maxRuns:
                SameNight[j] = False
            if (TIME_MIN >= NewActiveObsTime[j]) & SameNight[j]:
                if obspar.strategy == "integrated":
                    visible, altaz, tGals_aux = VisibleAtTime(
                        ObservationTime, tGals_aux, obspar
                    )

                    if visible:
                        # select galaxies within the slightly enlarged visibility window
                        visiMask = altaz.alt.value > 90.0 - (
                            obspar.maxZenith + obspar.FOV
                        )
                        visiGals = tGals_aux[visiMask]
                        visiGals = ModifyCatalogue(
                            prob, visiGals, obspar.FOV, sum_dP_dV
                        )

                        mask, minz = FulfillsRequirement(
                            visiGals, obspar, UsePix=False, time=ObservationTime
                        )
                        if obspar.useGreytime:
                            maskgrey = FulfillsRequirementGreyObservations(
                                ObservationTime, visiGals, obspar
                            )
                            finalGals = visiGals[mask & maskgrey]
                        if not obspar.useGreytime:
                            finalGals = visiGals[mask]

                        if not len(finalGals):
                            logger.info(
                                f"Condition not met at {ObservationTime}: no surviving galaxies."
                            )
                        elif finalGals["dp_dV_FOV"][0] > obspar.minProbcut:
                            # final galaxies within the FoV
                            # print(f"Condition met at {ObservationTime}: dp/dV_FOV = {finalGals['dp_dV_FOV'][0]} is greater than {obspar.minProbcut}")
                            if (
                                (finalGals["dp_dV_FOV"][0] < (2 * obspar.minProbcut))
                                and (sum(P_GWarray) > 0.40)
                                and obspar.secondRound
                            ):
                                logger.info(
                                    f"Probability: {finalGals['dp_dV_FOV'][:1]}"
                                )
                                visible, altaz, tGals_aux2 = VisibleAtTime(
                                    ObservationTime, tGals_aux2, obspar
                                )
                                if visible:
                                    visiMask = altaz.alt.value > 90.0 - (
                                        obspar.maxZenith + obspar.FOV
                                    )
                                    visiGals2 = tGals_aux2[visiMask]
                                    visiGals2 = ModifyCatalogue(
                                        prob, visiGals2, obspar.FOV, sum_dP_dV
                                    )

                                    mask, minz = FulfillsRequirement(
                                        visiGals2,
                                        obspar,
                                        UsePix=False,
                                        time=ObservationTime,
                                    )

                                    if obspar.useGreytime:
                                        maskgrey = FulfillsRequirementGreyObservations(
                                            ObservationTime, visiGals2, obspar
                                        )
                                        finalGals2 = visiGals2[mask & maskgrey]
                                    if not obspar.useGreytime:
                                        finalGals2 = visiGals2[mask]
                                    # No round-2 candidate left: fall back to round 1
                                    visible = len(finalGals2) > 0
                                if visible:
                                    p_gal, p_gw, tGals_aux2, alreadysumipixarray2 = (
                                        ComputeProbPGALIntegrateFoV(
                                            prob,
                                            skymap.is_nested,
                                            ObservationTime,
                                            obspar.location,
                                            finalGals2,
                                            False,
                                            visiGals2,
                                            tGals_aux2,
                                            sum_dP_dV,
                                            alreadysumipixarray2,
                                            nside,
                                            minz,
                                            obspar,
                                            counter,
                                            nameEvent,
                                            dirName,
                                            obspar.doPlot,
                                        )
                                    )
                                    RAarray.append(
                                        float(
                                            "{:3.4f}".format(
                                                float(finalGals2["RAJ2000"][0])
                                            )
                                        )
                                    )
                                    DECarray.append(
                                        float(
                                            "{:3.4f}".format(
                                                float(finalGals2["DEJ2000"][0])
                                            )
                                        )
                                    )
                                    Round.append(2)
                                    P_GALarray.append(float(f"{p_gal:1.4f}"))
                                    P_GWarray.append(float(f"{p_gw:1.4f}"))
                                    ObservationTime = str(ObservationTime).split(".")[0]
                                    try:
                                        ObservationTime = datetime.datetime.strptime(
                                            ObservationTime, "%Y-%m-%d %H:%M:%S"
                                        )
                                    except Exception:  # noqa: BLE001
                                        ObservationTime = str(ObservationTime).split(
                                            "+"
                                        )[0]
                                        ObservationTime = datetime.datetime.strptime(
                                            ObservationTime, "%Y-%m-%d %H:%M:%S"
                                        )
                                    ObservationTimearray.append(ObservationTime)
                                    ObsName.append(obspar.obs_name)
                                    counter = counter + 1
                                    couter_per_obs[j] += 1
                                    Duration.append(obspar.duration)
                                    Fov_obs.append(obspar.FOV)
                                else:
                                    p_gal, p_gw, tGals_aux, alreadysumipixarray1 = (
                                        ComputeProbPGALIntegrateFoV(
                                            prob,
                                            skymap.is_nested,
                                            ObservationTime,
                                            obspar.location,
                                            finalGals,
                                            False,
                                            visiGals,
                                            tGals_aux,
                                            sum_dP_dV,
                                            alreadysumipixarray1,
                                            nside,
                                            minz,
                                            obspar,
                                            counter,
                                            nameEvent,
                                            dirName,
                                            obspar.doPlot,
                                        )
                                    )
                                    RAarray.append(
                                        float(
                                            "{:3.4f}".format(
                                                float(finalGals["RAJ2000"][0])
                                            )
                                        )
                                    )
                                    DECarray.append(
                                        float(
                                            "{:3.4f}".format(
                                                float(finalGals["DEJ2000"][0])
                                            )
                                        )
                                    )
                                    Round.append(1)
                                    P_GALarray.append(float(f"{p_gal:1.4f}"))
                                    P_GWarray.append(float(f"{p_gw:1.4f}"))
                                    ObservationTime = str(ObservationTime).split(".")[0]
                                    try:
                                        ObservationTime = datetime.datetime.strptime(
                                            ObservationTime, "%Y-%m-%d %H:%M:%S"
                                        )
                                    except Exception:  # noqa: BLE001
                                        ObservationTime = str(ObservationTime).split(
                                            "+"
                                        )[0]
                                        ObservationTime = datetime.datetime.strptime(
                                            ObservationTime, "%Y-%m-%d %H:%M:%S"
                                        )
                                    ObservationTimearray.append(ObservationTime)
                                    ObsName.append(obspar.obs_name)
                                    counter = counter + 1
                                    couter_per_obs[j] += 1
                                    Duration.append(obspar.duration)
                                    Fov_obs.append(obspar.FOV)

                            else:
                                # print("\n=================================")
                                # print("TARGET COORDINATES AND DETAILS...")
                                # print("=================================")
                                # print(finalGals['RAJ2000', 'DEJ2000', 'Bmag', 'Dist', 'Alt', 'dp_dV','dp_dV_FOV'][:1])
                                p_gal, p_gw, tGals_aux, alreadysumipixarray1 = (
                                    ComputeProbPGALIntegrateFoV(
                                        prob,
                                        skymap.is_nested,
                                        ObservationTime,
                                        obspar.location,
                                        finalGals,
                                        False,
                                        visiGals,
                                        tGals_aux,
                                        sum_dP_dV,
                                        alreadysumipixarray1,
                                        nside,
                                        minz,
                                        obspar,
                                        counter,
                                        nameEvent,
                                        dirName,
                                        obspar.doPlot,
                                    )
                                )
                                RAarray.append(
                                    float(
                                        "{:3.4f}".format(float(finalGals["RAJ2000"][0]))
                                    )
                                )
                                DECarray.append(
                                    float(
                                        "{:3.4f}".format(float(finalGals["DEJ2000"][0]))
                                    )
                                )
                                Round.append(1)
                                P_GALarray.append(float(f"{p_gal:1.4f}"))
                                P_GWarray.append(float(f"{p_gw:1.4f}"))
                                ObservationTime = str(ObservationTime).split(".")[0]
                                try:
                                    ObservationTime = datetime.datetime.strptime(
                                        ObservationTime, "%Y-%m-%d %H:%M:%S"
                                    )
                                except Exception:  # noqa: BLE001
                                    ObservationTime = str(ObservationTime).split("+")[0]
                                    ObservationTime = datetime.datetime.strptime(
                                        ObservationTime, "%Y-%m-%d %H:%M:%S"
                                    )
                                ObservationTimearray.append(ObservationTime)
                                ObsName.append(obspar.obs_name)
                                counter = counter + 1
                                couter_per_obs[j] += 1
                                Duration.append(obspar.duration)
                                Fov_obs.append(obspar.FOV)

                        else:
                            logger.info(
                                f"Condition NOT met at {ObservationTime}: dp/dV_FOV = {finalGals['dp_dV_FOV'][0]} is greater than {obspar.minProbcut}"
                            )

                if obspar.strategy == "targeted":
                    visible, altaz, tGals_aux = VisibleAtTime(
                        ObservationTime, tGals_aux, obspar
                    )
                    if visible:
                        # select galaxies within the slightly enlarged visibility window
                        visiMask = altaz.alt.value > 90.0 - (
                            obspar.maxZenith + obspar.FOV
                        )
                        visiGals = tGals_aux[visiMask]
                        mask, minz = FulfillsRequirement(
                            visiGals, obspar, UsePix=False, time=ObservationTime
                        )
                        if obspar.useGreytime:
                            maskgrey = FulfillsRequirementGreyObservations(
                                ObservationTime, visiGals, obspar
                            )
                            finalGals = visiGals[mask & maskgrey]
                        if not obspar.useGreytime:
                            finalGals = visiGals[mask]
                        # print('finalGals', finalGals,tGals['dp_dV'][:1]*obspar.minProbcut)
                        if not len(finalGals):
                            logger.info(
                                f"Condition not met at {ObservationTime}: no surviving galaxies."
                            )
                        elif (
                            finalGals["dp_dV"][0]
                            > tGals["dp_dV"][:1] * obspar.minProbcut
                        ):
                            logger.info(
                                f"Condition met at {ObservationTime}: dp/dV = {finalGals['dp_dV'][0]} is greater than {obspar.minProbcut}"
                            )
                            if (
                                (finalGals["dp_dV"][0] < (2 * obspar.minProbcut))
                                and (sum(P_GWarray) > 0.40)
                                and obspar.secondRound
                            ):
                                visible, altaz, tGals_aux2 = VisibleAtTime(
                                    ObservationTime, tGals_aux2, obspar
                                )
                                if visible:
                                    visiMask = altaz.alt.value > 90.0 - (
                                        obspar.maxZenith + obspar.FOV
                                    )
                                    visiGals2 = tGals_aux2[visiMask]
                                    mask, minz = FulfillsRequirement(
                                        visiGals2,
                                        obspar,
                                        UsePix=False,
                                        time=ObservationTime,
                                    )

                                    if obspar.useGreytime:
                                        maskgrey = FulfillsRequirementGreyObservations(
                                            ObservationTime, visiGals2, obspar
                                        )
                                        finalGals2 = visiGals2[mask & maskgrey]
                                    if not obspar.useGreytime:
                                        finalGals2 = visiGals2[mask]
                                    # No round-2 candidate left: fall back to round 1
                                    visible = len(finalGals2) > 0
                                if visible:
                                    p_gal, p_gw, tGals_aux2, alreadysumipixarray2 = (
                                        ComputeProbGalTargeted(
                                            prob,
                                            skymap.is_nested,
                                            ObservationTime,
                                            finalGals2,
                                            visiGals2,
                                            tGals_aux2,
                                            sum_dP_dV,
                                            alreadysumipixarray2,
                                            nside,
                                            minz,
                                            obspar,
                                            counter,
                                            dirName,
                                        )
                                    )

                                    RAarray.append(
                                        float(
                                            "{:3.4f}".format(
                                                float(finalGals2["RAJ2000"][0])
                                            )
                                        )
                                    )
                                    DECarray.append(
                                        float(
                                            "{:3.4f}".format(
                                                float(finalGals2["DEJ2000"][0])
                                            )
                                        )
                                    )
                                    Round.append(2)
                                    P_GALarray.append(float(f"{p_gal:1.4f}"))
                                    P_GWarray.append(float(f"{p_gw:1.4f}"))
                                    ObservationTimearray.append(
                                        ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                                    )
                                    ObsName.append(obspar.obs_name)
                                    counter = counter + 1
                                    couter_per_obs[j] += 1
                                    Duration.append(obspar.duration)
                                    Fov_obs.append(obspar.FOV)

                                else:
                                    p_gal, p_gw, tGals_aux, alreadysumipixarray1 = (
                                        ComputeProbGalTargeted(
                                            prob,
                                            skymap.is_nested,
                                            ObservationTime,
                                            finalGals,
                                            visiGals,
                                            tGals_aux,
                                            sum_dP_dV,
                                            alreadysumipixarray1,
                                            nside,
                                            minz,
                                            obspar,
                                            counter,
                                            dirName,
                                        )
                                    )
                                    RAarray.append(
                                        float(
                                            "{:3.4f}".format(
                                                float(finalGals["RAJ2000"][0])
                                            )
                                        )
                                    )
                                    DECarray.append(
                                        float(
                                            "{:3.4f}".format(
                                                float(finalGals["DEJ2000"][0])
                                            )
                                        )
                                    )
                                    Round.append(1)
                                    P_GALarray.append(float(f"{p_gal:1.4f}"))
                                    P_GWarray.append(float(f"{p_gw:1.4f}"))
                                    ObservationTimearray.append(
                                        ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                                    )
                                    ObsName.append(obspar.obs_name)
                                    counter = counter + 1
                                    couter_per_obs[j] += 1
                                    Duration.append(obspar.duration)
                                    Fov_obs.append(obspar.FOV)
                            else:
                                # print("We are in round 1")
                                p_gal, p_gw, tGals_aux, alreadysumipixarray1 = (
                                    ComputeProbGalTargeted(
                                        prob,
                                        skymap.is_nested,
                                        ObservationTime,
                                        finalGals,
                                        visiGals,
                                        tGals_aux,
                                        sum_dP_dV,
                                        alreadysumipixarray1,
                                        nside,
                                        minz,
                                        obspar,
                                        counter,
                                        dirName,
                                    )
                                )
                                RAarray.append(
                                    float(
                                        "{:3.4f}".format(float(finalGals["RAJ2000"][0]))
                                    )
                                )
                                DECarray.append(
                                    float(
                                        "{:3.4f}".format(float(finalGals["DEJ2000"][0]))
                                    )
                                )
                                Round.append(1)
                                P_GALarray.append(float(f"{p_gal:1.4f}"))
                                P_GWarray.append(float(f"{p_gw:1.4f}"))
                                ObservationTimearray.append(
                                    ObservationTime.strftime("%Y-%m-%d %H:%M:%S")
                                )
                                ObsName.append(obspar.obs_name)
                                counter = counter + 1
                                couter_per_obs[j] += 1
                                Duration.append(obspar.duration)
                                Fov_obs.append(obspar.FOV)

                        else:
                            logger.info(
                                f"Condition NOT met at {ObservationTime}: dp/dV = {finalGals['dp_dV'][0]} is greater than {obspar.minProbcut}"
                            )

                # HERE WE DETERMINE THE OBSERVATION DURATION ... FOR NOW WE USE 30 MINS FOR ALL
                NewActiveObsTime[j] = NewActiveObsTime[j] + datetime.timedelta(
                    minutes=obspar.duration
                )

                # HERE WE DETERMINE IF WE ARE STILL IN THE SAME NIGHT FOR THIS OBSERVATORY
                # if (NewActiveObsTime[j] > Tools.NextSunrise(NewActiveObsStart[j], NewActiveObs[j])) | (NewActiveObsStart[j] > Tools.NextMoonrise(obs_time, NewActiveObs[j])):
                if not obspar.useGreytime and not Tools.CheckWindow(
                    NewActiveObsTime[j], obspar
                ):
                    SameNight[j] = False
                if obspar.useGreytime and not Tools.CheckWindowGrey(
                    NewActiveObsTime[j], obspar
                ):
                    SameNight[j] = False
                obs_time_limit = obs_time + datetime.timedelta(hours=24)
                if obspar.sunDown > 10 and NewActiveObsTime[j] > obs_time_limit:
                    SameNight[j] = False

                NUMBER_OBS[j] += 1

            if SameNight[j]:
                TIME_MIN = NewActiveObsTime[j]
                TIME_MIN_ALL.append(TIME_MIN)
                TIME_MIN = np.min(TIME_MIN_ALL)
            else:
                TIME_MIN = TIME_MIN + datetime.timedelta(hours=12)

        i += 1

    SuggestedPointings = Table(
        [
            ObservationTimearray,
            RAarray,
            DECarray,
            P_GWarray,
            P_GALarray,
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
            "Pgal",
            "Round",
            "ObsName",
            "Duration",
            "FoV",
        ],
    )
    logger.info(f"The total probability PGal: {np.sum(P_GALarray)}")
    logger.info(f"The total probability PGW: {np.sum(P_GWarray)}")
    return SuggestedPointings, tGals0, obsparameters


def GetBestTiles2D(skymap, nameEvent, PointingFile, obsparameters, dirName):
    """
    Compute the best observation tiles based on a 2D method, considering galaxy probabilities and observatory constraints.
    """

    RAarray = []
    DECarray = []
    P_GWarray = []
    Occultedpixels = []
    obspar = obsparameters[0]

    radius = obspar.FOV
    HRnside, reducedNside = GetBestNSIDE(obspar.reducedNside, obspar.HRnside, radius)
    # Pixels covered by previous pointings and by the positions chosen here
    pixlist = CoveredPixels.for_nside(reducedNside)
    pixlistHR = CoveredPixels.for_nside(HRnside)

    # Retrieve maps
    prob = skymap.getMap("prob", reducedNside)
    highres = skymap.getMap("prob", HRnside)

    # Create table for 2D probability at percentageMOC containment
    rapix, decpix, _ = GetRegionPixReduced(
        prob, obspar.percentageMOC, reducedNside, skymap.scheme
    )
    radecs = co.SkyCoord(rapix, decpix, frame="icrs", unit=(u.deg, u.deg))
    # Pixels of the percentageMOC region, used to check whether a previously
    # observed pointing overlaps the region before subtracting it
    regionPix = skymap.getPixIdArea(obspar.percentageMOC, reducedNside)
    maxRuns = obspar.maxRuns

    doPlot = obspar.doPlot

    # Add observed pixels to pixlist
    if PointingFile is not None:
        pixlist, pixlistHR, sumPGW, doneObs = SubtractPointings2D(
            PointingFile,
            prob,
            skymap.is_nested,
            obspar,
            pixlist,
            pixlistHR,
            regionPix,
            nside=reducedNside,
            HRnside=HRnside,
        )

        if obspar.countPrevious:
            maxRuns = obspar.maxRuns - doneObs
        logger.info(
            "==========================================================================================="
        )
        logger.info(f"Total GW probability already covered: {sumPGW}")
        logger.info(
            f"Count Previous = {obspar.countPrevious}, Number of pointings already done: {doneObs}, "
            f"Max Runs was {obspar.maxRuns}, now is {maxRuns}"
        )
        logger.info(
            "==========================================================================================="
        )

    ipix = TransformRADecToPix(radecs, skymap.is_nested, reducedNside)
    newpix = ipix

    first_values = GetBestGridPos2D(
        prob,
        skymap.is_nested,
        highres,
        HRnside,
        reducedNside,
        newpix,
        radius,
        maxRuns,
        Occultedpixels,
        doPlot,
        dirName,
        obspar.numberSides,
        pixlistHR,
        obspar.minProbcut,
    )

    # ObsName = [obspar.name for j in range(len(first_values))]
    RAarray = [row["PIXRA"] for row in first_values]
    DECarray = [row["PIXDEC"] for row in first_values]
    P_GWarray = [row["PIXFOVPROB"] for row in first_values]

    SuggestedPointings = Table(
        [RAarray, DECarray, P_GWarray], names=["RA[deg]", "DEC[deg]", "PGW"]
    )

    return SuggestedPointings


def GetBestTiles3D(skymap, nameEvent, PointingFile, galFile, obsparameters, dirName):
    """
    Compute the best observation tiles based on a 3D method for space-based observatories, considering galaxy probabilities and satellite constraints.
    """

    RAarray = []
    DECarray = []
    ObsName = []
    Occultedpixels = []

    obspar = obsparameters[0]
    radius = obspar.FOV
    HRnside, reducedNside = GetBestNSIDE(obspar.reducedNside, obspar.HRnside, radius)
    # Pixels covered by previous pointings and by the positions chosen here
    pixlist = CoveredPixels.for_nside(reducedNside)
    pixlistHR = CoveredPixels.for_nside(HRnside)

    maxRuns = obspar.maxRuns

    # Retrieve maps
    prob = skymap.getMap("prob", reducedNside)

    # Create table for 2D probability at percentageMOC containment
    rapix, decpix, _ = GetRegionPixReduced(
        prob, obspar.percentageMOC, reducedNside, skymap.scheme
    )
    radecs = co.SkyCoord(rapix, decpix, frame="icrs", unit=(u.deg, u.deg))
    # Pixels of the percentageMOC region, used to check whether a previously
    # observed pointing overlaps the region before subtracting it
    regionPix = skymap.getPixIdArea(obspar.percentageMOC, reducedNside)
    maxRuns = obspar.maxRuns

    doPlot = obspar.doPlot

    # load galaxy catalogue
    if not obspar.mangrove:
        cat = LoadGalaxies(galFile)
    else:
        cat = LoadGalaxies_SteMgal(galFile)

    # correlate GW map with galaxy catalog, retrieve ordered list
    if not obspar.mangrove:
        cat = skymap.computeGalaxyProbability(cat)
        tGals0 = FilterGalaxies(cat, obspar.minimumProbCutForCatalogue)
        sum_dP_dV = cat["dp_dV"].sum()
    else:
        cat = skymap.computeGalaxyProbability(cat)
        tGals0 = FilterGalaxies(cat, obspar.minimumProbCutForCatalogue)
        tGals0 = MangroveGalaxiesProbabilities(tGals0)
        sum_dP_dV = cat["dp_dV"].sum()

    # Add observed pixels to pixlist
    if PointingFile is not None:
        pixlist, pixlistHR, sumPGW, doneObs = SubtractPointings2D(
            PointingFile,
            prob,
            skymap.is_nested,
            obspar,
            pixlist,
            pixlistHR,
            regionPix,
            nside=reducedNside,
            HRnside=HRnside,
        )

        if obspar.countPrevious:
            maxRuns = obspar.maxRuns - doneObs
        logger.info(
            "==========================================================================================="
        )
        logger.info(f"Total GW probability already covered: {sumPGW}")
        logger.info(
            f"Count Previous = {obspar.countPrevious}, Number of pointings already done: {doneObs}, "
            f"Max Runs was {obspar.maxRuns}, now is {maxRuns}"
        )
        logger.info(
            "==========================================================================================="
        )

    ipix = TransformRADecToPix(radecs, skymap.is_nested, reducedNside)
    newpix = ipix

    # CONVERTING newpix to angles on the coordinate grid
    pixradec = TransformPixToRaDec(newpix, skymap.is_nested, reducedNside)

    first_values = GetBestGridPos3D(
        prob,
        skymap.is_nested,
        tGals0,
        pixradec,
        newpix,
        radius,
        sum_dP_dV,
        HRnside,
        obspar.numberSides,
        maxRuns,
        doPlot,
        dirName,
        reducedNside,
        Occultedpixels,
        obspar.minProbcut,
    )

    ObsName = [obspar.obs_name for j in range(len(first_values))]
    RAarray = [row["PIXRA"] for row in first_values]
    DECarray = [row["PIXDEC"] for row in first_values]
    P_Galarray = [row["PIXFOVPROB"] for row in first_values]

    SuggestedPointings = Table(
        [ObsName, RAarray, DECarray, P_Galarray],
        names=["ObsName", "RA[deg]", "DEC[deg]", "PGal"],
    )
    return SuggestedPointings


def PGWinFoV_Space_NObs(
    skymap, nameEvent, ObservationTime0, PointingFile, obsparameters, dirName
):
    """
    Compute an observation schedule for space-based observatories using a 3D method.

    It calculates optimal observation times considering the galaxy catalog, GW probability map, and satellite constraints.
    The function returns suggested pointings along with satellite visibility times and SAA status.
    """

    RAarray = []
    DECarray = []
    P_GWarray = []
    ObsName = []
    Occultedpixels = []

    obspar = obsparameters[0]
    radius = obspar.FOV
    HRnside, reducedNside = GetBestNSIDE(obspar.reducedNside, obspar.HRnside, radius)
    # Pixels covered by previous pointings and by the positions chosen here
    pixlist = CoveredPixels.for_nside(reducedNside)
    pixlistHR = CoveredPixels.for_nside(HRnside)
    #################################################################################################################################################

    # Retrieve maps
    prob = skymap.getMap("prob", reducedNside)
    highres = skymap.getMap("prob", HRnside)

    # Create table for 2D probability at percentageMOC containment
    rapix, decpix, _ = GetRegionPixReduced(
        prob, obspar.percentageMOC, reducedNside, skymap.scheme
    )
    radecs = co.SkyCoord(rapix, decpix, frame="icrs", unit=(u.deg, u.deg))
    # Pixels of the percentageMOC region, used to check whether a previously
    # observed pointing overlaps the region before subtracting it
    regionPix = skymap.getPixIdArea(obspar.percentageMOC, reducedNside)
    maxRuns = obspar.maxRuns

    doPlot = obspar.doPlot

    # Add observed pixels to pixlist
    if PointingFile is not None:
        pixlist, pixlistHR, sumPGW, doneObs = SubtractPointings2D(
            PointingFile,
            prob,
            skymap.is_nested,
            obspar,
            pixlist,
            pixlistHR,
            regionPix,
            nside=reducedNside,
            HRnside=HRnside,
        )

        if obspar.countPrevious:
            maxRuns = obspar.maxRuns - doneObs
        logger.info(
            "==========================================================================================="
        )
        logger.info(f"Total GW probability already covered: {sumPGW}")
        logger.info(
            f"Count Previous = {obspar.countPrevious}, Number of pointings already done: {doneObs}, "
            f"Max Runs was {obspar.maxRuns}, now is {maxRuns}"
        )
        logger.info(
            "==========================================================================================="
        )

    ipix = TransformRADecToPix(radecs, skymap.is_nested, reducedNside)
    newpix = ipix

    first_values1 = GetBestGridPos2D(
        prob,
        skymap.is_nested,
        highres,
        HRnside,
        reducedNside,
        newpix,
        radius,
        maxRuns,
        Occultedpixels,
        doPlot,
        dirName,
        obspar.numberSides,
        pixlistHR,
        obspar.minProbcut,
    )

    # FOR SPACE ########################################################
    # Computing the satellite name
    SatelliteName = GetSatelliteName(obspar.obs_name, obspar.stationsurl)

    saa = np.empty(obspar.maxRuns + 1, dtype=bool)
    SatTimes = np.empty(obspar.maxRuns + 1, dtype=bool)

    # Iterate through time steps within the specified duration -> to be modified
    current_time = ObservationTime0
    start_time = ObservationTime0
    step = _space_time_step(obspar)

    duration = obspar.duration

    SatTimes, saa = SAA_Times(
        duration,
        start_time,
        current_time,
        SatelliteName,
        saa,
        SatTimes,
        step,
        doPlot,
        dirName,
        obspar.datasetDir,
        obspar.SAAThreshold,
        getattr(obspar, "igrfcoeffs", None),
    )

    i = 0
    current_time = ObservationTime0
    start_time = ObservationTime0
    AvailablePixPerTime = []
    TestTime = []
    RadecsVsTimes = []
    matching_tables = []
    ProbaTime = []
    while current_time <= start_time + datetime.timedelta(minutes=duration):
        # Need to get a list of highest pixels
        SatelliteTime = GetSatelliteTime(SatelliteName, current_time)
        satellitePosition, satelliteLocation = GetSatellitePositions(
            SatelliteName, SatelliteTime
        )
        _ObsBool, _yprob, pixlistRROcc = OccultationCut(
            prob,
            skymap.is_nested,
            reducedNside,
            current_time,
            obspar,
            satellitePosition,
            satelliteLocation,
        )

        # Let's get the list of pixels available at each iteration
        firstvalue1 = first_values1

        matching_rows1 = FindMatchingCoords(
            1, firstvalue1, pixlistRROcc, skymap.is_nested, reducedNside
        )
        matching_tables.append(matching_rows1)

        radectime = co.SkyCoord(
            ra=matching_rows1["PIXRA"] * u.deg, dec=matching_rows1["PIXDEC"] * u.deg
        )
        pix_idx = TransformRADecToPix(radectime, skymap.is_nested, reducedNside)
        pix_proba = matching_rows1["PIXFOVPROB"]

        RadecsVsTimes.append(radectime)
        AvailablePixPerTime.append(pix_idx)
        TestTime.append(current_time)
        ProbaTime.append(pix_proba)

        # List of all cculted pixels
        Occultedpixels.append(pixlistRROcc)
        current_time += step
        i += 1

    # WE CAN GET THE LIST OF PIXELS AVAILABLE AT ALL TIMES
    Occultedpixels = _flatten_pixel_lists(Occultedpixels)
    OldPix = ipix
    searchpix = np.isin(OldPix, np.asarray(Occultedpixels, dtype=np.int64), invert=True)
    newpix = OldPix[searchpix]

    # Find common pixels
    first_values = FindMatchingPixList(newpix, first_values1)

    ObsName = [obspar.obs_name for j in range(len(first_values))]
    RAarray = [row["PIXRA"] for row in first_values]
    DECarray = [row["PIXDEC"] for row in first_values]
    P_GWarray = [row["PIXFOVPROB"] for row in first_values]

    SuggestedPointings = Table(
        [ObsName, RAarray, DECarray, P_GWarray],
        names=["ObsName", "RA[deg]", "DEC[deg]", "PGW"],
    )

    result = {
        "SatTimes": SatTimes,
        "saa": saa,
        "first_values1": first_values1,
        "first_values": first_values,
        "TestTime": TestTime,
        "AvailablePixPerTime": AvailablePixPerTime,
        "ProbaTime": ProbaTime,
        "Occultedpixels": Occultedpixels,
        # NSIDE of the pixels above; differs from obspar.reducedNside when
        # that one is left to GetBestNSIDE
        "reducedNside": reducedNside,
    }

    return SuggestedPointings, result


def PGalinFoV_Space_NObs(
    skymap, nameEvent, ObservationTime0, PointingFile, galFile, obsparameters, dirName
):
    """
    Compute an observation schedule for space-based observatories using a 3D method.

    Called by :func:`tilepy.include.observationschedule.GetSchedule`, this function generates a schedule of pointings for each observatory,
    considering the field of view (FoV), galaxy catalog, and satellite position with occultation constraints.

    Parameters
    ----------
    skymap : SkyMap
        The object storing sky maps.
    nameEvent : str
        The name of the event.
    ObservationTime0 : datetime
        The desired start time for scheduling to begin.
    PointingFile : str, optional
        Path to the text file containing the pointings that have already been performed.
    galFile : str
        Path to the galaxy catalog file.
    obsparameters : list of ObservationParameters
        A list of sets of parameters for each observatory needed to launch the tiling scheduler.
    dirName : str
        Path to the output directory where the schedules and plots will be saved.

    Returns
    -------
    SuggestedPointings : astropy.table.Table
        Table of suggested pointings with their RA, DEC, and galaxy probability.
    SatTimes : numpy.ndarray
        Array of satellite observation times.
    saa : numpy.ndarray
        Array indicating the satellite's South Atlantic Anomaly (SAA) status at each time step.

    """

    RAarray = []
    DECarray = []
    ObsName = []
    Occultedpixels = []

    obspar = obsparameters[0]
    radius = obspar.FOV
    HRnside, reducedNside = GetBestNSIDE(obspar.reducedNside, obspar.HRnside, radius)
    # Pixels covered by previous pointings and by the positions chosen here
    pixlist = CoveredPixels.for_nside(reducedNside)
    pixlistHR = CoveredPixels.for_nside(HRnside)
    #################################################################################################################################################

    # Retrieve maps
    prob = skymap.getMap("prob", reducedNside)

    # Create table for 2D probability at percentageMOC containment
    rapix, decpix, _ = GetRegionPixReduced(
        prob, obspar.percentageMOC, reducedNside, skymap.scheme
    )
    radecs = co.SkyCoord(rapix, decpix, frame="icrs", unit=(u.deg, u.deg))
    # Pixels of the percentageMOC region, used to check whether a previously
    # observed pointing overlaps the region before subtracting it
    regionPix = skymap.getPixIdArea(obspar.percentageMOC, reducedNside)
    maxRuns = obspar.maxRuns

    doPlot = obspar.doPlot

    # load galaxy catalogue
    if not obspar.mangrove:
        cat = LoadGalaxies(galFile)
    else:
        cat = LoadGalaxies_SteMgal(galFile)

    # correlate GW map with galaxy catalog, retrieve ordered list
    if not obspar.mangrove:
        cat = skymap.computeGalaxyProbability(cat)
        tGals0 = FilterGalaxies(cat, obspar.minimumProbCutForCatalogue)
        sum_dP_dV = cat["dp_dV"].sum()
    else:
        cat = skymap.computeGalaxyProbability(cat)
        tGals0 = FilterGalaxies(cat, obspar.minimumProbCutForCatalogue)
        tGals0 = MangroveGalaxiesProbabilities(tGals0)
        sum_dP_dV = cat["dp_dV"].sum()

    # Add observed pixels to pixlist
    if PointingFile is not None:
        pixlist, pixlistHR, sumPGW, doneObs = SubtractPointings2D(
            PointingFile,
            prob,
            skymap.is_nested,
            obspar,
            pixlist,
            pixlistHR,
            regionPix,
            nside=reducedNside,
            HRnside=HRnside,
        )

        if obspar.countPrevious:
            maxRuns = obspar.maxRuns - doneObs
        logger.info(
            "==========================================================================================="
        )
        logger.info(f"Total GW probability already covered: {sumPGW}")
        logger.info(
            f"Count Previous = {obspar.countPrevious}, Number of pointings already done: {doneObs}, "
            f"Max Runs was {obspar.maxRuns}, now is {maxRuns}"
        )
        logger.info(
            "==========================================================================================="
        )

    ipix = TransformRADecToPix(radecs, skymap.is_nested, reducedNside)
    newpix = ipix
    pixradec = radecs

    first_values1 = GetBestGridPos3D(
        prob,
        skymap.is_nested,
        tGals0,
        pixradec,
        newpix,
        radius,
        sum_dP_dV,
        HRnside,
        obspar.numberSides,
        maxRuns,
        doPlot,
        dirName,
        reducedNside,
        Occultedpixels,
        obspar.minProbcut,
    )

    # FOR SPACE ######################################################
    # Computing the satellite name
    SatelliteName = GetSatelliteName(obspar.obs_name, obspar.stationsurl)

    saa = np.empty(obspar.maxRuns + 1, dtype=bool)
    SatTimes = np.empty(obspar.maxRuns + 1, dtype=bool)

    # Iterate through time steps within the specified duration
    current_time = ObservationTime0
    start_time = ObservationTime0
    step = _space_time_step(obspar)

    duration = obspar.duration

    SatTimes, saa = SAA_Times(
        duration,
        start_time,
        current_time,
        SatelliteName,
        saa,
        SatTimes,
        step,
        doPlot,
        dirName,
        obspar.datasetDir,
        obspar.SAAThreshold,
        getattr(obspar, "igrfcoeffs", None),
    )

    i = 0
    current_time = ObservationTime0
    start_time = ObservationTime0
    AvailablePixPerTime = []
    TestTime = []
    RadecsVsTimes = []
    matching_tables = []
    ProbaTime = []
    while current_time <= start_time + datetime.timedelta(minutes=duration):
        # Need to get a list of highest pixels
        SatelliteTime = GetSatelliteTime(SatelliteName, current_time)
        satellitePosition, satelliteLocation = GetSatellitePositions(
            SatelliteName, SatelliteTime
        )
        _ObsBool, _yprob, pixlistRROcc = OccultationCut(
            prob,
            skymap.is_nested,
            reducedNside,
            current_time,
            obspar,
            satellitePosition,
            satelliteLocation,
        )

        # Let's get the list of pixels available at each iteration
        firstvalue1 = first_values1

        matching_rows1 = FindMatchingCoords(
            1, firstvalue1, pixlistRROcc, skymap.is_nested, reducedNside
        )
        matching_tables.append(matching_rows1)

        radectime = co.SkyCoord(
            ra=matching_rows1["PIXRA"] * u.deg, dec=matching_rows1["PIXDEC"] * u.deg
        )
        theta = np.radians(90.0 - matching_rows1["PIXDEC"])
        phi = np.radians(matching_rows1["PIXRA"])  # phi = longitude
        pix_idx = hp.ang2pix(reducedNside, theta, phi, nest=skymap.is_nested)

        pix_proba = matching_rows1["PIXFOVPROB"]

        RadecsVsTimes.append(radectime)
        AvailablePixPerTime.append(pix_idx)
        TestTime.append(current_time)
        ProbaTime.append(pix_proba)

        # List of all cculted pixels
        Occultedpixels.append(pixlistRROcc)
        current_time += step
        i += 1

    # WE CAN GET THE LIST OF PIXELS AVAILABLE AT ALL TIMES --> here we are getting them for all the percentageMOC region... we can only get then for first value if we want
    Occultedpixels = _flatten_pixel_lists(Occultedpixels)
    OldPix = ipix
    searchpix = np.isin(OldPix, np.asarray(Occultedpixels, dtype=np.int64), invert=True)
    newpix = OldPix[searchpix]

    # CONVERTING newpix to angles on the coordinate grid
    pixradec = TransformPixToRaDec(newpix, skymap.is_nested, reducedNside)

    # Finding the common radec between visible pixels and the grid
    first_values_coords = co.SkyCoord(
        ra=first_values1["PIXRA"], dec=first_values1["PIXDEC"], unit="deg"
    )

    # Grid positions within the tolerance of a visible pixel, in the order of
    # the pixels (adjust tolerance as needed)
    matches, _ = pairs_closer_than(
        first_values_coords.ra.deg,
        first_values_coords.dec.deg,
        pixradec.ra.deg,
        pixradec.dec.deg,
        1e-2,
    )

    if len(matches) > 0:
        first_values = first_values1[matches]
    else:
        logger.info("No coordinates matched within the tolerance.")
        first_values = Table(names=first_values1.colnames)

    # FOR TARGETED HERE TRY TO FIND OUT WHICH GALAXIES ARE IN THE VISIBLE PART. Then choose the highest 10 between nthem

    ObsName = [obspar.obs_name for j in range(len(first_values))]
    RAarray = [row["PIXRA"] for row in first_values]
    DECarray = [row["PIXDEC"] for row in first_values]
    P_Galarray = [row["PIXFOVPROB"] for row in first_values]

    SuggestedPointings = Table(
        [ObsName, RAarray, DECarray, P_Galarray],
        names=["ObsName", "RA[deg]", "DEC[deg]", "PGal"],
    )

    result = {
        "SatTimes": SatTimes,
        "saa": saa,
        "first_values1": first_values1,
        "first_values": first_values,
        "TestTime": TestTime,
        "AvailablePixPerTime": AvailablePixPerTime,
        "ProbaTime": ProbaTime,
        "Occultedpixels": Occultedpixels,
        # NSIDE of the pixels above; differs from obspar.reducedNside when
        # that one is left to GetBestNSIDE
        "reducedNside": reducedNside,
    }

    return SuggestedPointings, result
