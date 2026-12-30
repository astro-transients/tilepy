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
#                            Classes and tools for campaign definition                           #
##################################################################################################

#####################################################################
# Packages
from configparser import ConfigParser
from pathlib import Path

from astropy import units as u
from astropy.coordinates import EarthLocation

from .UserConstraints import LoadUserConstraints

__all__ = ["ObservationParameters", "check_durations", "set_gaussian_source"]

# Resolution of the times of the ranking files and of the exposure lengths
TIME_RESOLUTIONS = ("minutes", "seconds")


def check_durations(obspar, space=None):
    """
    Check the exposure lengths of an observatory before it is scheduled.

    An observatory on the ground needs a positive ``duration`` and a positive
    ``minDuration``: the second one decides when the night starts (it must be
    dark for that long) and how short an exposure cut by a veto window or by
    the end of the night may be, so that zero would schedule exposures of no
    length. A satellite needs a positive ``duration``; without ``minDuration``
    its exposures are never shortened. A grid has no times and is not checked.

    Parameters
    ----------
    obspar : ObservationParameters
        The observatory.
    space : bool, optional
        Apply the rule of a satellite whatever ``obspar.base`` is (the
        schedulers of the satellites do).

    Raises
    ------
    ValueError
        If a length is missing, zero, negative or not a number.
    """
    base = "space" if space else getattr(obspar, "base", None)
    if base == "grid":
        return
    name = getattr(obspar, "obs_name", None) or "the observatory"
    duration = getattr(obspar, "duration", None)
    minimum = getattr(obspar, "minDuration", None)
    if duration is None or not duration > 0:
        raise ValueError(
            f"'duration' of {name} must be a positive number of minutes, "
            f"got {duration!r}. Set it in the [operations] section."
        )
    if base == "space":
        if minimum is not None and minimum < 0:
            raise ValueError(
                f"'minDuration' of {name} must be a positive number of minutes, "
                f"got {minimum!r}. Leave it out to require complete exposures."
            )
        return
    if minimum is None or not minimum > 0:
        raise ValueError(
            f"'minDuration' of {name} must be a positive number of minutes, "
            f"got {minimum!r}. It is the shortest exposure worth taking; set it "
            "in the [operations] section."
        )


def set_gaussian_source(obspar, ra, dec, sigma, name="gaussian_event"):
    """
    Configure an ObservationParameters instance to use a simulated Gaussian probability map.

    Parameters
    ----------
    obspar : ObservationParameters
        The instance to configure.
    ra : float
        Right Ascension of the source in degrees.
    dec : float
        Declination of the source in degrees.
    sigma : float
        Standard deviation (1-sigma) of the Gaussian in degrees.
    name : str, optional
        Event name to assign if not already set (default is "gaussian_event").

    Returns
    -------
    None
        This function modifies `obspar` in place and returns nothing.

    Example
    -------
    >>> obspar = ObservationParameters()
    >>> set_gaussian_source(obspar, ra=180.0, dec=30.0, sigma=2.5)
    >>> print(obspar.mode)
    gaussian

    """

    obspar.raSource = ra
    obspar.decSource = dec
    obspar.sigmaSource = sigma
    obspar.mode = "gaussian"
    if not hasattr(obspar, "event_name") or obspar.event_name is None:
        obspar.event_name = name


class ObservationParameters:
    """
    Stores all the configuration parameters from the .ini file

    This class collects observatory, scheduling, and event parameters used for observation planning.
    Attributes are typically loaded via the `from_configfile()` method.

    See source code for the complete list of available attributes.
    """

    # Observatory

    def __init__(
        self,
        obs_name=None,
        event_name=None,
        lat=0,
        lon=0,
        height=0,
        wobbleOffset=0,
        sunDown=None,
        moonDown=None,
        EarthDown=None,
        moonGrey=None,
        moonPhase=None,
        minMoonSourceSeparation=None,
        maxMoonSourceSeparation=None,
        SAAThreshold=0,
        maxZenith=None,
        FOV=None,
        maxRuns=None,
        maxNights=None,
        duration=None,
        minDuration=None,
        useGreytime=None,
        minSlewing=0,
        locCut=None,
        minimumProbCutForCatalogue=None,
        minProbcut=None,
        distCut=None,
        doPlot=False,
        secondRound=None,
        zenithWeighting=None,
        percentageMOC=None,
        reducedNside=None,
        HRnside=None,
        mangrove=None,
        skymap=None,
        mode=None,
        obsTime=None,
        datasetDir=None,
        galcatName=None,
        outDir=None,
        pointingsFile=None,
        countPrevious=False,
        MO=False,
        algorithm=None,
        strategy=None,
        doRank=False,
        downloadMaxRetry=0,
        downloadWaitPeriodRetry=20,
        shape=None,
        numberSides=None,
        igrfcoeffs=None,
        FoVRotation=None,
        alphaR=None,
        betaR=None,
        vetoWindowsFile=None,
        countSubtractedPointingsOutside=False,
        userConstraints=None,
        base=None,
        stationsurl=None,
        nside=None,
        timeResolution="minutes",
    ):
        self.obs_name = obs_name
        self.event_name = event_name
        self.lat = lat
        self.lon = lon
        self.height = height
        self.location = EarthLocation(lat=self.lat, lon=self.lon, height=self.height)
        # "space", "grid" or None (ground-based observatory)
        self.base = base
        # Location of the TLE file of a space observatory
        self.stationsurl = stationsurl
        self.wobbleOffset = wobbleOffset * u.deg

        # Visibility
        self.sunDown = sunDown
        self.moonDown = moonDown
        self.EarthDown = EarthDown
        self.moonGrey = moonGrey
        self.moonPhase = moonPhase
        self.minMoonSourceSeparation = minMoonSourceSeparation
        self.maxMoonSourceSeparation = maxMoonSourceSeparation
        self.SAAThreshold = SAAThreshold
        self.igrfcoeffs = igrfcoeffs

        # Operations
        self.maxZenith = maxZenith
        self.FOV = FOV
        self.FoVRotation = FoVRotation
        self.maxRuns = maxRuns
        self.maxNights = maxNights
        self.duration = duration
        self.minDuration = minDuration
        self.useGreytime = useGreytime
        self.minSlewing = minSlewing
        self.shape = shape
        self.numberSides = numberSides

        # Tiling
        self.locCut = locCut
        self.minimumProbCutForCatalogue = minimumProbCutForCatalogue
        self.minProbcut = minProbcut
        self.distCut = distCut
        self.doPlot = doPlot
        self.secondRound = secondRound
        self.zenithWeighting = zenithWeighting
        self.percentageMOC = percentageMOC
        self.reducedNside = reducedNside
        self.HRnside = HRnside
        self.mangrove = mangrove
        self.algorithm = algorithm
        self.strategy = strategy
        self.doRank = doRank
        self.countPrevious = countPrevious
        self.alphaR = alphaR
        self.betaR = betaR

        # Parsed args
        self.skymap = skymap
        self.obsTime = obsTime
        self.datasetDir = datasetDir
        self.galcatName = galcatName
        self.outDir = outDir
        self.pointingsFile = pointingsFile

        # Download arguments
        self.downloadMaxRetry = downloadMaxRetry
        self.downloadWaitPeriodRetry = downloadWaitPeriodRetry

        # "minutes" or "seconds": see README, [general] section
        self.timeResolution = self._time_resolution(timeResolution)

        # Characteristics of the event
        self.MO = MO

        self.mode = mode or None

        # Source localization parameters (used in "gaussian" mode)
        self.raSource = None
        self.decSource = None
        self.sigmaSource = None
        # NSIDE of the map built in "gaussian" and "locprob" modes
        self.nside = nside

        self.vetoWindowsFile = vetoWindowsFile
        self.countSubtractedPointingsOutside = countSubtractedPointingsOutside

        # Optional user-defined observability constraints (see UserConstraints)
        if userConstraints is None:
            userConstraints = []
        elif not isinstance(userConstraints, (list, tuple)):
            userConstraints = [userConstraints]
        self.userConstraints = list(userConstraints)

    def __str__(self):
        userConstraints = getattr(self, "userConstraints", None)
        return "\n".join(
            [
                "============== Observation Parameters ======================",
                f"Observatory Name: {self.obs_name}",
                f"Event Name: {self.event_name}",
                f"obsTime: {self.obsTime}",
                "---------------------- Strategy ----------------------",
                f"Algorithm = {self.algorithm}, Strategy = {self.strategy},  Mangrove = {self.mangrove}",
                f"Do Plot = {self.doPlot}, Do Rank = {self.doRank}",
                f"Count Previous = {self.countPrevious}, Subtract Pointings Outside the current {self.percentageMOC} MOC region = {self.countSubtractedPointingsOutside}",
                f"Second Round = {self.secondRound}, Use Grey Time= {self.useGreytime}",
                "--------------------- Observatory ---------------------",
                f"Observatory Location: {self.lat}, {self.lon}, {self.height}",
                f"Wobble Offset: {self.wobbleOffset}",
                f"FOV: {self.FOV}, Duration: {self.duration}, Min Duration: {self.minDuration}, Min Slewing: {self.minSlewing}",
                f"Max Runs: {self.maxRuns}, Max Nights: {self.maxNights}",
                f"Visibility: {self.sunDown}, {self.moonDown}, {self.moonGrey}, {self.moonPhase}, {self.EarthDown}",
                f"Min Moon Source Separation: {self.minMoonSourceSeparation}",
                f"Max Moon Source Separation: {self.maxMoonSourceSeparation}",
                f"Geomagnetic Threshold for SAA: {self.SAAThreshold}",
                f"Max Zenith: {self.maxZenith:.1f}, Zenith Weighting: {self.zenithWeighting}",
                *(
                    [f"User constraints: {len(userConstraints)}"]
                    if userConstraints
                    else []
                ),
                f"FoV number of sides: {self.numberSides}, ",
                f"FoV rotation: {self.FoVRotation},",
                f"Priority for FoV proximity and Probability: {self.alphaR}, Zenith Weighting: {self.betaR}",
                "--------------------- Skymap considerations ----------------",
                f"Skymap: {self.skymap}",
                f"Cuts: MinProbcut {self.minProbcut}, Dist Cut: {self.distCut}, Minimum Prob Cut for Catalogue: {self.minimumProbCutForCatalogue}",
                f"Percentage MOC: {self.percentageMOC}",
                f"NSIDE: HR = {self.HRnside}, reduced = {self.reducedNside}",
                "--------------------- Directories and files ----------------",
                f"DatasetDir: {self.datasetDir}",
                f"Galaxy Catalog Name: {self.galcatName}",
                f"Geomagnetic Coefficient Data Name: {self.igrfcoeffs}",
                f"Output Directory: {self.outDir}",
                f"Pointings File: {self.pointingsFile}",
                "============================================================",
            ]
        )

    def add_parsed_args(
        self,
        skymap,
        obsTime,
        datasetDir,
        galcatName,
        outDir,
        pointingsFile,
        igrfcoeffs=None,
        eventName=None,
        mode="healpix",
        ra=None,
        dec=None,
        sigma=None,
        nside=None,
        vetoWindowsFile=None,
    ):
        """Update instance attributes from parsed command-line arguments."""

        # Parsed args in command line
        self.skymap = skymap
        self.obsTime = obsTime
        self.datasetDir = datasetDir
        self.galcatName = galcatName
        self.igrfcoeffs = igrfcoeffs
        self.outDir = outDir
        self.pointingsFile = pointingsFile
        self.event_name = self.event_name if eventName is None else eventName
        self.mode = mode
        self.raSource = ra
        self.decSource = dec
        self.sigmaSource = sigma
        self.nside = nside
        self.vetoWindowsFile = vetoWindowsFile

    @staticmethod
    def _time_resolution(value):
        resolution = str(value).strip().lower()
        if resolution not in TIME_RESOLUTIONS:
            raise ValueError(
                f"timeResolution must be 'minutes' or 'seconds', got {value!r}"
            )
        return resolution

    def from_configfile(self, filepath):
        """
        Update instance attributes from a configuration (.ini) file.

        Options that are not in the file keep the fallback values used below;
        optional text options (``name``, ``base``, ``stationsurl``, ``shape``,
        ``algorithm``, ``strategy``) are ``None`` when absent.

        Raises
        ------
        FileNotFoundError
            If the file does not exist or cannot be read.
        ValueError
            If ``duration`` or ``minDuration`` is given and is not a positive
            number of minutes, or ``timeResolution`` is neither ``minutes``
            nor ``seconds``.

        """
        ##################
        cfg = filepath
        parser = ConfigParser()
        if not parser.read(cfg):
            raise FileNotFoundError(f"Configuration file {cfg} not found.")
        section = "observatory"
        self.obs_name = parser.get(section, "name", fallback=None)
        self.lat = float(parser.get(section, "lat", fallback=0)) * u.deg
        self.lon = float(parser.get(section, "lon", fallback=0)) * u.deg
        self.height = float(parser.get(section, "height", fallback=0)) * u.m
        self.location = EarthLocation(lat=self.lat, lon=self.lon, height=self.height)
        self.base = parser.get(section, "base", fallback=None)
        self.stationsurl = parser.get(section, "stationsurl", fallback=None)
        self.wobbleOffset = (
            float(parser.get(section, "wobbleoffset", fallback=0)) * u.deg
        )

        section = "visibility"
        # Angles and thresholds are floats: int() used to reject e.g. "-18.5"
        self.sunDown = float(parser.get(section, "sundown", fallback=0))
        self.moonDown = float(parser.get(section, "moondown", fallback=0))
        self.EarthDown = float(parser.get(section, "earthdown", fallback=0))
        # Altitude in degrees
        self.moonGrey = float(parser.get(section, "moongrey", fallback=0))
        # Phase in %
        self.moonPhase = float(parser.get(section, "moonphase", fallback=0))
        self.minMoonSourceSeparation = float(
            parser.get(section, "minmoonsourceseparation", fallback=0)
        )  # Separation in degrees
        # Max separation in degrees; without it there is no upper limit
        self.maxMoonSourceSeparation = float(
            parser.get(section, "maxmoonsourceseparation", fallback=360)
        )
        self.SAAThreshold = float(parser.get(section, "SAAThreshold", fallback=0))
        # Optional: only set when present, constraints set in python are kept
        if parser.has_option(section, "userConstraints"):
            self.userConstraints = LoadUserConstraints(
                parser.get(section, "userConstraints", raw=True),
                baseDir=Path(filepath).resolve().parent,
            )

        section = "operations"
        self.maxZenith = float(parser.get(section, "maxzenith", fallback=0))
        self.FOV = float(parser.get(section, "fov", fallback=0))
        self.maxRuns = int(parser.get(section, "maxRuns", fallback=0))
        self.maxNights = int(parser.get(section, "maxNights", fallback=0))
        self.duration = float(parser.get(section, "duration", fallback=0))
        self.minDuration = float(parser.get(section, "minduration", fallback=0))
        if self.base != "grid":
            # A value that is given must be usable. One that is missing is
            # reported by check_durations when a schedule is asked for: a
            # file can be read for other purposes without these options.
            for option, value in (
                ("duration", self.duration),
                ("minDuration", self.minDuration),
            ):
                if parser.has_option(section, option) and not value > 0:
                    raise ValueError(
                        f"'{option}' in {cfg} must be a positive number of "
                        f"minutes, got {parser.get(section, option)!r}."
                    )
        self.useGreytime = parser.getboolean(section, "useGreytime", fallback=0)
        self.minSlewing = float(parser.get(section, "minSlewing", fallback=0))
        self.shape = parser.get(section, "shape", fallback=None)
        self.numberSides = int(parser.get(section, "numberSides", fallback=0))
        self.FoVRotation = float(parser.get(section, "FoVRotation", fallback=0))

        section = "tiling"
        self.locCut = float(parser.get(section, "locCut", fallback=99999))
        self.minimumProbCutForCatalogue = float(
            parser.get(section, "minimumprobcutforcatalogue", fallback=0)
        )
        self.minProbcut = float(parser.get(section, "minProbcut", fallback=0))
        self.distCut = float(parser.get(section, "distcut", fallback=0))
        self.doPlot = parser.getboolean(section, "doPlot", fallback=None)
        self.secondRound = parser.getboolean(section, "secondRound", fallback=None)
        self.zenithWeighting = float(parser.get(section, "zenithWeighting", fallback=0))
        self.percentageMOC = float(parser.get(section, "percentageMOC", fallback=0.90))
        try:
            self.reducedNside = int(parser.get(section, "reducedNside", fallback=0))
        except ValueError:
            self.reducedNside = parser.getboolean(
                section, "reducedNside", fallback=None
            )

        try:
            self.HRnside = int(parser.get(section, "hrnside", fallback=0))
        except ValueError:
            self.HRnside = parser.getboolean(section, "hrnside", fallback=None)
        self.mangrove = parser.getboolean(section, "mangrove", fallback=None)
        self.algorithm = parser.get(section, "algorithm", fallback=None)
        self.strategy = parser.get(section, "strategy", fallback=None)
        self.doRank = parser.getboolean(section, "doRank", fallback=None)
        self.countPrevious = parser.getboolean(section, "countPrevious", fallback=False)
        self.countSubtractedPointingsOutside = parser.getboolean(
            section, "countSubtractedPointingsOutside", fallback=False
        )
        self.alphaR = float(parser.get(section, "alphaR", fallback=0))
        self.betaR = float(parser.get(section, "betaR", fallback=0))

        section = "general"
        self.downloadMaxRetry = int(parser.get(section, "downloadMaxRetry", fallback=0))
        self.downloadWaitPeriodRetry = float(
            parser.get(section, "downloadWaitPeriodRetry", fallback=0)
        )
        if parser.has_option(section, "eventName"):
            self.event_name = parser.get(section, "eventName")
        self.timeResolution = self._time_resolution(
            parser.get(section, "timeResolution", fallback="minutes")
        )

    def from_args(
        self,
        obsName,
        eventName,
        lat,
        lon,
        height,
        sunDown,
        moonDown,
        EarthDown,
        moonGrey,
        moonPhase,
        minMoonSourceSeparation,
        maxMoonSourceSeparation,
        maxZenith,
        FOV,
        maxRuns,
        maxNights,
        duration,
        minDuration,
        useGreytime,
        minSlewing,
        minimumProbCutForCatalogue,
        minProbcut,
        distCut,
        doPlot,
        secondRound,
        zenithWeighting,
        percentageMOC,
        reducedNside,
        HRnside,
        mangrove,
    ):
        """Set instance attributes using direct function arguments."""

        self.obs_name = obsName
        self.event_name = eventName
        self.lat = lat * u.deg
        self.lon = lon * u.deg
        self.height = height * u.m
        self.location = EarthLocation(lat=self.lat, lon=self.lon, height=self.height)

        # Visibility
        self.sunDown = sunDown
        self.moonDown = moonDown
        self.EarthDown = EarthDown
        self.moonGrey = moonGrey
        self.moonPhase = moonPhase
        self.minMoonSourceSeparation = minMoonSourceSeparation
        self.maxMoonSourceSeparation = maxMoonSourceSeparation

        # Operations
        self.maxZenith = maxZenith
        self.FOV = FOV
        self.maxRuns = maxRuns
        self.maxNights = maxNights
        self.duration = duration
        self.minDuration = minDuration
        self.useGreytime = useGreytime
        self.minSlewing = minSlewing

        # Tiling
        self.minimumProbCutForCatalogue = minimumProbCutForCatalogue
        self.minProbcut = minProbcut
        self.distCut = distCut
        self.doPlot = doPlot
        self.secondRound = secondRound
        self.zenithWeighting = zenithWeighting
        self.percentageMOC = percentageMOC
        self.reducedNside = reducedNside
        self.HRnside = HRnside
        self.mangrove = mangrove
