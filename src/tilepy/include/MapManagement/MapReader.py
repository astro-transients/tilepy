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


##################################################################################################
#                          Map Reader: homogenises the skymap handling                           #
##################################################################################################


import hashlib
import logging
import os
import re
import tempfile
import time
from abc import ABC, abstractmethod
from urllib.error import HTTPError
from urllib.parse import urlparse
from urllib.request import urlretrieve

import astropy.units as u
import healpy as hp
import mhealpy as mh
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

##################################################################################################
#                        Read Healpix map from fits file                                         #
##################################################################################################

logger = logging.getLogger(__name__)

__all__ = ["MapReader", "create_map_reader"]


class SimpleHealpixMap:
    def __init__(self, data, nside, ordering="NESTED"):
        self.data = data
        self.nside = nside
        self.unit = u.Unit("sr^-1")
        self.scheme = ordering
        self.is_nested = self.scheme == "NESTED" or self.scheme == "NUNIQ"

    def pixarea(self, pix_ids):
        area_sr = hp.nside2pixarea(self.nside)
        return np.full_like(pix_ids, area_sr, dtype=float) * u.sr

    def __getitem__(self, key):
        return self.data[key]

    def pix2ang(self, pix, lonlat=False):
        """
        Position of the centre of pixels, as ``mhealpy.HealpixMap.pix2ang``.

        Parameters
        ----------
        pix : int or array
            Indices of the pixels.
        lonlat : bool, optional
            If True, give the longitude and the latitude in degrees instead
            of the colatitude and the longitude in radians.

        Returns
        -------
        theta, phi : float or array
            Colatitude and longitude in radians, or longitude and latitude
            in degrees.

        """

        return hp.pix2ang(self.nside, pix, nest=self.is_nested, lonlat=lonlat)

    def ang2pix(self, theta, phi, lonlat=False):
        """
        Pixels that hold given positions, as ``mhealpy.HealpixMap.ang2pix``.

        Parameters
        ----------
        theta, phi : float or array
            Colatitude and longitude in radians, or longitude and latitude
            in degrees if ``lonlat`` is True.
        lonlat : bool, optional
            Tell which of the two the angles are.

        Returns
        -------
        int or array
            Indices of the pixels.

        """

        return hp.ang2pix(self.nside, theta, phi, nest=self.is_nested, lonlat=lonlat)

    def rasterize(self, nside, scheme="NESTED"):
        downgraded_data = hp.ud_grade(
            self.data, nside_out=nside, order_in="NESTED", order_out=scheme.upper()
        )
        return SimpleHealpixMap(downgraded_data, nside, ordering=scheme)


def _gracedb_superevent(url):
    """
    Identifier of the superevent of a file of the GraceDB API.

    The files of a superevent are at
    ``https://gracedb.ligo.org/api/superevents/<superevent>/files/<file>``.

    Returns
    -------
    superevent : str or None
        The identifier, None if ``url`` is not such a location.

    """

    location = urlparse(url)
    path = location.path.split("/")
    if (
        location.netloc == "gracedb.ligo.org"
        and path[1:3] == ["api", "superevents"]
        and len(path) > 3
        and path[3]
    ):
        return path[3]
    return None


def create_map_reader(obspar):
    """
    Factory function to create the appropriate MapReader subclass based on the observation parameters.

    Priority:
    1. Use obspar.mode if set (explicit is better)
    2. Otherwise, infer the map type from the skymap filename

    Parameters
    ----------
    obspar : ObservationParameters
        The full configuration object with mode, skymap path, etc.

    Returns
    -------
    MapReader subclass instance
        One of: GaussianMapReader, LocProbMapReader, HealpixMapReader

    """

    mode = getattr(obspar, "mode", None)
    if mode is not None:
        mode = mode.lower()
        if mode == "gaussian":
            return GaussianMapReader(obspar)
        elif mode == "locprob":
            return LocProbMapReader(obspar)
        elif mode == "healpix":
            return HealpixMapReader(obspar)
        else:
            raise ValueError(f"Unknown obspar.mode = '{mode}'")

    if hasattr(obspar, "skymap") and obspar.skymap is not None:
        filename = os.path.basename(obspar.skymap)
        if "glg_locprob_all" in filename:
            return LocProbMapReader(obspar)
        else:
            return HealpixMapReader(obspar)

    raise ValueError(
        "Unable to determine appropriate MapReader. "
        "Set `obspar.mode` to one of ['gaussian', 'locprob', 'healpix'], "
        "or ensure `obspar.skymap` is provided and recognizable."
    )


class MapReader(ABC):
    def __init__(self, obspar):
        self.obspar = obspar
        self.name_event = obspar.event_name or "undefined"
        self.has3D = False
        self.prob_density = False

    @abstractmethod
    def getMap(self, mapType):
        pass

    def getDistance(self):
        raise NotImplementedError("This reader does not support 3D distance.")

    def clearCache(self):
        """
        Release what the reader keeps in memory to serve `getMap`, if anything.

        The maps already given are not affected and the reader can still be
        used: it reads its file again when needed.
        """

    def downloadMap(self, download_max_nb_try=1, time_wait_retry=60):
        """
        Download the map from a url

        The file is written to the working directory. Its name starts with a
        prefix derived from the full URL, so that two events whose maps have
        the same file name (``bayestar.fits.gz``) never share a file.

        When the server answers that the map is not there (an HTTP error: the
        alert can be sent before the map is published), the download is
        attempted again, up to `download_max_nb_try` times in total, waiting
        `time_wait_retry` seconds between two attempts. Any other failure
        ends the download at once.

        A file left by an earlier download of the same URL is replaced when
        the download succeeds. When the download fails, that file is used,
        with a warning: a schedule can be made again without the network. It
        may be older than the map now at that URL.

        Parameters
        ----------
        download_max_nb_try : int
            Maximum number of download attempts (should be >1 to enable retries).
        time_wait_retry : int
            Number of seconds to wait between download attempts.

        Returns
        -------
        filename : str
            Path to the downloaded file.

        Raises
        ------
        OSError
            If the map could not be downloaded and there is no file from an
            earlier download of the same URL.

        """

        download_max_nb_try = max(download_max_nb_try, 1)

        if "png" in self.url:  # Change Fermi-GBM url(if png) to fit format
            self.url = self.url.replace("png", "fit")

        # The name depends on the whole URL: the file of another event is
        # never taken for this one. Only complete files get that name.
        key = hashlib.sha256(self.url.encode()).hexdigest()[:20]
        filename = f"{key}-{os.path.basename(urlparse(self.url).path)}"
        for nb_try in range(1, download_max_nb_try + 1):
            try:
                with tempfile.TemporaryDirectory(dir=".") as scratch:
                    partial = os.path.join(scratch, "map.part")
                    urlretrieve(self.url, partial)
                    os.replace(partial, filename)
                return filename

            except HTTPError as error:
                failure = error
                if nb_try < download_max_nb_try:
                    logger.info(
                        f"Map not available, waiting for {time_wait_retry}s before a new attempt"
                    )
                    time.sleep(time_wait_retry)

            except Exception as error:  # noqa: BLE001
                failure = error
                break

        message = (
            f"Could not download the map from {self.url} "
            f"({nb_try} attempt{'s' if nb_try > 1 else ''}): {failure}"
        )
        if os.path.isfile(filename):
            logger.warning(
                f"{message}. The file {filename} of an earlier download of this "
                "URL is used; it may be older than the map on the server."
            )
            return filename
        raise OSError(message) from failure


class GaussianMapReader(MapReader):
    def __init__(self, obspar):
        self.mode = "gaussian"
        obspar.mode = self.mode
        self.name_event = getattr(obspar, "event_name", None) or "gaussian_event"
        self.has3D = False
        self.prob_density = True

        self.validate_source_params(obspar)

        ra_deg = float(obspar.raSource)
        dec_deg = float(obspar.decSource)
        sigma_deg = float(obspar.sigmaSource)
        if not np.isfinite(sigma_deg) or sigma_deg <= 0:
            raise ValueError("sigmaSource must be finite and positive")
        self.nside = int(getattr(obspar, "nside", None) or 64)

        npix = hp.nside2npix(self.nside)

        theta_c = np.radians(90.0 - dec_deg)
        phi_c = np.radians(ra_deg)
        center_vec = np.array(
            [
                np.sin(theta_c) * np.cos(phi_c),
                np.sin(theta_c) * np.sin(phi_c),
                np.cos(theta_c),
            ]
        )

        pix_vecs = np.array(hp.pix2vec(self.nside, np.arange(npix), nest=True))
        dots = np.dot(center_vec, pix_vecs)
        ang_dist_rad = np.arccos(np.clip(dots, -1.0, 1.0))
        ang_dist_deg = np.degrees(ang_dist_rad)

        with np.errstate(divide="ignore", invalid="ignore"):
            prob_unnorm = np.exp(-0.5 * (ang_dist_deg / sigma_deg) ** 2)

        pixarea_sr = hp.nside2pixarea(self.nside)
        norm_factor = np.sum(prob_unnorm * pixarea_sr)
        if not (np.isfinite(norm_factor) and norm_factor > 0):
            # Dividing by it would give a map of NaN
            pixel_size = np.degrees(hp.nside2resol(self.nside))
            raise ValueError(
                f"No Gaussian map can be made with sigmaSource = {sigma_deg} deg: "
                "it has to be a positive number, and not too small compared to "
                f"the size of the pixels ({pixel_size:.3g} deg at nside = "
                f"{self.nside}), which is set by the nside parameter"
            )
        prob_density = prob_unnorm / norm_factor

        self.simulated_map = SimpleHealpixMap(
            prob_density, self.nside, ordering="NESTED"
        )

    def getMap(self, mapType):
        if mapType != "prob":
            raise ValueError("Only 'prob' map type is supported for GaussianMapReader.")
        return self.simulated_map

    def validate_source_params(self, obspar):
        # None is the value of the parameters that were not given
        missing = [
            name
            for name in ("raSource", "decSource", "sigmaSource")
            if getattr(obspar, name, None) is None
        ]
        if missing:
            raise ValueError(
                "Gaussian mode requires 'raSource', 'decSource', and 'sigmaSource' "
                f"in obspar: {', '.join(missing)} not defined."
            )


class LocProbMapReader(MapReader):
    def __init__(self, obspar):
        self.mode = "locprob"
        obspar.mode = self.mode
        self.name_event = getattr(obspar, "event_name", None) or "locprob_event"
        self.has3D = False
        self.prob_density = True

        self.nside = getattr(obspar, "nside", None) or 128

        skymap_localisation = obspar.skymap
        parsed_localisation = urlparse(skymap_localisation)
        self.is_remote = parsed_localisation.scheme != ""

        self.url = None
        self.skymap_filename = skymap_localisation
        if self.is_remote:
            self.url = skymap_localisation
            max_retry = obspar.downloadMaxRetry
            time_wait_retry = obspar.downloadWaitPeriodRetry
            self.skymap_filename = self.downloadMap(
                download_max_nb_try=max_retry + 1, time_wait_retry=time_wait_retry
            )

        if not os.path.isfile(self.skymap_filename):
            raise FileNotFoundError("Map file not found: " + self.skymap_filename)

        self.simulated_map = self._convert_locprob_to_healpix(
            self.skymap_filename, self.nside
        )

    def getMap(self, mapType):
        if mapType != "prob":
            raise ValueError("Only 'prob' map type is supported for LocProbMapReader.")
        return self.simulated_map

    def _convert_locprob_to_healpix(self, filename, nside):
        """
        Convert a 2D image of the localisation to a HEALPix map.

        Each pixel of the image is added to the HEALPix pixel its centre
        falls in, and the result is normalised to a probability density.

        Parameters
        ----------
        filename : str
            FITS file with the image (Fermi-GBM ``glg_locprob_all`` format).
        nside : int
            Resolution of the HEALPix map.

        Returns
        -------
        SimpleHealpixMap
            Probability density, in NESTED ordering.

        """

        with fits.open(filename) as hdulist:
            # The image is in the first extension of the Fermi-GBM files
            if len(hdulist) > 1 and hdulist[1].data is not None:
                hdu = hdulist[1]
            else:
                hdu = hdulist[0]

            data = hdu.data
            if data is None:
                raise ValueError(f"No image data found in {filename}")

            data = data.astype(float)
            wcs = WCS(hdu.header)

        data[~np.isfinite(data)] = 0.0
        data[data < 0] = 0.0
        total_prob = np.sum(data)
        if not np.isfinite(total_prob) or total_prob <= 0:
            # The normalisation would give a map of NaN
            raise ValueError(f"The image of {filename} has no positive pixel")
        data /= total_prob

        # One call for all the pixels that hold some probability: the
        # coordinate transformation costs about a millisecond per call
        y, x = np.nonzero(data)
        world = wcs.pixel_to_world(x, y)
        theta = np.radians(90 - world.dec.deg)
        phi = np.radians(world.ra.deg)
        pix = hp.ang2pix(nside, theta, phi, nest=True)

        healpix_map = np.bincount(
            pix, weights=data[y, x], minlength=hp.nside2npix(nside)
        ).astype(float)

        pixarea = hp.nside2pixarea(nside)
        norm = np.sum(healpix_map) * pixarea
        healpix_map /= norm

        return SimpleHealpixMap(healpix_map, nside, ordering="NESTED")


class HealpixMapReader(MapReader):
    def __init__(self, obspar):
        self.mode = "healpix"
        obspar.mode = self.mode
        self.name_event = getattr(obspar, "event_name", "undefined")
        self.has3D = False
        self.prob_density = False

        skymap_localisation = obspar.skymap
        parsed_localisation = urlparse(skymap_localisation)
        self.is_remote = parsed_localisation.scheme != ""

        self.url = None
        self.skymap_filename = skymap_localisation
        if self.is_remote:
            self.url = skymap_localisation
            max_retry = obspar.downloadMaxRetry
            time_wait_retry = obspar.downloadWaitPeriodRetry
            self.skymap_filename = self.downloadMap(
                download_max_nb_try=max_retry + 1, time_wait_retry=time_wait_retry
            )

        if not os.path.isfile(self.skymap_filename):
            raise FileNotFoundError("Map file not found: " + self.skymap_filename)

        # Only the headers are read here: the table of the maps is read when
        # the first map is requested. The file is not kept open.
        with fits.open(self.skymap_filename) as fits_map:
            self.id_hdu_map = self.getMapHDUId(fits_map)
            self.header = fits_map[self.id_hdu_map].header.copy()
            self.primary_header = fits_map[0].header.copy()
        self._columns = None
        self.identifyColumns()

        if obspar.event_name is None:
            obspar.event_name = self.getSourceName()
        self.name_event = obspar.event_name

    def getSourceName(self):
        """
        Name of the event, from the headers of the map and where it comes from.

        The ``OBJECT`` keyword of the map is used by default. Three kinds of
        maps are named differently:

        - IceCube maps have no ``OBJECT``: the name is ``<RUNID>_<EVENTID>``;
        - LIGO/Virgo/KAGRA maps downloaded from GraceDB are named after the
          superevent of the URL (e.g. ``S240915b``). ``OBJECT`` is the
          identifier of one of its events (``G...``), not the name the alert
          was sent with;
        - Fermi-GBM maps use the name of the GBM products, ``bn<yymmddfff>``,
          instead of ``GRB<yymmddfff>``.

        Returns
        -------
        name : str
            Name of the event, ``"undefined"`` if the map does not tell.

        """

        header = self.header
        primary_header = self.primary_header

        name = str(header.get("OBJECT", "")).strip() or "undefined"

        if (
            header.get("SENDER") == "IceCube Collaboration"
            and "RUNID" in header
            and "EVENTID" in header
        ):
            name = f"{header['RUNID']}_{header['EVENTID']}"

        if "LIGO/Virgo/KAGRA" in str(header.get("ORIGIN", "")) and self.is_remote:
            name = _gracedb_superevent(self.url) or name

        if primary_header.get("TELESCOP") == "GLAST":
            burst_name = str(
                header.get("OBJECT") or primary_header.get("OBJECT") or ""
            ).strip()
            if burst_name:
                name = burst_name.replace("GRB", "bn")
            else:
                # Last resort: the GBM products have the name in the file name
                in_file_name = re.search(
                    r"bn\d{9}", os.path.basename(self.skymap_filename)
                )
                if in_file_name:
                    name = in_file_name.group()

        return name

    def identifyColumns(self):
        """
        Find the columns of the probability and of the distance layers.

        The probability is the column named ``PROB``, ``PROBABILITY``,
        ``PROBDENSITY`` or ``T`` (the name given by healpy), or the only
        column of the table whatever its name. Without unit it is a
        probability per pixel, except ``PROBDENSITY`` which is per steradian.

        Raises
        ------
        ValueError
            If no column can be taken for the probability.

        """

        header = self.header
        nb_column = header["TFIELDS"]
        self.offset_column = 1 if "TTYPE0" not in header else 0

        self.id_prob = None
        self.unit_prob = None
        self.id_dist_mean = self.id_dist_sigma = self.id_dist_norm = None
        self.unit_dist_mean = self.unit_dist_sigma = self.unit_dist_norm = None

        columns = range(self.offset_column, nb_column + self.offset_column)
        names = [header.get(f"TTYPE{i}") for i in columns]
        for i, colname in zip(columns, names):
            unit = header.get(f"TUNIT{i}")
            if isinstance(unit, str) and unit.strip().lower() == "unknown":
                # What the HEALPix library writes for a map without unit
                unit = None

            if colname in ["PROB", "T", "PROBABILITY", "PROBDENSITY"] or (
                nb_column == 1
            ):
                self.id_prob = i
                if unit:
                    self.unit_prob = u.Unit(unit)
                elif colname == "PROBDENSITY":
                    self.unit_prob = u.Unit("sr^-1")
                else:
                    self.unit_prob = u.dimensionless_unscaled
            elif colname == "DISTMU":
                self.id_dist_mean = i
                self.unit_dist_mean = u.Unit(unit) if unit else u.Mpc
            elif colname == "DISTSIGMA":
                self.id_dist_sigma = i
                self.unit_dist_sigma = u.Unit(unit) if unit else u.Mpc
            elif colname == "DISTNORM":
                self.id_dist_norm = i
                self.unit_dist_norm = u.Unit(unit) if unit else u.Unit("Mpc^-2")

        if self.id_prob is None:
            raise ValueError(
                f"No probability column in {self.skymap_filename}: its columns "
                f"are {', '.join(map(str, names))}, the probability is expected "
                "in PROB, PROBABILITY, PROBDENSITY or T"
            )

        if self.unit_prob.is_equivalent(u.Unit("pix^-1")):
            self.unit_prob = u.dimensionless_unscaled

        self.prob_density = not self.unit_prob.is_equivalent(u.dimensionless_unscaled)

        self.has3D = all(
            x is not None
            for x in [self.id_dist_mean, self.id_dist_sigma, self.id_dist_norm]
        )

    def getMap(self, mapType):
        field_map = {
            "prob": (self.id_prob, self.unit_prob, self.prob_density, u.Unit("sr^-1")),
            "distMean": (self.id_dist_mean, self.unit_dist_mean, False, u.Unit("Mpc")),
            "distSigma": (
                self.id_dist_sigma,
                self.unit_dist_sigma,
                False,
                u.Unit("Mpc"),
            ),
            "distNorm": (
                self.id_dist_norm,
                self.unit_dist_norm,
                False,
                u.Unit("Mpc^-2"),
            ),
        }

        if mapType not in field_map:
            raise ValueError(f"Unknown or unsupported map type: {mapType}")

        field_id, unit, is_density, target_unit = field_map[mapType]

        if field_id is None:
            raise ValueError(f"Map type '{mapType}' not available in this FITS file")

        if self._columns is None:
            self._columns = self._readColumns()

        # Same map as mhealpy.HealpixMap.read_map gives for this column
        is_moc = self.header["ORDERING"] == "NUNIQ"
        raw_map = mh.HealpixMap(
            data=self._columns[field_id - self.offset_column].ravel(),
            uniq=self._columns[0].ravel() if is_moc else None,
            density=is_density,
            scheme=self.header["ORDERING"],
            coordsys=self.header.get("COORDSYS"),
        )

        # hp.UNSEEN is finite and can change value in density conversion.
        data = raw_map.data
        if mapType == "prob":
            invalid = ~np.isfinite(data) | (data < 0)
            if invalid.any():
                logger.warning(
                    "Setting %d pixels with invalid probability to zero",
                    np.count_nonzero(invalid),
                )
                data = np.where(invalid, 0.0, data)
            if not np.any(data > 0):
                raise ValueError("Map contains no positive probability")
        quantity = data * unit
        # If unit is dimensionless but we're expecting density, compute manually
        if (
            not unit.is_equivalent(target_unit)
            and unit.is_equivalent(u.dimensionless_unscaled)
            and target_unit == u.Unit("1/sr")
        ):
            pixarea = raw_map.pixarea()
            quantity = quantity / pixarea  # Convert to density manually
            raw_map._density = True
        raw_map._data = quantity.to_value(target_unit)
        raw_map._unit = target_unit

        return raw_map

    def getDistance(self):
        if not self.has3D:
            raise ValueError("No distance information available")

        return self.header["DISTMEAN"], self.header["DISTSTD"]

    def getMapHDUId(self, fits_map):
        for i, hdu in enumerate(fits_map):
            if hdu.header.get("XTENSION") == "BINTABLE":
                return i
        raise ValueError("No valid BINTABLE HDU found for HEALPix map")

    def _readColumns(self):
        """
        Read from the file the columns of the table that hold a map.

        All the maps of an event are the columns of one table. It is read in
        one pass and kept, instead of once per map: a 3D map has four of them
        and a gzipped file is decompressed entirely each time it is read. The
        table is loaded in memory, not memory-mapped, so that nothing depends
        on the file once it is closed.

        Returns
        -------
        columns : dict
            The columns as they are stored in the file, by index in the table.

        """

        fields = [
            self.id_prob,
            self.id_dist_mean,
            self.id_dist_sigma,
            self.id_dist_norm,
        ]
        indices = {field - self.offset_column for field in fields if field is not None}
        if self.header["ORDERING"] == "NUNIQ":
            # Pixel numbers of a multi-order map
            indices.add(0)

        with fits.open(self.skymap_filename, memmap=False) as fits_map:
            table = fits_map[self.id_hdu_map].data
            return {index: table.field(index) for index in indices}

    def clearCache(self):
        """
        Release the table kept in memory by `getMap`.

        The maps already given are not affected. The file is read again if a
        map is requested afterwards.
        """
        self._columns = None
