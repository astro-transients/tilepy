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


import logging
import os
import re
import time
import traceback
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


def validate_source_params(obspar):
    if obspar.mode == "gaussian":
        for attr in ["raSource", "decSource", "sigmaSource"]:
            if getattr(obspar, attr, None) is None:
                raise ValueError(f"{attr} must be defined in 'gaussian' mode")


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

        The file is written to the working directory, under the last part of
        the URL. When the server answers that the map is not there (an HTTP
        error: the alert can be sent before the map is published), the
        download is attempted again, up to `download_max_nb_try` times in
        total, waiting `time_wait_retry` seconds between two attempts. Any
        other failure ends the download at once.

        A file of the same name left by a previous download is replaced when
        the download succeeds, and used as it is when it fails.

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
            If the map could not be downloaded and no previous file exists.

        """

        download_max_nb_try = max(download_max_nb_try, 1)

        filename = self.url.split("/")[-1]
        logger.info(f"The filename is {filename}")

        file_exist = os.path.isfile(filename)
        if file_exist:
            logger.warning("The file exists, it will be re-downloaded")

        if "png" in self.url:  # Change Fermi-GBM url(if png) to fit format
            self.url = self.url.replace("png", "fit")

        # The map is received in another file and renamed once complete: an
        # interrupted download leaves no truncated map behind and does not
        # damage the file of a previous download
        partial_filename = filename + ".part"
        failure = None
        for nb_try in range(1, download_max_nb_try + 1):
            try:
                urlretrieve(self.url, partial_filename)
                os.replace(partial_filename, filename)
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
                if not file_exist:
                    break

            finally:
                if os.path.isfile(partial_filename):
                    os.remove(partial_filename)

        message = (
            f"Could not download the map from {self.url} "
            f"({nb_try} attempt{'s' if nb_try > 1 else ''}): {failure}"
        )
        if not file_exist:
            raise OSError(message) from failure

        logger.error(message)
        logger.warning("The existing file will be used")
        return filename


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

        prob_unnorm = np.exp(-0.5 * (ang_dist_deg / sigma_deg) ** 2)

        pixarea_sr = hp.nside2pixarea(self.nside)
        norm_factor = np.sum(prob_unnorm * pixarea_sr)
        prob_density = prob_unnorm / norm_factor

        self.simulated_map = SimpleHealpixMap(
            prob_density, self.nside, ordering="NESTED"
        )

    def getMap(self, mapType):
        if mapType != "prob":
            raise ValueError("Only 'prob' map type is supported for GaussianMapReader.")
        return self.simulated_map

    def validate_source_params(self, obspar):
        if (
            not hasattr(obspar, "raSource")
            or not hasattr(obspar, "decSource")
            or not hasattr(obspar, "sigmaSource")
        ):
            raise ValueError(
                "Gaussian mode requires 'raSource', 'decSource', and 'sigmaSource' in obspar."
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
            if hdulist[1].data is not None:
                hdu = hdulist[1]
            else:
                hdu = hdulist[0]

            data = hdu.data
            if data is None:
                raise ValueError(f"No image data found in {filename}")

            data = data.astype(float)
            wcs = WCS(hdu.header)

        data[np.isnan(data)] = 0.0
        data[data < 0] = 0.0
        total_prob = np.sum(data)
        if total_prob > 0:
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
        header = self.header
        nb_column = header["TFIELDS"]
        self.offset_column = 1 if "TTYPE0" not in header else 0

        self.id_prob = None
        self.unit_prob = None
        self.id_dist_mean = self.id_dist_sigma = self.id_dist_norm = None
        self.unit_dist_mean = self.unit_dist_sigma = self.unit_dist_norm = None

        for i in range(self.offset_column, nb_column + self.offset_column):
            colname = header.get(f"TTYPE{i}")
            unit = header.get(f"TUNIT{i}")

            if colname in ["PROB", "T", "PROBABILITY", "PROBDENSITY"]:
                self.id_prob = i
                self.unit_prob = u.Unit(unit) if unit else u.dimensionless_unscaled
            elif colname == "DISTMU":
                self.id_dist_mean = i
                self.unit_dist_mean = u.Unit(unit) if unit else u.Mpc
            elif colname == "DISTSIGMA":
                self.id_dist_sigma = i
                self.unit_dist_sigma = u.Unit(unit) if unit else u.Mpc
            elif colname == "DISTNORM":
                self.id_dist_norm = i
                self.unit_dist_norm = u.Unit(unit) if unit else u.Unit("Mpc^-2")

        if self.unit_prob and self.unit_prob.is_equivalent(u.Unit("pix^-1")):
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

        quantity = raw_map.data * unit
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


class MapReaderLegacy:
    def __init__(self, obspar):
        self.mode = getattr(obspar, "mode", "file")
        self.name_event = "undefined"
        self.has3D = False
        self.prob_density = False

        # Validate the the parameters early so to fail if something is not properly configured:
        validate_source_params(obspar)

        # -------------------------
        # 1. GAUSSIAN MODE
        # -------------------------
        if self.mode == "gaussian":
            """
            Required obspar fields:
            - ra, dec (degrees)
            - sigma_deg
            - nside
            """
            self.generate_gaussian_map(obspar)
            self.name_event = obspar.event_name or "gaussian_event"
            return

        # -------------------------
        # 2. locprob FIT MODE
        # -------------------------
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

        # Early GBM format — convert to HEALPix
        # its important to have this before the healpix fits map mode,
        # because it will be bypassing the normal healpix map reading
        if "glg_locprob_all" in os.path.basename(self.skymap_filename):
            self.simulated_map = self.convert_locprob_to_healpix(
                self.skymap_filename, nside=128
            )
            self.name_event = obspar.event_name or "gbm_locprob"
            self.prob_density = True
            self.has3D = False
            return

        # -------------------------
        # 3. HEALPix FITS MAP MODE
        # -------------------------
        self.fits_map = fits.open(self.skymap_filename)
        self.id_hdu_map = self.getMapHDUId()
        self.name_event = self.getSourceName()
        if obspar.event_name is not None:
            self.name_event = obspar.event_name
        if obspar.event_name is None:
            obspar.event_name = self.name_event
        self.identifyColumns()

    def convert_locprob_to_healpix(self, filename, nside=128):
        """
        Convert a GBM glg_locprob_all_*.fit 2D probability grid to a HEALPix map.
        """
        hdulist = fits.open(filename)
        hdu = hdulist[1] if hdulist[1].data is not None else hdulist[0]

        data = hdu.data.astype(float)
        wcs = WCS(hdu.header)

        # Clean invalid entries
        data[np.isnan(data)] = 0.0
        data[data < 0] = 0.0

        # Normalize (assuming flat prior)
        total = np.sum(data)
        if total > 0:
            data /= total

        ny, nx = data.shape

        # Generate all pixel grid coordinates
        y_indices, x_indices = np.mgrid[0:ny, 0:nx]
        flat_x = x_indices.flatten()
        flat_y = y_indices.flatten()
        flat_p = data.flatten()

        # Remove zero entries early
        mask = flat_p > 0
        flat_x = flat_x[mask]
        flat_y = flat_y[mask]
        flat_p = flat_p[mask]

        # Convert all to sky coordinates at once
        sky_coords = wcs.pixel_to_world(flat_x, flat_y)
        ra = sky_coords.ra.deg
        dec = sky_coords.dec.deg

        theta = np.radians(90 - dec)
        phi = np.radians(ra)
        pix = hp.ang2pix(nside, theta, phi, nest=True)

        # Accumulate into HEALPix map
        healpix_map = np.bincount(pix, weights=flat_p, minlength=hp.nside2npix(nside))

        # Normalize as probability density
        pixarea = hp.nside2pixarea(nside)
        norm = np.sum(healpix_map) * pixarea
        healpix_map /= norm

        return SimpleHealpixMap(healpix_map, nside, ordering="NESTED")

    def generate_gaussian_map(self, obspar):
        ra_deg = float(obspar.raSource)
        dec_deg = float(obspar.decSource)
        sigma_deg = float(obspar.sigmaSource)

        self.nside = int(getattr(obspar, "nside", None) or 64)

        npix = hp.nside2npix(self.nside)

        # Convert center to unit vector
        theta_c = np.radians(90.0 - dec_deg)
        phi_c = np.radians(ra_deg)
        center_vec = np.array(
            [
                np.sin(theta_c) * np.cos(phi_c),
                np.sin(theta_c) * np.sin(phi_c),
                np.cos(theta_c),
            ]
        )

        # Compute angular distance to each pixel center
        pix_vecs = np.array(hp.pix2vec(self.nside, np.arange(npix), nest=True))
        dots = np.dot(center_vec, pix_vecs)
        ang_dist_rad = np.arccos(np.clip(dots, -1.0, 1.0))
        ang_dist_deg = np.degrees(ang_dist_rad)

        # Build Gaussian profile (not normalized yet)
        prob_unnorm = np.exp(-0.5 * (ang_dist_deg / sigma_deg) ** 2)

        # Normalize to make it a **density**: total int(p,domega) = 1
        pixarea_sr = hp.nside2pixarea(self.nside)  # steradians
        norm_factor = np.sum(prob_unnorm * pixarea_sr)
        prob_density = prob_unnorm / norm_factor  # unit: sr⁻¹

        self.simulated_map = SimpleHealpixMap(
            prob_density, self.nside, ordering="NESTED"
        )
        self.name_event = f"Gaussian_RA{ra_deg}_Dec{dec_deg}"
        self.prob_density = True
        self.has3D = False

    def getMapHDUId(self):
        id_hdu_map = -1
        for i in range(len(self.fits_map)):
            if (
                "XTENSION" in self.fits_map[i].header
                and self.fits_map[i].header["XTENSION"] == "BINTABLE"
            ):
                if id_hdu_map != -1:
                    raise ValueError(
                        "Multiple map detected, please provide a file with only one map"
                    )
                else:
                    id_hdu_map = i
        if id_hdu_map == -1:
            raise ValueError("No map detected, please provide a file with a map")
        return id_hdu_map

    def identifyColumns(self):
        nb_column = self.fits_map[self.id_hdu_map].header["TFIELDS"]

        # Identify if column numeration start at 0 or 1
        self.offset_column = 1
        if "TTYPE0" in self.fits_map[self.id_hdu_map].header:
            self.offset_column = 0

        if nb_column == 1:
            self.id_prob = 0
            self.unit_prob = u.dimensionless_unscaled
            self.id_dist_mean = None
            self.unit_dist_mean = None
            self.id_dist_sigma = None
            self.unit_dist_sigma = None
            self.id_dist_norm = None
            self.unit_dist_norm = None
        else:
            self.unit_prob = None
            self.id_dist_mean = None
            self.unit_dist_mean = None
            self.id_dist_sigma = None
            self.unit_dist_sigma = None
            self.id_dist_norm = None
            self.unit_dist_norm = None
            for i in range(self.offset_column, nb_column + self.offset_column):
                columns_name = self.fits_map[self.id_hdu_map].header["TTYPE" + str(i)]
                unit_information = ("TUNIT" + str(i)) in self.fits_map[
                    self.id_hdu_map
                ].header
                if columns_name in ["PROB", "T", "PROBABILITY", "PROBDENSITY"]:
                    self.id_prob = i
                    if unit_information:
                        self.unit_prob = u.Unit(
                            self.fits_map[self.id_hdu_map].header["TUNIT" + str(i)]
                        )
                    else:
                        columns_name = self.fits_map[self.id_hdu_map].header[
                            "TTYPE" + str(i)
                        ]
                        if columns_name in ["T", "PROBABILITY"]:
                            self.unit_prob = u.dimensionless_unscaled
                        else:
                            self.unit_prob = u.Unit("sr^-1")
                elif columns_name == "DISTMU":
                    self.id_dist_mean = i
                    if unit_information:
                        self.unit_dist_mean = u.Unit(
                            self.fits_map[self.id_hdu_map].header["TUNIT" + str(i)]
                        )
                    else:
                        self.unit_dist_mean = u.Mpc
                elif columns_name == "DISTSIGMA":
                    self.id_dist_sigma = i
                    if unit_information:
                        self.unit_dist_sigma = u.Unit(
                            self.fits_map[self.id_hdu_map].header["TUNIT" + str(i)]
                        )
                    else:
                        self.unit_dist_sigma = u.Mpc
                elif columns_name == "DISTNORM":
                    self.id_dist_norm = i
                    if unit_information:
                        self.unit_dist_norm = u.Unit(
                            self.fits_map[self.id_hdu_map].header["TUNIT" + str(i)]
                        )
                    else:
                        self.unit_dist_norm = u.Unit("Mpc^-2")

        # Correct unit if needed
        if self.unit_prob.is_equivalent(u.Unit("pix^-1")):
            self.unit_prob = u.dimensionless_unscaled

        # Check if probabilities is probabilities density
        self.prob_density = True
        if self.unit_prob.is_equivalent(u.dimensionless_unscaled):
            self.prob_density = False

        if (
            self.id_dist_mean is None
            or self.id_dist_mean is None
            or self.id_dist_norm is None
        ):
            self.has3D = False
        else:
            self.has3D = True

    def getSourceName(self):
        """
        Get the source name from the contents of the fits file

        :return: name
        """

        name = "undefined"
        if "OBJECT" in self.fits_map[self.id_hdu_map].header:
            name = self.fits_map[self.id_hdu_map].header["OBJECT"]
        if (
            "SENDER" in self.fits_map[self.id_hdu_map].header
            and self.fits_map[self.id_hdu_map].header["SENDER"]
            == "IceCube Collaboration"
        ):
            name = (
                str(self.fits_map[self.id_hdu_map].header["RUNID"])
                + "_"
                + str(self.fits_map[self.id_hdu_map].header["EVENTID"])
            )
        # if the event if from LVK and the URL is from GraceDB, get the superevent name
        if (
            "ORIGIN" in self.fits_map[self.id_hdu_map].header
            and "LIGO/Virgo/KAGRA" in self.fits_map[self.id_hdu_map].header["ORIGIN"]
            and self.is_remote
            and "https://gracedb.ligo.org/api/superevents" in self.url
        ):
            name = self.url.split("/")[5]
        # if the event if from Fermi-GBM, get the GBM name (i.e. replace GRB with bn)
        if (
            "TELESCOP" in self.fits_map["PRIMARY"].header
            and self.fits_map["PRIMARY"].header["TELESCOP"] == "GLAST"
        ):
            name = self.fits_map[self.id_hdu_map].header["OBJECT"].replace("GRB", "bn")

        return name

    def downloadMap(self, download_max_nb_try=1, time_wait_retry=60):
        """
        Download the map from a url

        Attempts to download the file from a specified URL. If the first download attempt fails,
        the function will retry up to `download_max_nb_try` times, waiting `time_wait_retry` seconds
        between attempts.

        Parameters
        ----------
        download_max_nb_try : int
            Number of download attempts (if greater than 1, will retry on failure).
        time_wait_retry : int
            Time in seconds to wait between download attempts.

        Returns
        -------
        filename : str
            Name or path of the downloaded file.
        """

        download_max_nb_try = max(download_max_nb_try, 1)

        filename = self.url.split("/")[-1]
        logger.info(f"The filename is {filename}")

        file_exist = os.path.isfile(filename)
        if file_exist:
            logger.warning("The file exists, it will be re-downloaded")

        for i in range(download_max_nb_try):
            if "png" in self.url:  # Change Fermi-GBM url(if png) to fit format
                self.url = self.url.replace("png", "fit")
            try:
                urlretrieve(self.url, filename)
                break

            except Exception as e:
                logger.error(f"Exception {e == HTTPError}")
                if (
                    i == (download_max_nb_try - 1)
                    or str(e) != "HTTP Error 404: Not Found"
                ):
                    logger.error("Issue to download map from url")
                    traceback.print_exc()
                    if not file_exist:
                        raise
                    else:
                        logger.warning("The existing file will be used")
                else:
                    logger.info(
                        f"Map not available, waiting for {time_wait_retry} before a new attempt"
                    )
                    time.sleep(time_wait_retry)

        return filename

    def getMap(self, mapType):
        if hasattr(self, "simulated_map"):
            if mapType == "prob":
                return self.simulated_map
            else:
                raise ValueError(
                    f"Map type '{mapType}' not available in simulated map mode"
                )

        if self.mode == "gaussian":
            if mapType != "prob":
                raise ValueError("Only 'prob' map type supported in gaussian mode.")
            return self.simulated_map

        if mapType == "prob":
            raw_map = mh.HealpixMap.read_map(
                self.skymap_filename,
                field=self.id_prob - self.offset_column,
                hdu=self.id_hdu_map,
                density=True,
            )
            if not self.prob_density:
                raw_map._data = (
                    raw_map.data * self.unit_prob / raw_map.pixarea()
                ).to_value(u.Unit("sr^-1"))
                raw_map._unit = u.Unit("sr^-1")
            else:
                raw_map._data = (raw_map.data * self.unit_prob).to_value(
                    u.Unit("sr^-1")
                )
        elif mapType == "distMean" and self.has3D:
            raw_map = mh.HealpixMap.read_map(
                self.skymap_filename,
                field=self.id_dist_mean - self.offset_column,
                hdu=self.id_hdu_map,
                density=False,
            )
            raw_map._data = (raw_map.data * self.unit_dist_mean).to_value(u.Unit("Mpc"))
        elif mapType == "distSigma" and self.has3D:
            raw_map = mh.HealpixMap.read_map(
                self.skymap_filename,
                field=self.id_dist_sigma - self.offset_column,
                hdu=self.id_hdu_map,
                density=False,
            )
            raw_map._data = (raw_map.data * self.unit_dist_sigma).to_value(
                u.Unit("Mpc")
            )
        elif mapType == "distNorm" and self.has3D:
            raw_map = mh.HealpixMap.read_map(
                self.skymap_filename,
                field=self.id_dist_norm - self.offset_column,
                hdu=self.id_hdu_map,
                density=False,
            )
            raw_map._data = (raw_map.data * self.unit_dist_norm).to_value(
                u.Unit("Mpc^-2")
            )
        elif not self.has3D and (
            mapType == "distMean" or mapType == "distSigma" or mapType == "distNorm"
        ):
            raise ValueError("No distance information available")
        else:
            raise ValueError("Unknown type of map")

        return raw_map

    def getDistance(self):
        if self.has3D:
            return (
                self.fits_map[self.id_hdu_map].header["DISTMEAN"],
                self.fits_map[self.id_hdu_map].header["DISTSTD"],
            )
        else:
            raise ValueError("No distance information available")
