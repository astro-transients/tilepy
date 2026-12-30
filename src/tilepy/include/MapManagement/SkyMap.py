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
#                            Skymap class                                                        #
##################################################################################################

import astropy.units as u
import healpy as hp
import mhealpy as mh
import numpy as np
from astropy.coordinates import SkyCoord
from ligo.skymap import moc
from scipy.stats import norm

# from progress import report
from tilepy.include.PointingTools import Tools

__all__ = ["SkyMap"]


def _has_fast_resampling(raw_map, nside):
    """
    Tell if `_resample_flat_map` gives what mhealpy does for a map.

    Parameters
    ----------
    raw_map : object
        The map, as given by a reader.
    nside : int
        Resolution the map is requested at.

    Returns
    -------
    bool
        True for the single-resolution density maps of mhealpy, in double
        precision at any resolution and in single precision when no pixels
        have to be merged.

    """

    if (
        not isinstance(raw_map, mh.HealpixMap)
        or raw_map.is_moc
        or not raw_map.density()
        or not hp.isnsideok(nside, nest=True)
    ):
        return False
    dtype = raw_map.data.dtype
    if dtype.kind != "f":
        return False
    # Merged pixels are a sum, that mhealpy rounds in single or in double
    # precision depending on the ordering when the map is in single precision
    return dtype.itemsize == 8 or (dtype.itemsize == 4 and nside >= raw_map.nside)


def _resample_flat_map(data, nside, nest):
    """
    Change the resolution of a single-resolution HEALPix map of densities.

    This gives the values of ``mhealpy.HealpixMap.rasterize`` for the maps
    accepted by `_has_fast_resampling`, without its loop over the pixels: the
    pixels that are split take the value of their parent and the pixels that
    are merged the mean of their children.

    Parameters
    ----------
    data : numpy.ndarray
        Values of the pixels.
    nside : int
        Resolution of the output map, a power of two.
    nest : bool
        True if the pixels are in NESTED ordering, False for RING. The output
        has the same ordering.

    Returns
    -------
    numpy.ndarray
        Values of the pixels at the new resolution.

    """

    nside_in = hp.npix2nside(data.size)
    if nside == nside_in:
        return data.copy()

    # The children of a pixel are consecutive in NESTED ordering only
    data = np.asarray(data, dtype=np.float64)
    if not nest:
        data = hp.reorder(data, r2n=True)

    if nside > nside_in:
        resampled = np.repeat(data, (nside // nside_in) ** 2)
    else:
        nb_children = (nside_in // nside) ** 2
        children = data.reshape(-1, nb_children)
        resampled = np.empty(children.shape[0])
        # The children are added one after the other starting from zero, as
        # mhealpy does: the pairwise summation of numpy.sum rounds
        # differently. A few thousand pixels at a time, to keep the running
        # sums small in memory.
        step = max(1, 2**18 // nb_children)
        for start in range(0, resampled.size, step):
            running_sums = np.add.accumulate(children[start : start + step], axis=1)
            resampled[start : start + step] = 0.0 + running_sums[:, -1]
        resampled /= nb_children

    if not nest:
        resampled = hp.reorder(resampled, n2r=True)
    return resampled


class SkyMap:
    """
    Representation and utility methods for gravitational-wave localization sky maps.

    This class handles both 2D (probability density) and 3D (distance) sky maps,
    provides area and pixel selection utilities, manages rasterization and
    caching, and can compute probabilities for galaxies in a catalog.
    """

    def __init__(self, obspar, mapReader):
        """
        Initialize the SkyMap object.

        Parameters
        ----------
        obspar : object
            Observation parameters.
        mapReader : object
            Interface for sky map data.

        """
        self.raw_map_prob_density = mapReader.getMap("prob")
        self.scheme = self.raw_map_prob_density.scheme
        self.is_nested = self.raw_map_prob_density.is_nested
        if obspar.algorithm == "2D":
            self.is3D = False
        else:
            self.is3D = self.determine3D(obspar, mapReader)
        self.mode = getattr(obspar, "mode", None)

        if self.is3D:
            self.raw_map_dist_mean = mapReader.getMap("distMean")
            self.raw_map_dist_sigma = mapReader.getMap("distSigma")
            self.raw_map_dist_norm = mapReader.getMap("distNorm")

        # The maps are held here from now on: the reader does not have to
        # keep the table it read them from
        clear_cache = getattr(mapReader, "clearCache", None)
        if clear_cache is not None:
            clear_cache()

        self.minimumProbCutForGalaxyCatalog = obspar.minimumProbCutForCatalogue
        self.rasterized_map_cache = {}
        self.pix_id_area_cache = {}

    def determine3D(self, obspar, mapReader):
        """
        Decide whether the sky map should be treated as 3D.

        Checks map properties and observation parameters to set 3D usage.

        Parameters
        ----------
        obspar : object
            Observation parameters.
        mapReader : object
            Map reading interface.

        Returns
        -------
        is3D : bool
            True if 3D mode is used, False otherwise.

        """

        is3D = True
        if mapReader.has3D:
            dist_mean, dist_std = mapReader.getDistance()
            if dist_mean + 2 * dist_std > obspar.distCut:
                is3D = False

            pix_maximum = np.argmax(self.raw_map_prob_density.data)
            lon, lat = self.raw_map_prob_density.pix2ang(pix_maximum, lonlat=True)
            coordinate = SkyCoord(ra=lon * u.deg, dec=lat * u.deg)
            if Tools.GalacticPlaneBorder(coordinate):
                is3D = False
        else:
            is3D = False
        return is3D

    def getPixIdArea(self, fraction_localisation, nside=None):
        """
        Return pixel indices covering a specified localization probability.

        Selects pixels, ordered by probability, until the given
        `fraction_localisation` of the total probability is included.

        Parameters
        ----------
        fraction_localisation : float
            Probability threshold (e.g., 0.9 for 90% localization).
        nside : int or None, optional
            HEALPix nside to use for rasterization (default: None).

        Returns
        -------
        pix_id : ndarray of int
            Pixel indices containing the requested probability fraction.

        """

        cache_line = (
            f"{fraction_localisation}_raw"
            if nside is None
            else f"{fraction_localisation}_{nside}_{self.scheme}"
        )
        if cache_line in self.pix_id_area_cache:
            return self.pix_id_area_cache[cache_line]

        if nside is None:
            sorted_pixel_id = np.flipud(np.argsort(self.raw_map_prob_density.data))
            prob_sorted = (
                self.raw_map_prob_density[sorted_pixel_id]
                * self.raw_map_prob_density.pixarea(sorted_pixel_id)
            ).value
        else:
            prob = self.getMap("prob", nside=nside)
            sorted_pixel_id = np.flipud(np.argsort(prob))
            prob_sorted = prob[sorted_pixel_id]
        summed_probability = np.cumsum(prob_sorted)

        self.pix_id_area_cache[cache_line] = sorted_pixel_id[
            summed_probability <= fraction_localisation
        ]

        return self.pix_id_area_cache[cache_line]

    def getArea(self, fraction_localisation):
        area_vals = self.raw_map_prob_density.pixarea(
            self.getPixIdArea(fraction_localisation, None)
        )
        return np.sum(area_vals.to(u.deg * u.deg))

    def getMap(self, mapType, nside):
        """
        Get a rasterized map of the specified type and pixelization.

        Parameters
        ----------
        mapType : str
            Type of map ('prob_density', 'prob', 'coordinate').
        nside : int
            Desired HEALPix nside resolution.

        Returns
        -------
        The requested map: a pixel array for 'prob' or 'prob_density', or an array of sky coordinates for 'coordinate'.

        Raises
        ------
        Exception
            If `mapType` is not recognized.

        """

        cache_entry = mapType + "_" + str(nside) + "_" + self.scheme

        if cache_entry in self.rasterized_map_cache:
            return self.rasterized_map_cache[cache_entry]

        if mapType == "prob_density":
            output_scheme = "NESTED" if self.is_nested else "RING"
            raw_map = self.raw_map_prob_density

            if getattr(raw_map, "is_moc", False):
                # ligo.skymap rasterizes NUNIQ probability densities directly
                # to the fixed-order NESTED grid used by the tiling algorithm.
                moc_data = np.empty(
                    raw_map.npix,
                    dtype=[("UNIQ", np.int64), ("PROBDENSITY", np.float64)],
                )
                moc_data["UNIQ"] = raw_map.uniq
                moc_data["PROBDENSITY"] = raw_map.data
                self.rasterized_map_cache[cache_entry] = moc.rasterize(
                    moc_data, order=hp.nside2order(nside)
                )["PROBDENSITY"]
            # mhealpy rasterizes single-resolution maps with a Python loop
            # over the pixels, which takes from a tenth of a second to a
            # minute for the maps of the alerts. The same values are
            # computed with numpy.
            elif _has_fast_resampling(raw_map, nside):
                self.rasterized_map_cache[cache_entry] = _resample_flat_map(
                    raw_map.data, nside, nest=raw_map.is_nested
                )
            else:
                self.rasterized_map_cache[cache_entry] = raw_map.rasterize(
                    nside=nside, scheme=output_scheme
                ).data
        elif mapType == "prob":
            self.rasterized_map_cache[cache_entry] = self.getMap(
                "prob_density", nside
            ) * hp.nside2pixarea(nside)
        elif mapType == "coordinate":
            npix = hp.nside2npix(nside)
            id_pix = np.arange(npix)
            lon, lat = hp.pix2ang(nside, id_pix, nest=self.is_nested, lonlat=True)
            self.rasterized_map_cache[cache_entry] = SkyCoord(
                ra=lon * u.deg, dec=lat * u.deg
            )
        else:
            raise ValueError("Unknown type of map")

        return self.rasterized_map_cache[cache_entry]

    def getMaximumProbabilityCoordinates(self, obspar=None):
        """
        Returns the sky coordinates (RA, Dec) of the highest-probability pixel
        in the raw probability density map.
        """
        if obspar is not None and getattr(obspar, "mode", None) == "gaussian":
            maxCoord = SkyCoord(
                ra=obspar.raSource * u.deg, dec=obspar.decSource * u.deg
            )
        else:
            ipix_max = np.argmax(self.raw_map_prob_density.data)
            lon, lat = self.raw_map_prob_density.pix2ang(ipix_max, lonlat=True)
            maxCoord = SkyCoord(ra=lon * u.deg, dec=lat * u.deg)
        return maxCoord

    def computeGalaxyProbability(self, galaxyCatalog, mangrove=False):
        """
        Compute localization probability for each galaxy in a catalog.

        Adds a column `dp_dV` to the input table with the probability
        density at each galaxy's position (and distance if in 3D).

        The density per steradian is multiplied by a solid angle that is the
        same for all galaxies, the area of the smallest pixel of the map. For
        a fixed-resolution map this is the probability of the pixel of the
        galaxy. For a multi-order map it is not: the area of the pixel of
        each galaxy must not be used there, because it grows by factors of 4
        where the map is coarse, i.e. where the density is low, and would
        give the galaxies far from the maximum weights that are much too
        large.

        Parameters
        ----------
        galaxyCatalog : astropy.table.Table or pandas.DataFrame
            Table of galaxies with 'RAJ2000', 'DEJ2000', and 'Dist' columns.
        mangrove : bool, optional
            Flag to use the mangrove method of weighting by the mass of the host galaxy.

        Returns
        -------
        galaxyCatalog : same type as input
            Input table with additional 'dp_dV' probability column.

        """

        # Identify the pixel associated to each galaxy
        ra = galaxyCatalog["RAJ2000"]
        dec = galaxyCatalog["DEJ2000"]
        dist = galaxyCatalog["Dist"]
        theta = 0.5 * np.pi - np.deg2rad(dec)
        phi = np.deg2rad(ra)
        pix_id = self.raw_map_prob_density.ang2pix(theta, phi)

        # Compute the probability associated to each galaxy
        reference_area = self._smallestPixelArea()
        if self.is3D:
            galaxyCatalog["dp_dV"] = (
                self.raw_map_prob_density[pix_id]
                * self.raw_map_dist_norm[pix_id]
                * norm(
                    self.raw_map_dist_mean[pix_id], self.raw_map_dist_sigma[pix_id]
                ).pdf(dist)
                * reference_area
            )
        else:
            galaxyCatalog["dp_dV"] = self.raw_map_prob_density[pix_id] * reference_area

        return galaxyCatalog

    def _smallestPixelArea(self):
        """
        Area of the smallest pixel of the raw map, as given by the map (a
        solid angle in steradian).
        """
        raw_map = self.raw_map_prob_density
        if getattr(raw_map, "is_moc", False):
            return raw_map.pixarea().min()
        # All the pixels of a fixed-resolution map have the same area
        return raw_map.pixarea(np.array([0]))[0]
