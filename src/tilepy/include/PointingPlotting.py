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
#                        Various plotting tools to obtain plots with the scheduling              #
##################################################################################################

import datetime
import logging
from pathlib import Path

import astropy.coordinates as co
import healpy as hp
import ligo.skymap.io.fits as lf
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import six
from astropy import units as u
from astropy.coordinates import SkyCoord
from six.moves import configparser

from .PointingTools import TransformRADec

if six.PY2:
    ConfigParser = configparser.SafeConfigParser
else:
    ConfigParser = configparser.ConfigParser

import matplotlib.colors as mcolors
import matplotlib.dates as mdates
from matplotlib.patches import Circle

__all__ = [
    "LoadPointings",
    "LoadPointingsGAL",
    "LoadPointingsGW",
    "PlotAccRegion",
    "PlotPointings",
    "PlotPointingsTogether",
    "PlotPointings_Pretty",
    "PointingPlotting",
    "PointingPlottingGWCTA",
]

logger = logging.getLogger(__name__)
logger.addHandler(logging.StreamHandler())
logger.setLevel(logging.INFO)


Colors = [
    "b",
    "m",
    "y",
    "c",
    "g",
    "w",
    "k",
    "c",
    "b",
    "c",
    "m",
    "b",
    "g",
    "y",
    "b",
    "c",
    "m",
    "b",
    "g",
    "y",
    "b",
    "c",
    "m",
    "b",
    "b",
    "m",
    "y",
    "c",
    "g",
    "w",
    "k",
    "c",
    "b",
    "c",
    "m",
    "b",
    "g",
    "y",
    "b",
    "c",
    "m",
    "b",
    "g",
    "y",
    "b",
    "c",
    "m",
    "b",
    "b",
    "m",
    "y",
    "c",
    "g",
    "w",
    "k",
    "c",
    "b",
    "c",
    "m",
    "b",
    "g",
    "y",
    "b",
    "c",
    "m",
    "b",
    "g",
    "y",
    "b",
    "c",
    "m",
    "b",
    "b",
    "m",
    "y",
    "c",
    "g",
    "w",
    "k",
    "c",
    "b",
    "c",
    "m",
    "b",
    "g",
    "y",
    "b",
    "c",
    "m",
    "b",
    "g",
    "y",
    "b",
    "m",
    "y",
    "c",
    "g",
    "w",
    "k",
    "c",
    "b",
    "c",
    "m",
    "b",
    "g",
    "y",
    "b",
    "c",
    "m",
    "b",
    "g",
    "y",
]


def LoadPointingsGW(tpointingFile):
    logger.info(f"Loading pointings from {tpointingFile}")

    time1, time2, ra, dec = np.genfromtxt(
        tpointingFile,
        usecols=(0, 1, 2, 3),
        dtype="str",
        skip_header=1,
        delimiter=" ",
        unpack=True,
    )

    time1 = np.atleast_1d(time1)
    time2 = np.atleast_1d(time2)
    ra = np.atleast_1d(ra)
    dec = np.atleast_1d(dec)

    time = []
    for i, t1 in enumerate(time1):
        time.append(t1.split('"')[1] + " " + time2[i].split('"')[0])

    ra = ra.astype(float)
    dec = dec.astype(float)
    coordinates = co.SkyCoord(ra, dec, frame="icrs", unit=(u.deg, u.deg))
    pgw = np.genfromtxt(
        tpointingFile, usecols=4, skip_header=1, delimiter=" ", unpack=True
    )
    pgw = np.atleast_1d(pgw)
    return time, coordinates, pgw


def LoadPointingsGAL(tpointingFile):
    logger.info(f"Loading pointings from {tpointingFile}")
    time1, time2, ra, dec, Pgw, Pgal = np.genfromtxt(
        tpointingFile,
        usecols=(0, 1, 2, 3, 4, 5),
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
        try:
            time.append((t1 + " " + time2[i]).split('"')[1])
        except IndexError:
            time.append((t1 + " " + time2).split('"')[1])
            break
    coordinates = TransformRADec(ra, dec)
    Pgw = Pgw.astype(float)
    Pgal = Pgal.astype(float)
    return time, coordinates, Pgw, Pgal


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


def PointingPlotting(
    prob, is_nested, obspar, name, dirName, PointingsFile1, ObsArray, gal
):
    npix = len(prob)
    nside = hp.npix2nside(npix)

    ObservationTimearray1, Coordinates1, Probarray1 = LoadPointingsGW(PointingsFile1)

    Probarray1 = np.atleast_1d(Probarray1)

    logger.info("----------   PLOTTING THE SCHEDULING   ----------")
    logger.info(
        f"Total covered probability with the scheduled tiles is PGW= {sum(Probarray1):.5f}"
    )
    converted_time1 = []
    for i, time1 in enumerate(ObservationTimearray1):
        try:
            converted_time1.append(
                datetime.datetime.strptime(time1, "%Y-%m-%d %H:%M:%S.%f")
            )
        except ValueError:
            try:
                converted_time1.append(
                    datetime.datetime.strptime(time1, "%Y-%m-%d %H:%M:%S.%f ")
                )
            except ValueError:
                try:
                    converted_time1.append(
                        datetime.datetime.strptime(time1, "%Y-%m-%d %H:%M:%S")
                    )
                except ValueError:
                    converted_time1.append(time1)

    PlotPointings(
        prob,
        is_nested,
        converted_time1,
        Coordinates1,
        sum(Probarray1),
        nside,
        obspar,
        name,
        dirName,
        ObsArray,
    )
    PlotPointings_Pretty(prob, is_nested, name, PointingsFile1, dirName, obspar, gal)


def PlotPointings(
    prob,
    is_nested,
    time,
    targetCoord,
    Totalprob,
    nside,
    obspar,
    name,
    dirName,
    ObsArray,
):
    FOV = obspar.FOV
    maxzenith = obspar.maxZenith
    doPlot = obspar.doPlot

    if doPlot:
        observatory = obspar.location

        dirName = Path(f"{dirName}/Pointing_Plotting_{ObsArray}")
        if not dirName.exists():
            dirName.mkdir(parents=True)

        time_string = f"{time[0].year}-{time[0].month}-{time[0].day} {time[0].hour}:{time[0].minute}:{time[0].second}"

        hp.mollview(
            prob,
            rot=[180, 0],
            coord="C",
            title=f"GW prob map (Equatorial) + {name} {Totalprob * 100:g} {time_string} UTC",
            nest=is_nested,
        )
        hp.graticule()

        theta = np.random.rand(400) * 360
        tarcoordra = np.empty(400)
        tarcoorddec = np.empty(400)
        Fov_array = np.empty(400)
        Fov_array.fill(FOV)

        for j in range(len(targetCoord.ra)):
            tarcoordra.fill(targetCoord[j].ra.deg)
            tarcoorddec.fill(targetCoord[j].dec.deg)
            racoord = tarcoordra + Fov_array * np.cos(theta)
            deccoord = tarcoorddec + Fov_array * np.sin(theta)
            hp.visufunc.projscatter(
                racoord, deccoord, lonlat=True, marker=".", color=Colors[j], coord="C"
            )

            # Plotting the visibility of the instrument as specified in the config
            altcoord = np.empty(1000)
            altcoord.fill(90 - maxzenith)
            azcoord = np.random.rand(1000) * 360
            RandomCoord = SkyCoord(
                azcoord,
                altcoord,
                frame="altaz",
                unit=(u.deg, u.deg),
                obstime=time[j],
                location=observatory,
            )
            RandomCoord_radec = RandomCoord.transform_to("icrs")
            hp.visufunc.projscatter(
                RandomCoord_radec.ra.deg,
                RandomCoord_radec.dec.deg,
                marker=".",
                color="b",
                lonlat=True,
            )
            plt.savefig(f"{dirName}/Pointings{j}.png")


def PlotPointingsTogether(
    prob, is_nested, targetCoord1, targetCoord2, FOV1, FOV2, plotType, doPlot=True
):
    if doPlot:
        if plotType == "gnomonic":
            hp.gnomview(
                prob,
                xsize=1000,
                ysize=1000,
                rot=[targetCoord1[0].ra.deg, targetCoord1[0].dec.deg],
                reso=1.0,
                nest=is_nested,
            )
        if plotType == "mollweide":
            hp.mollview(
                prob, title="GW prob map (Equatorial)", coord="C", nest=is_nested
            )
        hp.graticule()

        hp.visufunc.projscatter(
            targetCoord1.ra.deg,
            targetCoord1.dec.deg,
            lonlat=True,
            marker=".",
            color=Colors[4],
        )
        hp.visufunc.projscatter(
            targetCoord2.ra.deg,
            targetCoord2.dec.deg,
            lonlat=True,
            marker=".",
            color=Colors[5],
        )

        npoints = 400
        Fov_array1 = np.empty(npoints)
        Fov_array1.fill(FOV1)

        theta = np.random.rand(npoints) * 360
        tarcoordra1 = np.empty(npoints)

        tarcoorddec1 = np.empty(npoints)
        for j in range(len(targetCoord1.ra)):
            tarcoordra1.fill(targetCoord1[j].ra.deg)
            tarcoorddec1.fill(targetCoord1[j].dec.deg)
            racoord1 = tarcoordra1 + Fov_array1 * np.cos(theta)
            deccoord1 = tarcoorddec1 + Fov_array1 * np.sin(theta)
            hp.visufunc.projscatter(
                racoord1, deccoord1, lonlat=True, marker=".", color=Colors[2]
            )
            hp.projtext(
                targetCoord1[j].ra,
                targetCoord1[j].dec,
                str(j),
                lonlat=True,
                color=Colors[1],
            )

        Fov_array2 = np.empty(npoints)
        Fov_array2.fill(FOV2)
        tarcoordra2 = np.empty(npoints)

        tarcoorddec2 = np.empty(npoints)
        for j in range(len(targetCoord2.ra)):
            tarcoordra2.fill(targetCoord2[j].ra.deg)
            tarcoorddec2.fill(targetCoord2[j].dec.deg)
            racoord2 = tarcoordra2 + Fov_array2 * np.cos(theta)
            deccoord2 = tarcoorddec2 + Fov_array2 * np.sin(theta)
            hp.visufunc.projscatter(
                racoord2, deccoord2, lonlat=True, marker=".", color=Colors[1]
            )
            hp.projtext(
                targetCoord2[j].ra,
                targetCoord2[j].dec,
                str(j),
                lonlat=True,
                color=Colors[2],
            )


def PointingPlottingGWCTA(filename, ID, outDir, SuggestedPointings, obspar):
    logger.info("\n-------------------   PLOTTING SCHEDULE   --------------------\n")

    UseObs = obspar.obs_name
    FOV = obspar.FOV
    # Mask table if necessary
    maskClean = SuggestedPointings["ObsInfo"] == "True"
    SuggestedPointingsC = SuggestedPointings[maskClean]
    SuggestedPointingsC.remove_column("ObsInfo")

    skymap_OD, meta_info = lf.read_sky_map(filename)
    prob = skymap_OD[0]

    if meta_info["nest"]:
        is_nested = True
    else:
        is_nested = False

    # ObservationTimearray, Coordinates, Probarray = LoadPointingsGW(SuggestedPointings)
    ObservationTimearray = SuggestedPointingsC["Time[UTC]"]
    Coordinates = SkyCoord(
        SuggestedPointingsC["RA[deg]"],
        SuggestedPointingsC["DEC[deg]"],
        frame="icrs",
        unit=(u.deg, u.deg),
    )
    Probarray = SuggestedPointingsC["PGW"]
    # making sure to have an array on which we can call the sum() function
    Probarray = np.atleast_1d(Probarray)

    logger.info("----------   BUILDING A MAP   ----------")
    logger.info(f"Total probability of map 1 that maximises PGW= {sum(Probarray):.5f}")

    converted_time = []
    for _, time in enumerate(ObservationTimearray):
        try:
            converted_time.append(
                datetime.datetime.strptime(time, "%Y-%m-%d %H:%M:%S.%f")
            )
        except ValueError:
            try:
                converted_time.append(
                    datetime.datetime.strptime(time, "%Y-%m-%d %H:%M:%S.%f ")
                )
            except ValueError:
                converted_time.append(
                    datetime.datetime.strptime(time, "%Y-%m-%d %H:%M:%S")
                )

    dirName = Path(f"{outDir}/Pointing_Plotting_{UseObs}/{ID}")
    if not dirName.exists():
        dirName.mkdir(parents=True)

    converted_time_string = f"{converted_time[0].year}-{converted_time[0].month}-{converted_time[0].day} {converted_time[0].hour}:{converted_time[0].minute}:{converted_time[0].second}"

    hp.mollview(
        prob,
        rot=[180, 0],
        coord="C",
        title=f"GW prob map (Equatorial) + {ID!s} {sum(Probarray) * 100:g} {converted_time_string} UTC",
        nest=is_nested,
    )
    hp.graticule()
    # plt.show()
    theta = np.random.rand(400) * 360
    tarcoordra = np.empty(400)
    tarcoorddec = np.empty(400)
    Fov_array = np.empty(400)
    Fov_array.fill(FOV)

    for j in range(len(Coordinates.ra)):
        tarcoordra.fill(Coordinates[j].ra.deg)
        tarcoorddec.fill(Coordinates[j].dec.deg)
        racoord = tarcoordra + Fov_array * np.cos(theta)
        deccoord = tarcoorddec + Fov_array * np.sin(theta)
        hp.visufunc.projscatter(
            racoord, deccoord, lonlat=True, marker=".", color=Colors[1], coord="C"
        )
        # plt.show()
    plt.savefig(f"{dirName}/Pointings.png")

    # dist = cat['Dist']
    # hp.visufunc.projscatter(cat['RAJ2000'][dist < 200], cat['DEJ2000'][dist < 200], lonlat=True, marker='.',color='g', linewidth=0.1, coord='C')


def PlotPointings_Pretty(
    filename,
    is_nested,
    name,
    PointingsFile1,
    dirName,
    obspar,
    gal,
    centerMap=None,
    radiusMap=None,
    colorspar=None,
):
    try:
        ragal = gal["RAJ2000"]
        decgal = gal["DEJ2000"]
        galprob = gal["dp_dV"]
        logger.info("Plotting galaxies")
    except Exception as e:  # noqa: BLE001
        logger.error(f"{e}: no galaxies given")
    # Read the pointings file
    tpointingFile = PointingsFile1
    try:
        _time1, _time2, ra, dec, pgw, pgal, _Round, nametel, _duration, fov = (
            np.genfromtxt(
                tpointingFile,
                usecols=(0, 1, 2, 3, 4, 5, 6, 7, 8, 9),
                skip_header=1,
                delimiter=" ",
                unpack=True,
                dtype="str",
            )
        )  # ra, dec in degrees
    except Exception:  # noqa: BLE001
        try:
            _time1, _time2, ra, dec, pgw, _Round, nametel, _duration, fov = (
                np.genfromtxt(
                    tpointingFile,
                    usecols=(0, 1, 2, 3, 4, 5, 6, 7, 8),
                    skip_header=1,
                    delimiter=" ",
                    unpack=True,
                    dtype="str",
                )
            )  # ra, dec in degrees
            pgal = pgw
        except Exception:  # noqa: BLE001
            try:
                _time1, _time2, ra, dec, pgw, pgal, _Round, nametel, _duration, fov = (
                    np.genfromtxt(
                        tpointingFile,
                        usecols=(0, 1, 2, 3, 4, 5, 6, 7, 8, 9),
                        skip_header=1,
                        delimiter=" ",
                        unpack=True,
                        dtype="str",
                    )
                )  # ra, dec in degrees
            except Exception:  # noqa: BLE001
                _time1, _time2, ra, dec, pgw, _Round, nametel, _duration, fov = (
                    np.genfromtxt(
                        tpointingFile,
                        usecols=(0, 1, 2, 3, 4, 5, 6, 7, 8),
                        skip_header=1,
                        delimiter=" ",
                        unpack=True,
                        dtype="str",
                    )
                )  # ra, dec in degrees
                pgal = pgw

    # print(time1, time2)

    ra = np.atleast_1d(ra)
    dec = np.atleast_1d(dec)
    fov = np.atleast_1d(fov)
    nametel = np.atleast_1d(nametel)
    ra = ra.astype(float)
    dec = dec.astype(float)
    pgw = pgw.astype(float)
    pgal = pgal.astype(float)
    fov = fov.astype(float)

    if centerMap is None:
        center = SkyCoord(ra[0], dec[0], unit="deg", frame="icrs")
    else:
        center = centerMap

    if radiusMap is None:
        radius = "20 deg"
    else:
        radius = radiusMap

    center_str = f"{center.ra.deg:.2f}d {center.dec.deg:.2f}d"

    import ligo.skymap.plot  # noqa: F401

    # start preparing figure and inset figure
    fig = plt.figure(figsize=(9, 6))

    ax = plt.axes(
        [0.1, 0.1, 0.4, 0.4], projection="astro degrees globe", center=center_str
    )

    ax_inset = plt.axes(
        [0.5, 0.1, 0.45, 0.45],
        projection="astro degrees zoom",
        center=center_str,
        radius=radius,
    )

    for key in ["ra", "dec"]:
        ax_inset.coords[key].set_ticklabel_visible(True)
        ax_inset.coords[key].set_ticks_visible(True)

    ax.grid()
    ax_inset.grid()
    ax.mark_inset_axes(ax_inset)
    ax_inset.set_xlabel("RA (J2000)")
    ax_inset.set_ylabel("Dec (J2000)")

    ax.imshow_hpx(filename, cmap="cylon", nested=is_nested)

    try:
        vmin_value = np.min(galprob)
        vmax_value = np.max(galprob)
    except Exception:  # noqa: BLE001
        vmin_value = 0.000001
        vmax_value = 0.00001

    try:
        norm = mcolors.Normalize(vmin=vmin_value, vmax=vmax_value)
        sc_inset = ax_inset.scatter(
            ragal,
            decgal,
            c=galprob,
            transform=ax_inset.get_transform("icrs"),
            alpha=0.5,
            s=0.1,
            norm=norm,
        )
        cbar_inset = plt.colorbar(sc_inset, ax=ax_inset)
        cbar_inset.set_label("Galaxy probability density")
    except Exception as e:  # noqa: BLE001
        logger.error(f"{e}: no galaxies given for plot 2")

    unique_obs_names = np.unique(nametel)
    if colorspar is None:
        colors1 = plt.get_cmap("tab10", len(unique_obs_names))
        obs_name_to_color = {
            name: colors1(i) for i, name in enumerate(unique_obs_names)
        }
    else:
        colors1 = colorspar
        obs_name_to_color = {
            name: colors1[i] for i, name in enumerate(unique_obs_names)
        }

    pos = ax_inset.imshow_hpx(filename, cmap="cylon", nested=is_nested)

    for i in range(len(ra)):
        obs_name = nametel[i]
        color1 = obs_name_to_color[obs_name]

        circle_patch = Circle(
            (ra[i], dec[i]),
            fov[i],
            edgecolor=color1,
            facecolor="None",
            transform=ax_inset.get_transform("icrs"),
            alpha=1,
        )
        ax_inset.add_patch(circle_patch)

    # Step 6: Create a legend with unique labels
    unique_labels = {}
    for obs_name, color in obs_name_to_color.items():
        unique_labels[color] = obs_name

    handles = []
    for color, label in unique_labels.items():
        handles.append(mpatches.Patch(color=color, label=label))

    plt.legend(handles=handles, loc="best")

    ax.mark_inset_axes(ax_inset)
    ax.connect_inset_axes(ax_inset, loc="lower left")
    ax.connect_inset_axes(ax_inset, loc="upper left")

    cbar = fig.colorbar(pos, ax=ax, location="left", fraction=0.046, pad=0.05)
    cbar.formatter.set_powerlimits((0, 0))
    # to get 10^3 instead of 1e3
    cbar.formatter.set_useMathText(True)
    cbar.set_label("Map probability density", color="black", fontsize=9)
    plt.savefig(f"{dirName}/Plot_PrettyMap_{name}.png", dpi=300, bbox_inches="tight")
    plt.close()


def plot_pixel_availability_healpix(dirName, pixels_by_time, times, nside):
    path = Path(f"{dirName}/Occ_Space_Obs")
    if not path.exists():
        path.mkdir(parents=True)

    fig = plt.figure(figsize=(10, 7))
    ax = fig.add_subplot(111, projection="3d")

    # Construct arrays with the dimensions for the 16 bars.
    dx = dy = dz = 0.1

    time_float = mdates.date2num(times)
    for i in range(len(pixels_by_time)):
        theta, phi = hp.pix2ang(nside, pixels_by_time[i])
        ra = np.rad2deg(phi)
        dec = np.rad2deg(0.5 * np.pi - theta)
        radec = co.SkyCoord(ra, dec, frame="icrs", unit=(u.deg, u.deg))

        ax.bar3d(
            radec.ra.deg, radec.dec.deg, time_float[i], dx, dy, dz, zsort="average"
        )

    ax.set_xlabel("RA (deg)")
    ax.set_ylabel("Dec (deg)")
    ax.set_zlabel("Time")
    ax.set_title("HEALPix Pixel Availability Wireframe")

    ax.zaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d\n%H:%M"))
    plt.savefig(f"{path}/Occ_Pointing_Times_Vis.png")
    plt.close()


def PlotAccRegion(skymap, dirName, reducedNside, Occultedpixels, first_values):
    prob = skymap.getMap("prob", reducedNside)

    path = Path(f"{dirName}/Occ_Space_Obs")
    if not path.exists():
        path.mkdir(parents=True)

    if len(first_values) > 0:
        center = (first_values["PIXRA"][0], first_values["PIXDEC"][0])
    else:
        # No position can be observed at all times: centre on the map maximum
        theta, phi = hp.pix2ang(reducedNside, np.argmax(prob), nest=skymap.is_nested)
        center = (np.rad2deg(phi), 90.0 - np.rad2deg(theta))

    # mpl.rcParams.update({'font.size':14})
    # hp.mollview(prob)
    hp.gnomview(
        prob,
        rot=center,
        xsize=500,
        ysize=500,
        nest=skymap.is_nested,
    )
    hp.graticule()
    try:
        tt, pp = hp.pix2ang(reducedNside, Occultedpixels, nest=skymap.is_nested)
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
        logger.error(f"{e}: no occulted pix.")

    hp.visufunc.projscatter(
        first_values["PIXRA"],
        first_values["PIXDEC"],
        marker=".",
        color="b",
        lonlat=True,
        coord="C",
    )
    plt.savefig(f"{path}/Occ_Pointing.png", bbox_inches="tight")
    plt.close()
