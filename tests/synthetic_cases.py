"""Synthetic, offline inputs for the scheduler regression tests and benchmarks.

Everything here is generated from fixed seeds: an elongated 2D/3D sky map, a
galaxy catalogue in the GLADE+ HDF5 layout, configuration files for ground,
grid and space observatories and a TLE file for a satellite on a Swift-like
orbit. No network access and no catalogue download are needed.

The same cases are used by ``tests/test_SchedulerRegression.py`` (small sizes,
compared with reference schedules) and ``benchmarks/bench_schedulers.py``
(larger sizes, timed).
"""

import datetime
from pathlib import Path

import healpy as hp
import numpy as np
import tables

from tilepy.include.CampaignDefinition import ObservationParameters
from tilepy.include.MapManagement.MapReader import create_map_reader
from tilepy.include.MapManagement.SkyMap import SkyMap
from tilepy.include.TilingDetermination import (
    GetBestTiles2D,
    GetBestTiles3D,
    PGalinFoV,
    PGalinFoV_NObs,
    PGalinFoV_Space_NObs,
    PGWinFoV,
    PGWinFoV_NObs,
    PGWinFoV_Space_NObs,
)

REPO_ROOT = Path(__file__).resolve().parent.parent

# Centre of the synthetic localisation. It is dark and well above the horizon
# from La Palma at OBS_TIME.
SOURCE_RA, SOURCE_DEC = 240.0, 20.0
OBS_TIME = datetime.datetime(2024, 6, 16, 2, 30, 0)
# First quarter Moon, up in the evening ~60 deg away from the source
GREY_TIME = datetime.datetime(2024, 6, 14, 22, 30, 0)
# New Moon; dark at both sites, the source is west of the meridian at SITE-A
# and east of it at SITE-B
NOBS_TIME = datetime.datetime(2024, 7, 6, 0, 0, 0)
# The source is not occulted by the Earth for the satellite during 30 minutes
SPACE_TIME = datetime.datetime(2024, 6, 16, 2, 27, 0)

SITE_A = {"name": "SITE-A", "lat": 28.75, "lon": -17.5, "height": 2200}
SITE_B = {"name": "SITE-B", "lat": -24.68, "lon": -70.32, "height": 2150}

CONFIG = """[observatory]
name = {name}
lat = {lat}
lon = {lon}
height = {height}
base = {base}
stationsurl = {stationsurl}
[visibility]
sunDown = {sunDown}
moonDown = {moonDown}
EarthDown = {EarthDown}
moonGrey = 65
moonPhase = 60
minMoonSourceSeparation = {minMoonSourceSeparation}
maxMoonSourceSeparation = {maxMoonSourceSeparation}
SAAThreshold = {SAAThreshold}
[operations]
maxZenith = {maxZenith}
FOV = {FOV}
maxRuns = {maxRuns}
maxNights = 1
duration = {duration}
minDuration = 10
useGreytime = {useGreytime}
numberSides = {numberSides}
[tiling]
minimumProbCutforCatalogue = {minimumProbCutForCatalogue}
minProbcut = {minProbcut}
distCut = 500
doPlot = {doPlot}
secondRound = {secondRound}
zenithWeighting = 0.75
percentageMOC = 0.90
reducedNside = {reducedNside}
HRnside = {HRnside}
mangrove = False
algorithm = {algorithm}
strategy = {strategy}
doRank = {doRank}
alphaR = 0.9
betaR = 0.2
countPrevious = {countPrevious}
countSubtractedPointingsOutside = False
[general]
downloadMaxRetry = 0
downloadWaitPeriodRetry = 1
"""

CONFIG_DEFAULTS = {
    **SITE_A,
    "base": "ground",
    "stationsurl": "none",
    "sunDown": -18,
    "moonDown": -0.5,
    "EarthDown": 28,
    "minMoonSourceSeparation": 30,
    "maxMoonSourceSeparation": 145,
    "SAAThreshold": 25000,
    "maxZenith": 70,
    "FOV": 2.0,
    "maxRuns": 20,
    "duration": 15,
    "useGreytime": False,
    "numberSides": 0,
    "minimumProbCutForCatalogue": 0.01,
    "minProbcut": 0.005,
    "secondRound": False,
    "reducedNside": 128,
    "HRnside": 512,
    "algorithm": "2D",
    "strategy": "integrated",
    "countPrevious": False,
    "doPlot": False,
    "doRank": False,
}


def write_config(path, **overrides):
    """Write an observatory configuration file and return its path."""
    path = Path(path)
    path.write_text(CONFIG.format(**{**CONFIG_DEFAULTS, **overrides}))
    return path


def elongated_probability(nside, sigma_major, sigma_minor, angle=30.0):
    """
    An elongated Gaussian centred on the source, in NESTED ordering.

    The shape is closer to a real GW or GRB localisation than a round blob:
    the region is long compared to the field of view in one direction only.
    """
    npix = hp.nside2npix(nside)
    vec = np.array(hp.pix2vec(nside, np.arange(npix), nest=True)).T
    centre = hp.ang2vec(SOURCE_RA, SOURCE_DEC, lonlat=True)

    ra, dec = np.radians(SOURCE_RA), np.radians(SOURCE_DEC)
    east = np.array([-np.sin(ra), np.cos(ra), 0.0])
    north = np.array(
        [-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)]
    )
    x, y = np.degrees(vec @ east), np.degrees(vec @ north)
    cosa, sina = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    major, minor = x * cosa + y * sina, -x * sina + y * cosa

    prob = np.exp(-0.5 * ((major / sigma_major) ** 2 + (minor / sigma_minor) ** 2))
    prob[vec @ centre <= 0] = 0.0
    return prob / prob.sum()


def write_skymap(path, nside=128, sigma_major=12.0, sigma_minor=2.5, is3D=False):
    """Write a flat NESTED HEALPix map, with distance layers if ``is3D``."""
    prob = elongated_probability(nside, sigma_major, sigma_minor)
    npix = prob.size
    if is3D:
        maps = [prob, np.full(npix, 100.0), np.full(npix, 20.0), np.full(npix, 1e-4)]
        names = ["PROB", "DISTMU", "DISTSIGMA", "DISTNORM"]
        units = ["pix-1", "Mpc", "Mpc", "Mpc-2"]
        header = [("DISTMEAN", 100.0), ("DISTSTD", 20.0), ("OBJECT", "SYNTH3D")]
    else:
        maps, names, units = [prob], ["PROB"], ["pix-1"]
        header = [("OBJECT", "SYNTH2D")]
    hp.write_map(
        str(path),
        maps,
        nest=True,
        column_names=names,
        column_units=units,
        extra_header=header,
        dtype=np.float64,
        overwrite=True,
    )
    return Path(path)


def write_galaxy_catalogue(path, n_galaxies=4000, radius=30.0, seed=1234):
    """Galaxies spread uniformly within ``radius`` deg of the source."""
    rng = np.random.default_rng(seed)
    # Uniform on a spherical cap around the pole, then rotated to the source
    cos_theta = rng.uniform(np.cos(np.radians(radius)), 1.0, n_galaxies)
    phi = rng.uniform(0.0, 2.0 * np.pi, n_galaxies)
    rotator = hp.Rotator(rot=[SOURCE_RA, SOURCE_DEC - 90.0], inv=True)
    theta, phi = rotator(np.arccos(cos_theta), phi)
    ra, dec = np.degrees(phi) % 360.0, 90.0 - np.degrees(theta)
    dist = np.clip(rng.normal(100.0, 30.0, n_galaxies), 10.0, None)
    bmag = rng.uniform(12.0, 18.0, n_galaxies)

    rows = np.zeros(
        n_galaxies,
        dtype=[
            ("no_GLADE", "i8"),
            ("RA", "f8"),
            ("Dec", "f8"),
            ("d_L", "f8"),
            ("B_mag", "f8"),
            ("mass", "f8"),
        ],
    )
    rows["no_GLADE"] = np.arange(n_galaxies)
    rows["RA"], rows["Dec"], rows["d_L"], rows["B_mag"] = ra, dec, dist, bmag
    rows["mass"] = rng.uniform(9.0, 11.5, n_galaxies)
    with tables.open_file(str(path), mode="w") as h5file:
        h5file.create_table("/", "catalog", obj=rows)
    return Path(path)


def _tle_checksum(line):
    total = sum(int(c) for c in line if c.isdigit()) + line.count("-")
    return str(total % 10)


def write_tle(path, name="SYNTHSAT"):
    """A TLE file with one satellite on a Swift-like orbit (i = 20.6 deg, ~550 km)."""
    line1 = "1 28485U 04047A   24167.50000000  .00010000  00000-0  30000-3 0  999"
    line2 = "2 28485  20.5560 100.0000 0010000  90.0000 270.0000 15.30000000    1"
    text = "\n".join(
        [name, line1 + _tle_checksum(line1), line2 + _tle_checksum(line2), ""]
    )
    Path(path).write_text(text)
    return Path(path)


def make_obspar(
    cfg, skymap_file, out_dir, galaxy_file=None, obs_time=OBS_TIME, dataset_dir=None
):
    obspar = ObservationParameters()
    obspar.from_configfile(str(cfg))
    if galaxy_file is not None:
        dataset_dir = Path(galaxy_file).parent if dataset_dir is None else dataset_dir
        galaxy_name = Path(galaxy_file).name
    else:
        galaxy_name = None
    obspar.add_parsed_args(
        str(skymap_file),
        obs_time,
        str(dataset_dir) if dataset_dir is not None else None,
        galaxy_name,
        str(out_dir),
        None,
    )
    return obspar


def _skymap(obspar):
    return SkyMap(obspar, create_map_reader(obspar))


class Inputs:
    """Input files of the synthetic cases, written once into ``directory``."""

    def __init__(
        self,
        directory,
        nside=128,
        sigma_major=12.0,
        sigma_minor=2.5,
        n_galaxies=4000,
        sizes=None,
    ):
        self.directory = Path(directory)
        self.directory.mkdir(parents=True, exist_ok=True)
        self.map2d = write_skymap(
            self.directory / "synthetic_2d.fits", nside, sigma_major, sigma_minor
        )
        self.map3d = write_skymap(
            self.directory / "synthetic_3d.fits", nside, sigma_major, sigma_minor, True
        )
        self.galaxies = write_galaxy_catalogue(
            self.directory / "synthetic_galaxies.h5", n_galaxies
        )
        self.tle = write_tle(self.directory / "synthetic.tle")
        # Overrides applied to every configuration (used by the benchmarks)
        self.sizes = dict(sizes or {})
        self._counter = 0

    def config(self, **overrides):
        self._counter += 1
        return write_config(
            self.directory / f"config_{self._counter}.ini",
            **{**self.sizes, **overrides},
        )


# ---------------------------------------------------------------------------
# The cases. Each returns the table of suggested pointings.
# ---------------------------------------------------------------------------


def case_2d(inputs, out_dir, **overrides):
    obspar = make_obspar(inputs.config(**overrides), inputs.map2d, out_dir)
    pointings, _ = PGWinFoV(_skymap(obspar), "SYNTH2D", obspar, str(out_dir))
    return pointings


def case_2d_greytime(inputs, out_dir, **overrides):
    obspar = make_obspar(
        inputs.config(useGreytime=True, **overrides),
        inputs.map2d,
        out_dir,
        obs_time=GREY_TIME,
    )
    pointings, _ = PGWinFoV(_skymap(obspar), "SYNTH2D", obspar, str(out_dir))
    return pointings


def _case_3d(inputs, out_dir, obs_time=OBS_TIME, **overrides):
    cfg = inputs.config(algorithm="3D", **{"minProbcut": 0.01, **overrides})
    obspar = make_obspar(cfg, inputs.map3d, out_dir, inputs.galaxies, obs_time)
    pointings, _ = PGalinFoV(
        _skymap(obspar), "SYNTH3D", str(inputs.galaxies), obspar, str(out_dir)
    )
    return pointings


def case_3d_integrated(inputs, out_dir, **overrides):
    return _case_3d(inputs, out_dir, strategy="integrated", **overrides)


def case_3d_targeted(inputs, out_dir, **overrides):
    return _case_3d(inputs, out_dir, strategy="targeted", **overrides)


def case_3d_integrated_greytime(inputs, out_dir, **overrides):
    return _case_3d(
        inputs,
        out_dir,
        obs_time=GREY_TIME,
        strategy="integrated",
        useGreytime=True,
        **overrides,
    )


def _two_sites(inputs, skymap_file, out_dir, galaxy_file=None, **overrides):
    site_a = inputs.config(**{**SITE_A, **overrides})
    site_b = inputs.config(**{**SITE_B, "FOV": 1.5, "duration": 20, **overrides})
    return [
        make_obspar(cfg, skymap_file, out_dir, galaxy_file, obs_time=NOBS_TIME)
        for cfg in (site_a, site_b)
    ]


def case_2d_nobs(inputs, out_dir, **overrides):
    obspars = _two_sites(inputs, inputs.map2d, out_dir, **overrides)
    pointings, _ = PGWinFoV_NObs(
        _skymap(obspars[0]),
        "SYNTH2D",
        obspars[0].obsTime,
        None,
        obspars,
        str(out_dir),
    )
    return pointings


def _case_3d_nobs(inputs, out_dir, **overrides):
    overrides = {"algorithm": "3D", "minProbcut": 0.01, **overrides}
    obspars = _two_sites(inputs, inputs.map3d, out_dir, inputs.galaxies, **overrides)
    pointings, _, _ = PGalinFoV_NObs(
        _skymap(obspars[0]),
        "SYNTH3D",
        obspars[0].obsTime,
        None,
        str(inputs.galaxies),
        obspars,
        str(out_dir),
    )
    return pointings


def case_3d_nobs_integrated(inputs, out_dir, **overrides):
    return _case_3d_nobs(inputs, out_dir, strategy="integrated", **overrides)


def case_3d_nobs_targeted(inputs, out_dir, **overrides):
    return _case_3d_nobs(inputs, out_dir, strategy="targeted", **overrides)


GRID = {"base": "grid", "name": "GRID", "FOV": 1.5, "maxRuns": 30}


def case_grid_2d(inputs, out_dir, **overrides):
    cfg = inputs.config(**{**GRID, "minProbcut": 0.002, **overrides})
    obspar = make_obspar(cfg, inputs.map2d, out_dir)
    return GetBestTiles2D(_skymap(obspar), "SYNTH2D", None, [obspar], str(out_dir))


def case_grid_3d(inputs, out_dir, **overrides):
    cfg = inputs.config(
        **{
            **GRID,
            "algorithm": "3D",
            "numberSides": 4,
            "minProbcut": 0.002,
            **overrides,
        }
    )
    obspar = make_obspar(cfg, inputs.map3d, out_dir, inputs.galaxies)
    return GetBestTiles3D(
        _skymap(obspar), "SYNTH3D", None, str(inputs.galaxies), [obspar], str(out_dir)
    )


def _space(inputs, **overrides):
    return {
        "base": "space",
        "name": "SYNTHSAT",
        "stationsurl": str(inputs.tle),
        "sunDown": 47,
        "moonDown": 23,
        "SAAThreshold": 26500,
        "FOV": 1.5,
        "maxRuns": 30,
        "duration": 30,
        "minProbcut": 0.002,
        **overrides,
    }


def case_space_2d(inputs, out_dir, **overrides):
    """Pointings of the 2D space scheduler, with the SAA flags appended."""
    obspar = make_obspar(
        inputs.config(**_space(inputs, **overrides)),
        inputs.map2d,
        out_dir,
        obs_time=SPACE_TIME,
        dataset_dir=REPO_ROOT / "dataset",
    )
    pointings, result = PGWinFoV_Space_NObs(
        _skymap(obspar), "SYNTH2D", obspar.obsTime, None, [obspar], str(out_dir)
    )
    pointings.meta["saa"] = [bool(x) for x in result["saa"]]
    pointings.meta["n_grid"] = len(result["first_values1"])
    return pointings


def case_space_3d(inputs, out_dir, **overrides):
    """Pointings of the 3D space scheduler, with the SAA flags appended."""
    cfg = inputs.config(**_space(inputs, algorithm="3D", numberSides=4, **overrides))
    obspar = make_obspar(cfg, inputs.map3d, out_dir, inputs.galaxies, SPACE_TIME)
    # The galaxy catalogue is in the temporary directory, the IGRF
    # coefficients are in the dataset directory of the repository
    galaxies = str(inputs.galaxies)
    obspar.datasetDir = str(REPO_ROOT / "dataset")
    pointings, result = PGalinFoV_Space_NObs(
        _skymap(obspar),
        "SYNTH3D",
        obspar.obsTime,
        None,
        galaxies,
        [obspar],
        str(out_dir),
    )
    pointings.meta["saa"] = [bool(x) for x in result["saa"]]
    pointings.meta["n_grid"] = len(result["first_values1"])
    return pointings


CASES = {
    "2d": case_2d,
    "2d_greytime": case_2d_greytime,
    "3d_integrated": case_3d_integrated,
    "3d_targeted": case_3d_targeted,
    "3d_integrated_greytime": case_3d_integrated_greytime,
    "2d_nobs": case_2d_nobs,
    "3d_nobs_integrated": case_3d_nobs_integrated,
    "3d_nobs_targeted": case_3d_nobs_targeted,
    "grid_2d": case_grid_2d,
    "grid_3d": case_grid_3d,
    "space_2d": case_space_2d,
    "space_3d": case_space_3d,
}


def table_to_records(table):
    """Convert a pointing table to plain Python rows (JSON serialisable)."""
    records = []
    for row in table:
        record = {}
        for name in table.colnames:
            value = row[name]
            if isinstance(value, (np.floating, float)):
                value = float(value)
            elif isinstance(value, (np.integer, int)):
                value = int(value)
            else:
                value = str(value)
            record[name] = value
        records.append(record)
    return {"pointings": records, **{k: v for k, v in table.meta.items()}}
