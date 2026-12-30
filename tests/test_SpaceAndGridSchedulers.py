"""Tests of the grid tiling and of the space schedulers, on synthetic inputs."""

import datetime
from types import SimpleNamespace

import astropy.units as u
import matplotlib
import pandas as pd
import pytest
import synthetic_cases as sc
from astropy.coordinates import SkyCoord

from tilepy.include.MapManagement.MapReader import create_map_reader
from tilepy.include.MapManagement.SkyMap import SkyMap
from tilepy.include.ObservationScheduler import GetUniversalSchedule
from tilepy.include.TilingDetermination import GetBestTiles2D, _space_time_step

matplotlib.use("Agg")


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return sc.Inputs(tmp_path_factory.mktemp("synthetic"))


# ---------------------------------------------------------------------------
# Time step of the space schedulers
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("duration", "max_runs", "minutes"),
    [(90, 30, 3), (100, 30, 3), (30, 30, 1), (30, 40, 1), (5, 100, 1)],
)
def test_space_time_step_is_never_zero(duration, max_runs, minutes):
    # int(duration / maxRuns) is 0 when maxRuns > duration: the loops over
    # the observation window then never advanced
    obspar = SimpleNamespace(duration=duration, maxRuns=max_runs)

    assert _space_time_step(obspar) == datetime.timedelta(minutes=minutes)


def test_space_time_step_needs_runs():
    with pytest.raises(ValueError, match="maxRuns"):
        _space_time_step(SimpleNamespace(duration=30, maxRuns=0))


# ---------------------------------------------------------------------------
# Grid tiling with the NSIDE left to GetBestNSIDE
# ---------------------------------------------------------------------------

PREVIOUS = """Time[UTC] RA[deg] DEC[deg] PGW Round ObsName Duration FoV
"2024-06-16 02:00:00" 240.0 20.0 0.03 1 GRID 15 1.5
"""


def test_grid_with_previous_pointings_and_optimised_nside(inputs, tmp_path):
    """
    With ``reducedNside = False`` the grid is built at the NSIDE chosen by
    GetBestNSIDE, but previous pointings were subtracted at
    ``obspar.reducedNside`` (here False), which failed in healpy.
    """
    pointing_file = tmp_path / "previous.txt"
    pointing_file.write_text(PREVIOUS)
    cfg = inputs.config(
        **{**sc.GRID, "minProbcut": 0.006, "reducedNside": False, "HRnside": 128}
    )
    obspar = sc.make_obspar(cfg, inputs.map2d, tmp_path)
    assert obspar.reducedNside is False
    skymap = SkyMap(obspar, create_map_reader(obspar))

    def tiles(pointings):
        table = GetBestTiles2D(skymap, "SYNTH2D", pointings, [obspar], str(tmp_path))
        assert len(table) > 0
        return SkyCoord(table["RA[deg]"], table["DEC[deg]"], unit="deg")

    previous = SkyCoord(240.0, 20.0, unit="deg")
    # The map peaks next to the previous pointing: without it, the best tile
    # is there. With it, that tile adds less new probability than minProbcut.
    assert tiles(None).separation(previous).min() < 0.2 * u.deg
    assert tiles(str(pointing_file)).separation(previous).min() > 0.2 * u.deg


# ---------------------------------------------------------------------------
# Full space schedule, with ranking and plots
# ---------------------------------------------------------------------------


def test_universal_schedule_for_a_space_observatory(inputs, tmp_path):
    cfg = inputs.config(**sc._space(inputs, doPlot=True, doRank=True))
    obspar = sc.make_obspar(
        cfg,
        inputs.map2d,
        tmp_path,
        obs_time=sc.SPACE_TIME,
        dataset_dir=sc.REPO_ROOT / "dataset",
    )

    GetUniversalSchedule([obspar])

    out = tmp_path / "SYNTH2D" / "PGWinFoV_Space_NObs"
    pointings = pd.read_csv(out / "SuggestedPointings_GWOptimisation.txt", sep=r"\s+")
    assert len(pointings) > 0
    assert set(pointings["ObsName"]) == {"SYNTHSAT"}

    saa = pd.read_csv(out / "SAA_Times_SYNTHSAT.txt", sep=r"\s+")
    assert len(saa) == 31  # one row per minute of the 30 minute window

    # Both rankings contain every pointing once
    for name in ("RankingObservations_Space.txt", "RankingObservations_AI_Space.txt"):
        ranked = pd.read_csv(out / name, sep="\t")
        assert sorted(ranked["PGW"]) == sorted(pointings["PGW"])

    for plot in (
        "Occ_Space_Obs/Occ_Pointing.png",
        "Occ_Space_Obs/Acc_Pointing_Times_Pix.png",
        "Occ_Space_Obs/Acc_Pointing_Times_Radec.png",
        "Ranked_grid/RankingObservations_Space.png",
        "Ranked_grid/Ranking_BeforeOptimization.png",
        "Ranked_grid/RankingObservations_SpaceClustering.png",
    ):
        assert (out / plot).stat().st_size > 0, plot
