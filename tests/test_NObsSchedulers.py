"""Tests of the multi-observatory schedulers PGWinFoV_NObs and PGalinFoV_NObs."""

import datetime

import pytest
import synthetic_cases as sc

from tilepy.include import TilingDetermination
from tilepy.include.MapManagement.MapReader import create_map_reader
from tilepy.include.MapManagement.SkyMap import SkyMap
from tilepy.include.TilingDetermination import PGalinFoV_NObs, PGWinFoV_NObs


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return sc.Inputs(tmp_path_factory.mktemp("synthetic"))


def make_obspars(inputs, tmp_path, is3D, site_overrides, obs_time=sc.NOBS_TIME):
    """One ObservationParameters per entry of ``site_overrides``."""
    common = {"algorithm": "3D", "minProbcut": 0.01} if is3D else {}
    return [
        sc.make_obspar(
            inputs.config(**{**common, **overrides}),
            inputs.map3d if is3D else inputs.map2d,
            tmp_path,
            inputs.galaxies if is3D else None,
            obs_time=obs_time,
        )
        for overrides in site_overrides
    ]


def run(inputs, tmp_path, is3D, obspars, pointing_file=None):
    skymap = SkyMap(obspars[0], create_map_reader(obspars[0]))
    if is3D:
        pointings, _, _ = PGalinFoV_NObs(
            skymap,
            "SYNTH3D",
            obspars[0].obsTime,
            pointing_file,
            str(inputs.galaxies),
            obspars,
            str(tmp_path),
        )
    else:
        pointings, _ = PGWinFoV_NObs(
            skymap, "SYNTH2D", obspars[0].obsTime, pointing_file, obspars, str(tmp_path)
        )
    return pointings


# ---------------------------------------------------------------------------
# useGreytime is read from the observatory that is being scheduled
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("is3D", [False, True], ids=["2D", "3D"])
def test_greytime_flag_of_the_scheduled_observatory_is_used(
    inputs, tmp_path, monkeypatch, is3D
):
    """
    The observatories are sorted by the start of their night. The end-of-night
    test used to read ``useGreytime`` from the unsorted list, i.e. from another
    observatory whenever the order had changed.
    """
    # SITE-B is listed first but its night starts ~20 minutes after the
    # requested time, when it is already dark at SITE-A
    start = datetime.datetime(2024, 7, 5, 23, 0, 0)
    obspars = make_obspars(
        inputs,
        tmp_path,
        is3D,
        [
            {**sc.SITE_B, "useGreytime": True, "maxRuns": 3},
            {**sc.SITE_A, "useGreytime": False, "maxRuns": 3},
        ],
        obs_time=start,
    )

    calls = {"dark": set(), "grey": set()}
    check_dark = TilingDetermination.Tools.CheckWindow
    check_grey = TilingDetermination.Tools.CheckWindowGrey

    def record_dark(time, obspar):
        calls["dark"].add(obspar.obs_name)
        return check_dark(time, obspar)

    def record_grey(time, obspar):
        calls["grey"].add(obspar.obs_name)
        return check_grey(time, obspar)

    monkeypatch.setattr(TilingDetermination.Tools, "CheckWindow", record_dark)
    monkeypatch.setattr(TilingDetermination.Tools, "CheckWindowGrey", record_grey)

    pointings = run(inputs, tmp_path, is3D, obspars)

    # Both observatories are scheduled, SITE-A first
    assert set(pointings["ObsName"]) == {"SITE-A", "SITE-B"}
    assert pointings["ObsName"][0] == "SITE-A"
    assert calls == {"dark": {"SITE-A"}, "grey": {"SITE-B"}}


# ---------------------------------------------------------------------------
# Previous pointings reduce maxRuns only if countPrevious is set
# ---------------------------------------------------------------------------

PREVIOUS = """Time[UTC] RA[deg] DEC[deg] PGW Round ObsName Duration FoV
"2024-07-05 22:00:00" 240.1172 20.1055 0.0594 1 SITE-A 15 2.0
"2024-07-05 22:15:00" 236.6016 18.2100 0.0560 1 SITE-A 15 2.0
"""


@pytest.mark.parametrize("count_previous", [False, True])
@pytest.mark.parametrize("is3D", [False, True], ids=["2D", "3D"])
def test_previous_pointings_and_max_runs(inputs, tmp_path, is3D, count_previous):
    pointing_file = tmp_path / "previous.txt"
    pointing_file.write_text(PREVIOUS)
    obspars = make_obspars(
        inputs,
        tmp_path,
        is3D,
        [
            {**site, "maxRuns": 3, "countPrevious": count_previous}
            for site in (sc.SITE_A, sc.SITE_B)
        ],
    )

    pointings = run(inputs, tmp_path, is3D, obspars, str(pointing_file))

    # maxRuns is per observatory; the two previous pointings are both inside
    # the region, so they use up two of the three runs when they are counted
    expected = 1 if count_previous else 3
    for site in (sc.SITE_A, sc.SITE_B):
        assert sum(pointings["ObsName"] == site["name"]) == expected


# ---------------------------------------------------------------------------
# No observatory can observe
# ---------------------------------------------------------------------------

# Midnight Sun: no night within 24 hours of sc.NOBS_TIME
POLAR = {"name": "POLAR", "lat": 69.65, "lon": 18.96, "height": 100}


@pytest.mark.parametrize("is3D", [False, True], ids=["2D", "3D"])
def test_no_observatory_can_observe(inputs, tmp_path, is3D):
    # The 2D scheduler failed with an IndexError when it logged the first of
    # the observatories that can observe
    obspars = make_obspars(inputs, tmp_path, is3D, [POLAR])

    pointings = run(inputs, tmp_path, is3D, obspars)

    assert len(pointings) == 0
