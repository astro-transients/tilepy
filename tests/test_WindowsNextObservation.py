"""Start of the observations of each observatory of a multi-observatory campaign.

``NextWindowTools.NextObservationWindow`` (dark time) and
``NextObservationWindowGrey`` (dark or grey time) give the first time from the
requested one at which an observatory can observe for ``minDuration`` (10
minutes here), ``ObservationStartperObs`` calls them for each observatory.
"""

import datetime

import pytest
import synthetic_cases as sc

from tilepy.include.MapManagement.MapReader import create_map_reader
from tilepy.include.MapManagement.SkyMap import SkyMap
from tilepy.include.PointingTools import NextWindowTools, Tools
from tilepy.include.TilingDetermination import (
    ObservationStartperObs,
    PGalinFoV_NObs,
    PGWinFoV_NObs,
)

UTC = datetime.UTC
SECOND = datetime.timedelta(seconds=1)

SITES = {
    "SITE-A": sc.SITE_A,
    # The daytime spans UTC midnight
    "BAJA": {"name": "BAJA", "lat": 31.04, "lon": -115.46, "height": 2800},
    # The night spans UTC noon
    "EAST": {"name": "EAST", "lat": -31.27, "lon": 149.07, "height": 1100},
    # No astronomical night in June and July
    "POLAR": {"name": "POLAR", "lat": 69.65, "lon": 18.96, "height": 100},
}

# New Moon: afternoon at BAJA, night at SITE-A, midnight Sun at POLAR
NEW_MOON = "2024-07-06 02:30:00"


def utc(text):
    return datetime.datetime.strptime(text, "%Y-%m-%d %H:%M:%S").replace(tzinfo=UTC)


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return sc.Inputs(tmp_path_factory.mktemp("synthetic"))


@pytest.fixture(scope="module")
def obspars(inputs):
    def make(site, **overrides):
        cfg = inputs.config(**{**SITES[site], **overrides})
        return sc.make_obspar(cfg, inputs.map2d, inputs.directory)

    return make


def assert_first_time(condition, time, start, obspar):
    """``start`` is the first second from ``time`` at which ``condition`` holds."""
    assert condition(start, obspar) is True
    assert time <= start < time + datetime.timedelta(hours=24)
    if start == time:
        return
    assert condition(start - SECOND, obspar) is False
    # Checked every 20 s over the last hour and every 4 minutes before
    checked = start - 20 * SECOND
    while checked >= time:
        assert condition(checked, obspar) is False, checked
        step = 20 if start - checked < datetime.timedelta(hours=1) else 240
        checked -= step * SECOND


# Site, requested time, start of the first dark window (None if there is none
# within 24 h)
DARK_CASES = [
    # Afternoon at a site west of Greenwich: the UTC hour of the request is
    # smaller than the hour of the previous sunrise
    ("BAJA", NEW_MOON, "2024-07-06 04:26:21"),
    # Same, and the Moon is still up at the end of the evening twilight
    ("BAJA", "2024-06-16 02:30:00", "2024-06-16 08:52:58"),
    # Night, Moon up at the requested time
    ("SITE-A", "2024-06-16 00:00:00", "2024-06-16 02:15:30"),
    ("SITE-A", "2024-06-15 23:00:00", "2024-06-16 02:15:30"),
    # Daytime, Moon up at the end of the twilight; the night spans 12 h UTC
    ("EAST", "2024-06-16 07:00:00", "2024-06-16 16:09:53"),
    # Daytime at a site close to Greenwich
    ("SITE-A", "2024-07-05 18:00:00", "2024-07-05 21:45:27"),
    # Already dark, also 10 min 20 s before dawn
    ("SITE-A", "2024-07-06 00:00:00", "2024-07-06 00:00:00"),
    ("SITE-A", "2024-07-06 04:34:00", "2024-07-06 04:34:00"),
    # Dark for 6 more minutes: next evening
    ("SITE-A", "2024-07-06 04:38:00", "2024-07-06 21:45:11"),
    # Dark for 2 more minutes: next night, once the Moon has set
    ("SITE-A", "2024-06-16 04:35:00", "2024-06-17 02:43:14"),
    # The Moon rises in 4 minutes: next evening, before it rises again
    ("SITE-A", "2024-06-28 00:30:00", "2024-06-28 21:46:24"),
    ("SITE-A", "2024-06-28 00:20:00", "2024-06-28 00:20:00"),
    # Midnight Sun
    ("POLAR", "2024-06-21 12:00:00", None),
    # Full Moon, up all night
    ("SITE-A", "2024-06-21 12:00:00", None),
]

# Same for dark or grey time
GREY_CASES = [
    ("BAJA", NEW_MOON, "2024-07-06 04:26:21"),
    # Moon up with a phase of 55 %: grey time from the end of the twilight
    ("SITE-A", "2024-06-14 19:30:00", "2024-06-14 21:43:50"),
    ("SITE-A", "2024-06-14 22:30:00", "2024-06-14 22:30:00"),
    # The phase has just exceeded 60 %: not before the Moon has set
    ("BAJA", "2024-06-15 06:40:00", "2024-06-15 08:27:43"),
    ("BAJA", "2024-06-16 02:30:00", "2024-06-16 08:52:58"),
    ("EAST", "2024-06-16 07:00:00", "2024-06-16 16:09:53"),
    # 6 and 7 more minutes before dawn: next evening, or once the Moon has set
    ("SITE-A", "2024-07-06 04:38:00", "2024-07-06 21:45:11"),
    ("SITE-A", "2024-06-15 04:30:00", "2024-06-16 02:15:30"),
    ("POLAR", "2024-06-21 12:00:00", None),
    ("SITE-A", "2024-06-21 12:00:00", None),
]


@pytest.mark.parametrize(("site", "requested", "expected"), DARK_CASES)
def test_next_dark_window(obspars, site, requested, expected):
    obspar = obspars(site)
    time = utc(requested)

    start = NextWindowTools.NextObservationWindow(time, obspar)

    if expected is None:
        assert start is False
        # Not dark at any time of the 24 hours either
        assert not any(
            Tools.IsDarkness(time + datetime.timedelta(minutes=7 * k), obspar)
            for k in range(206)
        )
    else:
        assert start == utc(expected)
        assert Tools.IsDarkness(start, obspar) is True
        assert_first_time(Tools.CheckWindow, time, start, obspar)


@pytest.mark.parametrize(("site", "requested", "expected"), GREY_CASES)
def test_next_grey_window(obspars, site, requested, expected):
    obspar = obspars(site, useGreytime=True)
    time = utc(requested)

    start = NextWindowTools.NextObservationWindowGrey(time, obspar)

    if expected is None:
        assert start is False
        assert not any(
            Tools.IsGreyness(time + datetime.timedelta(minutes=7 * k), obspar)
            for k in range(206)
        )
    else:
        assert start == utc(expected)
        assert Tools.IsGreyness(start, obspar) is True
        assert_first_time(Tools.CheckWindowGrey, time, start, obspar)


def test_requested_time_is_returned_as_it_is(obspars):
    """Naive times are UTC; the start keeps the fraction of second of the request."""
    obspar = obspars("SITE-A")

    naive = datetime.datetime(2024, 6, 16, 0, 0, 0, 250000)
    start = NextWindowTools.NextObservationWindow(naive, obspar)
    assert start == datetime.datetime(2024, 6, 16, 2, 15, 30, 250000)
    assert start.tzinfo is None

    dark = datetime.datetime(2024, 7, 6, 0, 0, 0, 250000)
    assert NextWindowTools.NextObservationWindow(dark, obspar) is dark


# ---------------------------------------------------------------------------
# ObservationStartperObs
# ---------------------------------------------------------------------------


def test_start_of_each_observatory(obspars):
    """Both observatories take part, the one that is dark now comes first."""
    baja, site_a = obspars("BAJA"), obspars("SITE-A")
    requested = datetime.datetime(2024, 7, 6, 2, 30, 0)

    obs_time, same_night, active, starts = ObservationStartperObs(
        [baja, site_a], requested
    )

    assert obs_time == utc(NEW_MOON)
    assert [obspar.obs_name for obspar in active] == ["SITE-A", "BAJA"]
    assert list(starts) == [utc(NEW_MOON), utc("2024-07-06 04:26:21")]
    assert all(start.tzinfo is not None for start in starts)
    assert same_night.tolist() == [True, True]


def test_start_with_moon_up_and_grey_time(obspars):
    """Each observatory is tested with its own conditions."""
    dark = obspars("SITE-A")
    grey = obspars("SITE-A", useGreytime=True, name="SITE-A-GREY")
    requested = utc("2024-06-14 22:30:00")

    _, _, active, starts = ObservationStartperObs([dark, grey], requested)

    assert [obspar.obs_name for obspar in active] == ["SITE-A-GREY", "SITE-A"]
    assert list(starts) == [requested, utc("2024-06-15 01:49:18")]


def test_observatory_without_night_is_left_out(obspars):
    """It used to stop the scheduling with ephem.AlwaysUpError."""
    site_a, polar = obspars("SITE-A"), obspars("POLAR")

    _, _, active, starts = ObservationStartperObs([site_a, polar], utc(NEW_MOON))

    assert [obspar.obs_name for obspar in active] == ["SITE-A"]
    assert list(starts) == [utc(NEW_MOON)]

    _, _, active, starts = ObservationStartperObs([polar], utc(NEW_MOON))
    assert len(active) == 0
    assert len(starts) == 0


def test_one_flag_per_observatory_that_takes_part(obspars):
    """The schedulers index SameNight like the observatories that take part."""
    polar, baja, site_a = obspars("POLAR"), obspars("BAJA"), obspars("SITE-A")

    _, same_night, active, _ = ObservationStartperObs(
        [polar, baja, site_a], utc(NEW_MOON)
    )

    assert [obspar.obs_name for obspar in active] == ["SITE-A", "BAJA"]
    assert same_night.tolist() == [True, True]

    _, same_night, active, _ = ObservationStartperObs([polar], utc(NEW_MOON))
    assert len(active) == 0
    assert same_night.tolist() == []


# ---------------------------------------------------------------------------
# The schedulers
# ---------------------------------------------------------------------------


def schedule(inputs, tmp_path, is3D, order, start=NEW_MOON):
    """Times of the pointings of each site, for three runs per site."""
    common = {"algorithm": "3D", "minProbcut": 0.01} if is3D else {}
    obspars = [
        sc.make_obspar(
            inputs.config(**{**common, **SITES[site], "maxRuns": 3}),
            inputs.map3d if is3D else inputs.map2d,
            tmp_path,
            inputs.galaxies if is3D else None,
            obs_time=utc(start).replace(tzinfo=None),
        )
        for site in order
    ]
    skymap = SkyMap(obspars[0], create_map_reader(obspars[0]))

    if is3D:
        pointings, _, _ = PGalinFoV_NObs(
            skymap,
            "SYNTH3D",
            obspars[0].obsTime,
            None,
            str(inputs.galaxies),
            obspars,
            str(tmp_path),
        )
    else:
        pointings, _ = PGWinFoV_NObs(
            skymap, "SYNTH2D", obspars[0].obsTime, None, obspars, str(tmp_path)
        )

    return {
        site: [
            str(time)
            for time, name in zip(pointings["Time[UTC]"], pointings["ObsName"])
            if name == site
        ]
        for site in order
    }


@pytest.mark.parametrize("is3D", [False, True], ids=["2D", "3D"])
@pytest.mark.parametrize("order", [("SITE-A", "BAJA"), ("BAJA", "SITE-A")])
def test_observatory_in_daytime_is_scheduled_at_dusk(inputs, tmp_path, is3D, order):
    """BAJA used to be dropped and, when listed first, SITE-A with it."""
    times = schedule(inputs, tmp_path, is3D, order)

    assert times["SITE-A"] == [
        "2024-07-06 02:30:00",
        "2024-07-06 02:45:00",
        "2024-07-06 03:00:00",
    ]
    assert times["BAJA"] == [
        "2024-07-06 04:26:21",
        "2024-07-06 04:41:21",
        "2024-07-06 04:56:21",
    ]


@pytest.mark.parametrize("is3D", [False, True], ids=["2D", "3D"])
@pytest.mark.parametrize("order", [("POLAR", "SITE-A"), ("SITE-A", "POLAR")])
def test_observatory_without_night_does_not_block_the_others(
    inputs, tmp_path, is3D, order
):
    """
    With POLAR listed first, SITE-A used to be read with the flag of POLAR and
    was never scheduled.
    """
    times = schedule(inputs, tmp_path, is3D, order)

    assert times["POLAR"] == []
    assert times["SITE-A"] == [
        "2024-07-06 02:30:00",
        "2024-07-06 02:45:00",
        "2024-07-06 03:00:00",
    ]


@pytest.mark.parametrize("is3D", [False, True], ids=["2D", "3D"])
def test_no_pointing_in_the_last_minutes_of_the_night(inputs, tmp_path, is3D):
    """
    Dark for 6 more minutes at SITE-A, where a window lasts 10 minutes at least
    and a run 15: the runs are those of the next evening.
    """
    times = schedule(inputs, tmp_path, is3D, ("SITE-A",), start="2024-07-06 04:38:00")

    assert times["SITE-A"] == [
        "2024-07-06 21:45:11",
        "2024-07-06 22:00:11",
        "2024-07-06 22:15:11",
    ]
