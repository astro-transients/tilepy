"""Darkness and grey-time tests of ``Tools``, as used by the multi-observatory loops.

``Tools.IsDarkness`` and ``Tools.IsGreyness`` take the altitude of the Sun from
astropy and the altitude and phase of the Moon from ephem. The values pinned
below were produced by evaluating these at every call; they must not change
when the evaluation is made cheaper.
"""

import datetime

import numpy as np
import pytest
import synthetic_cases as sc

from tilepy.include import PointingTools
from tilepy.include.PointingTools import Tools

UTC = datetime.UTC

SITES = {
    "SITE-A": sc.SITE_A,
    "SITE-B": sc.SITE_B,
    # Daytime spans UTC midnight
    "BAJA": {"name": "BAJA", "lat": 31.04, "lon": -115.46, "height": 2800},
    # The night spans UTC noon
    "EAST": {"name": "EAST", "lat": -31.27, "lon": 149.07, "height": 1100},
    # No astronomical night in June
    "POLAR": {"name": "POLAR", "lat": 69.65, "lon": 18.96, "height": 100},
    # The Sun passes within 2 deg of the zenith in June
    "TROPIC": {"name": "TROPIC", "lat": 21.5, "lon": -157.8, "height": 50},
}


def utc(text):
    return datetime.datetime.strptime(text, "%Y-%m-%d %H:%M:%S").replace(tzinfo=UTC)


@pytest.fixture(scope="module")
def obspars(tmp_path_factory):
    directory = tmp_path_factory.mktemp("windows")

    def make(site, **overrides):
        label = "_".join([site, *(f"{k}{v}" for k, v in overrides.items())])
        cfg = sc.write_config(
            directory / f"{label}.ini", **{**SITES[site], **overrides}
        )
        return sc.make_obspar(cfg, directory / "unused.fits", directory)

    return make


# ---------------------------------------------------------------------------
# Pinned values
# ---------------------------------------------------------------------------

# First quarter Moon on 2024-06-14: the phase exceeds moonPhase = 60 % from
# 2024-06-15 06:30 UTC on, so grey time differs from dark time before that
GRID_START = utc("2024-06-14 12:00:00")
GRID_STEP = datetime.timedelta(minutes=9)
GRID_SIZE = 240

# Ranges [first, last[ of the grid indices at which CheckWindow / CheckWindowGrey
# are True
CHECK_WINDOW = {
    "SITE-A": {"dark": [(93, 110)], "grey": [(65, 110)]},
    "SITE-B": {"dark": [(117, 146)], "grey": [(77, 146)]},
    "BAJA": {"dark": [(137, 153)], "grey": [(110, 123), (137, 153)]},
    "EAST": {"dark": [(16, 50), (182, 210)], "grey": [(0, 50), (182, 210)]},
}

# First whole second at which IsDarkness / IsGreyness take a new value, within
# 36 h of GRID_START
EDGES = {
    ("SITE-A", "dark"): [("2024-06-15 01:49:18", True), ("2024-06-15 04:37:11", False)],
    ("SITE-A", "grey"): [("2024-06-14 21:43:50", True), ("2024-06-15 04:37:11", False)],
    ("SITE-B", "dark"): [("2024-06-15 05:30:59", True), ("2024-06-15 10:02:15", False)],
    ("SITE-B", "grey"): [("2024-06-14 23:28:19", True), ("2024-06-15 10:02:15", False)],
    ("BAJA", "dark"): [("2024-06-15 08:27:43", True), ("2024-06-15 10:59:34", False)],
    ("BAJA", "grey"): [
        ("2024-06-15 04:25:15", True),
        ("2024-06-15 06:30:07", False),
        ("2024-06-15 08:27:43", True),
        ("2024-06-15 10:59:34", False),
    ],
    ("EAST", "dark"): [
        ("2024-06-14 14:21:58", True),
        ("2024-06-14 19:33:53", False),
        ("2024-06-15 15:15:26", True),
        ("2024-06-15 19:34:11", False),
    ],
    ("EAST", "grey"): [
        ("2024-06-14 19:33:53", False),
        ("2024-06-15 15:15:26", True),
        ("2024-06-15 19:34:11", False),
    ],
}

# Site, start, TrustingDarknessSun(start), TrustingGreynessSun(start)
TRUSTING = [
    ("SITE-A", "2024-06-14 19:30:00", "2024-06-15 01:50:00", "2024-06-14 21:44:00"),
    ("SITE-A", "2024-06-15 19:30:00", "2024-06-16 02:16:00", "2024-06-16 02:16:00"),
    ("SITE-A", "2024-06-15 23:10:30", "2024-06-16 02:15:30", "2024-06-16 02:15:30"),
    ("SITE-A", "2024-06-16 03:00:00", "2024-06-16 03:00:00", "2024-06-16 03:00:00"),
    ("SITE-A", "2024-06-16 04:30:17", "2024-06-16 04:30:17", "2024-06-16 04:30:17"),
    # After dawn: the search goes on until the Moon has set the next night
    ("SITE-A", "2024-06-16 04:40:00", "2024-06-17 02:44:00", "2024-06-17 02:44:00"),
    ("SITE-B", "2024-06-16 08:55:00", "2024-06-16 08:55:00", "2024-06-16 08:55:00"),
    ("SITE-B", "2024-06-16 10:20:00", "2024-06-17 07:14:00", "2024-06-17 07:14:00"),
    ("BAJA", "2024-06-16 02:30:00", "2024-06-16 08:53:00", "2024-06-16 08:53:00"),
    ("BAJA", "2024-06-16 08:00:00", "2024-06-16 08:53:00", "2024-06-16 08:53:00"),
    ("BAJA", "2024-06-16 10:58:00", "2024-06-16 10:58:00", "2024-06-16 10:58:00"),
    # The search crosses the end of the month
    ("BAJA", "2024-06-30 22:00:00", "2024-07-01 04:28:00", "2024-07-01 04:28:00"),
    ("EAST", "2024-06-16 07:00:00", "2024-06-16 16:10:00", "2024-06-16 16:10:00"),
    ("EAST", "2024-06-16 13:00:00", "2024-06-16 16:10:00", "2024-06-16 16:10:00"),
]


@pytest.mark.parametrize("site", list(CHECK_WINDOW))
@pytest.mark.parametrize("kind", ["dark", "grey"])
def test_check_window_is_unchanged(obspars, site, kind):
    obspar = obspars(site)
    check = Tools.CheckWindowGrey if kind == "grey" else Tools.CheckWindow
    expected = np.zeros(GRID_SIZE, dtype=bool)
    for first, last in CHECK_WINDOW[site][kind]:
        expected[first:last] = True

    result = [check(GRID_START + k * GRID_STEP, obspar) for k in range(GRID_SIZE)]

    assert all(isinstance(value, bool) for value in result)
    assert result == expected.tolist()


@pytest.mark.parametrize(("site", "kind"), list(EDGES))
def test_darkness_changes_at_the_same_second(obspars, site, kind):
    obspar = obspars(site)
    condition = Tools.IsGreyness if kind == "grey" else Tools.IsDarkness
    second = datetime.timedelta(seconds=1)
    for text, value in EDGES[(site, kind)]:
        edge = utc(text)
        for offset in (-90, -20, -5, -1):
            assert condition(edge + offset * second, obspar) is not value, (
                text,
                offset,
            )
        for offset in (0, 1, 5, 20, 90):
            assert condition(edge + offset * second, obspar) is value, (text, offset)


@pytest.mark.parametrize(("site", "start", "dark", "grey"), TRUSTING)
def test_trusting_darkness_is_unchanged(obspars, site, start, dark, grey):
    obspar = obspars(site)
    assert Tools.TrustingDarknessSun(utc(start), obspar) == utc(dark)
    assert Tools.TrustingGreynessSun(utc(start), obspar) == utc(grey)


def test_naive_times_are_utc(obspars):
    obspar = obspars("SITE-A")
    start = datetime.datetime(2024, 6, 15, 23, 10, 30)
    assert Tools.TrustingDarknessSun(start, obspar) == datetime.datetime(
        2024, 6, 16, 2, 15, 30
    )
    assert Tools.CheckWindow(datetime.datetime(2024, 6, 15, 2, 0, 0), obspar) is True
    assert Tools.CheckWindow(datetime.datetime(2024, 6, 15, 1, 40, 0), obspar) is False


# ---------------------------------------------------------------------------
# Agreement with the altitudes of the Sun and the Moon
# ---------------------------------------------------------------------------


def expected_conditions(time, obspar):
    """Darkness and grey time from the altitudes, as they are defined."""
    sun_down = not (Tools.SunAlt(time, obspar) > obspar.sunDown)
    moon_alt = Tools.MoonAlt(time, obspar)
    moon_phase = Tools.MoonPhase(time, obspar)
    dark = sun_down and not (moon_alt > obspar.moonDown)
    grey = (
        sun_down
        and not (moon_alt > obspar.moonGrey)
        and not (moon_phase > obspar.moonPhase and moon_alt > obspar.moonDown)
    )
    return dark, grey


# Sun limits of astronomical and civil twilight, of a space observatory and
# one that the Sun only exceeds close to the zenith
CONFIGURATIONS = [
    ("SITE-A", {}),
    ("BAJA", {"sunDown": -6}),
    ("EAST", {"sunDown": -12.5}),
    ("POLAR", {}),
    ("POLAR", {"sunDown": -0.5}),
    ("TROPIC", {"sunDown": 47}),
    ("TROPIC", {"sunDown": 88}),
]


@pytest.mark.parametrize(
    ("site", "overrides"), CONFIGURATIONS, ids=[f"{s}{o}" for s, o in CONFIGURATIONS]
)
def test_conditions_follow_the_altitudes(obspars, site, overrides):
    obspar = obspars(site, **overrides)
    # New Moon; 26 hours, in steps that are not a multiple of a minute
    start = utc("2024-07-05 00:03:11")
    times = [start + datetime.timedelta(seconds=613 * k) for k in range(153)]
    n_dark = 0
    for time in times:
        dark, grey = expected_conditions(time, obspar)
        assert Tools.IsDarkness(time, obspar) is dark, time
        assert Tools.IsGreyness(time, obspar) is grey, time
        n_dark += dark
    # Both values occur, except under the midnight Sun
    assert n_dark < len(times)
    assert n_dark > 0 or site == "POLAR"


def test_conditions_follow_the_altitudes_close_to_the_limits(obspars):
    """Times within a few minutes of the pinned changes, for two Sun limits."""
    second = datetime.timedelta(seconds=1)
    offsets = (-400, -173, -61, -29, -7, -2, 0, 2, 7, 29, 61, 173, 400)
    for site in ("SITE-A", "BAJA", "EAST"):
        obspar = obspars(site)
        for kind in ("dark", "grey"):
            for text, _ in EDGES[(site, kind)]:
                for offset in offsets:
                    time = utc(text) + offset * second
                    dark, grey = expected_conditions(time, obspar)
                    assert Tools.IsDarkness(time, obspar) is dark, time
                    assert Tools.IsGreyness(time, obspar) is grey, time


def test_conditions_follow_the_altitudes_over_the_year(obspars):
    rng = np.random.default_rng(20240616)
    start = utc("2024-01-01 00:00:00")
    for site in ("SITE-B", "POLAR"):
        obspar = obspars(site)
        for seconds in rng.uniform(0, 366 * 86400, 60):
            time = start + datetime.timedelta(seconds=float(seconds))
            dark, grey = expected_conditions(time, obspar)
            assert Tools.IsDarkness(time, obspar) is dark, time
            assert Tools.IsGreyness(time, obspar) is grey, time


# ---------------------------------------------------------------------------
# Cost
# ---------------------------------------------------------------------------


def test_the_sun_is_not_computed_at_every_call(obspars, monkeypatch):
    """The altitude of the Sun is sampled per block of six hours."""
    calls = []
    get_body = PointingTools.get_body

    def counting_get_body(*args, **kwargs):
        calls.append(args)
        return get_body(*args, **kwargs)

    monkeypatch.setattr(PointingTools, "get_body", counting_get_body)
    monkeypatch.setattr(PointingTools, "_SUN_ALT_SAMPLES", {})
    obspar = obspars("SITE-A")

    # 406 steps of one minute, until the Moon has set
    start = utc("2024-06-15 19:30:00")
    assert Tools.TrustingDarknessSun(start, obspar) == utc("2024-06-16 02:16:00")
    assert len(calls) <= 10

    # The end-of-night test of the multi-observatory schedulers
    calls.clear()
    time = utc("2024-06-16 02:20:00")
    n_runs = 0
    while Tools.CheckWindow(time, obspar):
        time += datetime.timedelta(minutes=15)
        n_runs += 1
    assert n_runs == 9
    assert len(calls) <= 2
