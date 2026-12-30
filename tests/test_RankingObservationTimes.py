"""Tests of the observation windows computed for the ranking of the pointings.

All tests are network-free.
"""

import re

import astropy.units as u
import numpy as np
import pytest
from astropy.coordinates import AltAz, SkyCoord
from astropy.table import Table
from astropy.time import Time

from tilepy.include import RankingObservationTimes
from tilepy.include.CampaignDefinition import ObservationParameters
from tilepy.include.PointingTools import getdate
from tilepy.include.RankingObservationTimes import (
    EvolutionPlot,
    GetObservationPeriod,
    GetVisibility,
    VisibilityWindow,
)

CONFIG = """[observatory]
name = LST
lat = 28.761944
lon = -17.89
height = 2200
[visibility]
sunDown = {sunDown}
moonDown = {moonDown}
moonGrey = 65
moonPhase = {moonPhase}
minMoonSourceSeparation = 30
maxMoonSourceSeparation = 145
[operations]
maxZenith = 70
FOV = 2.5
maxRuns = 4
maxNights = {maxNights}
duration = 20
minDuration = 10
useGreytime = {useGreytime}
"""

# Night of the 16th of June 2024 at La Palma: the Moon (70% illuminated) sets
# around 02:15 UTC, the astronomical twilight starts around 04:40 UTC.
START = getdate("2024-06-16 00:30:00")
SOURCE = SkyCoord(240.0, 20.0, unit="deg")
# Position still high in the sky at dawn
SOURCE_AT_DAWN = SkyCoord(300.0, 30.0, unit="deg")
# Position that rises above the zenith angle cut around 03:45 UTC
SOURCE_RISING = SkyCoord(20.0, 20.0, unit="deg")
# Position that stays below the zenith angle cut
SOURCE_SOUTH = SkyCoord(60.0, -60.0, unit="deg")
# Start during the day: the periods are searched for over 24 hours, not 12
START_DAY = getdate("2024-06-16 14:15:00")

GREY = {"moonPhase": 80, "useGreytime": True}
NO_PERIOD = "[]-->[]"
# Start of the search, observation parameters and periods of some positions
REFERENCE_PERIODS = [
    (
        START,
        {},
        [
            (SOURCE, "2024-06-16 02:14:30-->2024-06-16 04:38:38"),
            (SOURCE_AT_DAWN, "2024-06-16 02:14:30-->2024-06-16 04:38:38"),
            (SOURCE_RISING, "2024-06-16 03:43:09-->2024-06-16 04:38:38"),
            (SOURCE_SOUTH, NO_PERIOD),
        ],
    ),
    (
        START,
        GREY,
        [
            (SOURCE, "2024-06-16 00:30:00-->2024-06-16 04:38:38"),
            (SOURCE_RISING, "2024-06-16 03:43:09-->2024-06-16 04:38:38"),
        ],
    ),
    (
        START,
        {"maxNights": 2},
        [
            (SOURCE, "2024-06-16 02:14:48-->2024-06-17 04:37:48"),
            (SOURCE_RISING, "2024-06-16 03:43:25-->2024-06-17 04:37:48"),
        ],
    ),
    (
        # The Moon is up in the evening, at different distances of the positions
        START_DAY,
        {**GREY, "maxNights": 2},
        [
            (SOURCE, "2024-06-16 21:47:23-->2024-06-18 04:34:23"),
            (SOURCE_AT_DAWN, "2024-06-16 22:01:47-->2024-06-18 04:38:42"),
        ],
    ),
]


@pytest.fixture
def make_obspar(tmp_path):
    def _make(sunDown=-18, moonDown=-0.5, moonPhase=60, useGreytime=False, maxNights=1):
        cfg = tmp_path / "config.ini"
        cfg.write_text(
            CONFIG.format(
                sunDown=sunDown,
                moonDown=moonDown,
                moonPhase=moonPhase,
                useGreytime=useGreytime,
                maxNights=maxNights,
            )
        )
        obspar = ObservationParameters()
        obspar.from_configfile(cfg)
        return obspar

    return _make


def window(obspar, source=SOURCE):
    """Start and end of the observation period, as ISO strings."""
    period, _altitudes = GetObservationPeriod(START, source, obspar)
    start, end = period.split("-->")
    return start, end


def test_default_window(make_obspar):
    start, end = window(make_obspar())

    # From the Moon set to the start of the astronomical twilight
    assert "2024-06-16 02:10:00" < start < "2024-06-16 02:20:00"
    assert "2024-06-16 04:30:00" < end < "2024-06-16 04:45:00"


def test_sun_altitude_from_configuration(make_obspar):
    _start, end = window(make_obspar(), SOURCE_AT_DAWN)
    _start, end_nautical = window(make_obspar(sunDown=-12), SOURCE_AT_DAWN)

    # Observations are allowed further into the twilight
    assert end_nautical > end
    assert "2024-06-16 05:00:00" < end_nautical < "2024-06-16 05:20:00"


def test_moon_altitude_from_configuration(make_obspar):
    start, end = window(make_obspar())
    start_moon, end_moon = window(make_obspar(moonDown=90))

    # The Moon does not prevent observations anymore
    assert start_moon < start
    assert start_moon.startswith("2024-06-16 00:30")
    assert end_moon == end


def test_grey_time_extends_the_window(make_obspar):
    start_dark, end_dark = window(make_obspar())

    # Moon phase (70%) below the limit: observations start before the Moon set
    start, end = window(make_obspar(moonPhase=80, useGreytime=True))
    assert start < start_dark
    assert start.startswith("2024-06-16 00:30")
    assert end == end_dark

    # Moon phase above the limit: dark time only
    assert window(make_obspar(moonPhase=60, useGreytime=True)) == (
        start_dark,
        end_dark,
    )


def test_visibility_window_computes_each_period_once(make_obspar, monkeypatch):
    calls = []
    precomputed = []

    def fake_period(inputtime0, msource, obspar, ephemeris=None, msourcealtazs=None):
        calls.append((inputtime0, msource))
        precomputed.append((ephemeris, msourcealtazs))
        return "start-->end", msource.dec

    monkeypatch.setattr(RankingObservationTimes, "GetObservationPeriod", fake_period)

    pointings = Table(
        {
            "Pointing": [0, 1],
            "Time": ["2024-06-16 02:30:00", "2024-06-16 02:50:00"],
            "RA[deg]": [240.0, 243.0],
            "DEC[deg]": [20.0, 22.0],
        }
    )
    obspar = make_obspar()
    result = VisibilityWindow(START, pointings, obspar, ".")

    assert len(calls) == len(pointings)
    # The periods start one run duration before the first pointing
    assert all(time == getdate("2024-06-16 02:10:00") for time, _ in calls)
    assert list(result["Observation window"]) == ["start-->end"] * 2
    assert u.allclose(result["Array of zenith angles"], [20.0, 22.0] * u.deg)
    assert "Zenith angles in steps" in result.colnames
    # The positions of the Sun and the Moon are shared by the periods, which
    # get the horizontal coordinates of their position at the same times
    ephemeris = precomputed[0][0]
    period = Time("2024-06-16 02:10:00") + np.linspace(0, 12, 1000) * u.hour
    assert np.all(ephemeris.times == period)
    for (_time, source), (source_ephemeris, altaz) in zip(calls, precomputed):
        assert source_ephemeris is ephemeris
        expected = source.transform_to(AltAz(obstime=period, location=obspar.location))
        assert np.all(altaz.obstime == period)
        assert u.allclose(altaz.alt, expected.alt, rtol=0, atol=1e-9 * u.deg)
        assert u.allclose(altaz.az, expected.az, rtol=0, atol=1e-9 * u.deg)


def altitudes(obspar, sources, times):
    """Altitude in degrees of each position at each time."""
    frame = AltAz(obstime=Time(times)[np.newaxis, :], location=obspar.location)
    return sources[:, np.newaxis].transform_to(frame).alt.deg


@pytest.mark.parametrize("start, parameters, periods", REFERENCE_PERIODS)
def test_observation_period_reference(make_obspar, start, parameters, periods):
    obspar = make_obspar(**parameters)
    sources = [source for source, _period in periods]
    # 1000 times per night, over 12 hours if the first night has started
    hours = (12 if start == START else 24) + 24 * (obspar.maxNights - 1)
    times = Time(start) + np.linspace(0, hours, 1000 * obspar.maxNights) * u.hour
    expected = altitudes(obspar, SkyCoord(sources), times)

    for (source, expected_period), expected_altitudes in zip(periods, expected):
        period, result = GetObservationPeriod(start, source, obspar)

        assert period == expected_period
        assert result.unit == u.deg
        assert result.shape == times.shape
        assert np.allclose(result.deg, expected_altitudes, rtol=0, atol=1e-9)


def test_get_visibility_reference(make_obspar):
    obspar = make_obspar()
    # The three formats of the times of a pointing file
    times = ["2024-06-16 02:30", "2024-06-16 02:50:00", "2024-06-16 04:10:00.5"]
    steps = [*times, "2024-06-16 04:40:00.5"]

    sources = [SOURCE, SOURCE_AT_DAWN, SOURCE_RISING, SOURCE_SOUTH]
    for source, expected in zip(sources, altitudes(obspar, SkyCoord(sources), steps)):
        _window, result = GetVisibility(times, source, 70, obspar.location)

        assert len(result) == len(times) + 1
        assert all(isinstance(altitude, float) for altitude in result)
        assert np.allclose(result, expected, rtol=0, atol=1e-9)
        # The altitudes are the same with another zenith angle cut
        _window, other = GetVisibility(times, source, 50, obspar.location)
        assert other == result

    def get_window(source, maxZenith):
        return GetVisibility(times, source, maxZenith, obspar.location)[0]

    # Altitudes of 49, 45, 27 and 21 deg
    assert get_window(SOURCE, 70) == "02:30:00-04:10:00"
    assert get_window(SOURCE, 50) == "02:30:00-02:50:00"
    assert get_window(SOURCE, 20) == ""
    # Altitudes of 5, 9, 26 and 32 deg: 30 minutes after the last time counts
    # as the last time
    assert get_window(SOURCE_RISING, 70) == "04:10:00-04:10:00"
    assert get_window(SOURCE_RISING, 60) == "04:10:00-04:10:00"
    assert get_window(SOURCE_RISING, 50) == ""


def test_visibility_window_reference(make_obspar):
    times = ["2024-06-16 02:30", "2024-06-16 02:50:00", "2024-06-16 04:10:00.5"]
    sources = SkyCoord([SOURCE, SOURCE_AT_DAWN, SOURCE_RISING])
    pointings = Table(
        {
            "Pointing": [0, 1, 2],
            "Time": times,
            "RA[deg]": sources.ra.deg,
            "DEC[deg]": sources.dec.deg,
        }
    )
    obspar = make_obspar()

    result = VisibilityWindow(None, pointings, obspar, None)

    assert result is pointings
    assert list(result["Observation window"]) == [
        "2024-06-16 02:14:19-->2024-06-16 04:38:28",
        "2024-06-16 02:14:19-->2024-06-16 04:38:28",
        "2024-06-16 03:42:58-->2024-06-16 04:38:28",
    ]

    # Altitudes over the 12 hours that follow the start of the first pointing
    # minus the duration of a pointing
    period = Time("2024-06-16 02:10:00") + np.linspace(0, 12, 1000) * u.hour
    column = result["Array of zenith angles"]
    assert column.unit == u.deg
    assert column.shape == (3, 1000)
    assert np.allclose(column, altitudes(obspar, sources, period), rtol=0, atol=1e-9)

    # Altitudes at the start of each pointing and 30 minutes after the last
    steps = [*times, "2024-06-16 04:40:00.5"]
    column = result["Zenith angles in steps"]
    assert column.shape == (3, 4)
    assert np.allclose(column, altitudes(obspar, sources, steps), rtol=0, atol=1e-9)
    assert np.allclose(column[0], [49.018989, 44.624824, 27.118750, 20.637368])


def test_visibility_window_periods_in_grey_time(make_obspar):
    sources = [SOURCE, SOURCE_AT_DAWN, SOURCE_RISING]
    pointings = Table(
        {
            "Pointing": [0, 1, 2],
            "Time": ["2024-06-16 22:30", "2024-06-16 22:50", "2024-06-17 03:50"],
            "RA[deg]": [source.ra.deg for source in sources],
            "DEC[deg]": [source.dec.deg for source in sources],
        }
    )
    obspar = make_obspar(**GREY, maxNights=2)

    result = VisibilityWindow(None, pointings, obspar, None)

    # The periods are the ones of each position computed on its own. They
    # differ: the Moon is at a different distance of each position.
    start = getdate("2024-06-16 22:10:00")
    assert len(set(result["Observation window"])) == 3
    for source, row in zip(sources, result):
        period, altitude = GetObservationPeriod(start, source, obspar)
        assert row["Observation window"] == period
        assert np.array_equal(row["Array of zenith angles"], altitude.deg)


def test_visibility_window_computes_sun_and_moon_once(make_obspar, monkeypatch):
    bodies = []
    get_body = RankingObservationTimes.get_body

    def counting_get_body(body, *args, **kwargs):
        bodies.append(body)
        return get_body(body, *args, **kwargs)

    monkeypatch.setattr(RankingObservationTimes, "get_body", counting_get_body)

    pointings = Table(
        {
            "Pointing": [0, 1, 2, 3],
            "Time": [f"2024-06-16 02:{minute}" for minute in (10, 25, 40, 55)],
            "RA[deg]": [240.0, 243.0, 246.0, 300.0],
            "DEC[deg]": [20.0, 22.0, 24.0, 30.0],
        }
    )
    VisibilityWindow(None, pointings, make_obspar(), None)

    # The Sun at the start of the period, then the Sun and the Moon during
    # the period: they do not depend on the pointing
    assert sorted(bodies) == ["moon", "sun", "sun"]


def test_get_visibility_below_the_zenith_cut(make_obspar):
    obspar = make_obspar()
    times = ["2024-06-16 02:30", "2024-06-16 02:50"]

    window, altitudes = GetVisibility(
        times, SOURCE_RISING, obspar.maxZenith, obspar.location
    )

    # Below the cut at the start of the pointings and 30 minutes after the
    # last one: there is no window, instead of an IndexError
    assert window == ""
    assert len(altitudes) == len(times) + 1
    assert all(0 < altitude < 90 - obspar.maxZenith for altitude in altitudes)


def test_visibility_window_of_a_pointing_below_the_zenith_cut(make_obspar):
    pointings = Table(
        {
            "Pointing": [0, 1],
            "Time": ["2024-06-16 02:30", "2024-06-16 02:50"],
            "RA[deg]": [SOURCE.ra.deg, SOURCE_RISING.ra.deg],
            "DEC[deg]": [SOURCE.dec.deg, SOURCE_RISING.dec.deg],
        }
    )
    obspar = make_obspar()

    result = VisibilityWindow(START, pointings, obspar, ".")

    # The second position is too low during the pointings. Its observation
    # window starts later, when it is above the zenith angle cut.
    assert np.all(result["Zenith angles in steps"][1] < 90 - obspar.maxZenith)
    first, second = (window.split("-->") for window in result["Observation window"])
    assert "2024-06-16 02:10:00" < first[0] < "2024-06-16 02:20:00"
    assert "2024-06-16 03:35:00" < second[0] < "2024-06-16 03:50:00"
    assert "2024-06-16 04:30:00" < first[1] == second[1] < "2024-06-16 04:45:00"


def test_evolution_plot_time_axis_is_continuous(make_obspar, tmp_path):
    # The last pointing is not consecutive to the others
    pointings = Table(
        {
            "Pointing": [0, 1, 2],
            "Time": ["2024-06-16 02:30", "2024-06-16 02:50", "2024-06-16 04:10"],
            "RA[deg]": [240.0, 243.0, 300.0],
            "DEC[deg]": [20.0, 22.0, 30.0],
            "Pgw": [0.02, 0.05, 0.01],
            "Pgal": [0.03, 0.01, 0.02],
        }
    )
    obspar = make_obspar()
    fig = EvolutionPlot(pointings, tmp_path, "LST", obspar)

    assert (tmp_path / "AltitudevsTime_LST.png").exists()
    curves = [line for line in fig.axes[0].get_lines() if line.get_label()[0] != "_"]
    assert len(curves) == len(pointings)

    for line in curves:
        times = Time(list(line.get_xdata()))
        # From the start of the first pointing to the end of the last one,
        # without jumps over the gap between the pointings
        assert abs(times[0] - Time("2024-06-16 02:30")) < 1 * u.s
        assert abs(times[-1] - Time("2024-06-16 04:30")) < 1 * u.s
        assert np.diff(times.mjd).max() * u.day <= 1 * u.min

        # The curve is the one of the pointing given in its label
        ra, dec = (
            float(re.search(rf"{name}:(\S+)", line.get_label()).group(1))
            for name in ("ra", "dec")
        )
        expected = (
            SkyCoord(ra, dec, unit="deg")
            .transform_to(AltAz(obstime=times, location=obspar.location))
            .alt.deg
        )
        assert np.allclose(line.get_ydata(), expected)


def test_evolution_plot_distinguishes_many_pointings(make_obspar, tmp_path):
    n = 20
    pointings = Table(
        {
            "Pointing": range(n),
            "Time": [
                f"2024-06-16 {2 + i // 6:02d}:{10 * (i % 6):02d}" for i in range(n)
            ],
            "RA[deg]": np.linspace(230.0, 260.0, n),
            "DEC[deg]": np.linspace(10.0, 40.0, n),
            "Pgw": np.linspace(0.05, 0.01, n),
            "Pgal": np.full(n, 0.01),
        }
    )
    fig = EvolutionPlot(pointings, tmp_path, "LST", make_obspar())
    curves = [line for line in fig.axes[0].get_lines() if line.get_label()[0] != "_"]

    # The 8 most probable pointings have distinct colors and solid lines, the
    # next ones reuse the colors with another line style
    colors = [line.get_color() for line in curves]
    assert len(set(colors[:8])) == 8
    assert all(line.get_linestyle() == "-" for line in curves[:8])
    assert colors[8:16] == colors[:8]
    assert all(line.get_linestyle() != "-" for line in curves[8:])
