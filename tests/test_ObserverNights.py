"""Nights and Moon intervals of ``Observer`` against the altitudes of the bodies.

skyfield looks for risings and settings between altitudes sampled every 6
hours by default: a night shorter than that, or the few hours that the Moon
spends above a high limit, were found or not according to the start time.
"""

import datetime

import numpy as np
import pytest

from tilepy.include.PointingTools import Observer

UTC = datetime.UTC
MINUTE = datetime.timedelta(minutes=1)


def utc(text):
    return datetime.datetime.fromisoformat(text).replace(tzinfo=UTC)


def make_observer(longitude, latitude, elevation, moon_altitude, moon_phase):
    return Observer(
        longitude=longitude,
        latitude=latitude,
        elevation=elevation,
        run_duration=datetime.timedelta(minutes=15),
        minimal_run_duration=datetime.timedelta(minutes=10),
        max_sun_altitude=-18,
        max_moon_altitude=moon_altitude,
        max_moon_phase=moon_phase,
    )


# Dark time at 44 and 52 degrees north, where the nights of May and June last
# from a few minutes to 4 hours, and at 29 degrees north
MID = (5.71, 43.93, 650, -0.5, -1.0)
NORTH = (0.0, 52.0, 100, -0.5, -1.0)
LOW = (-17.5, 28.75, 2200, -0.5, -1.0)
# Grey time: the Moon may be above 65 degrees if less than 60% of it is lit
GREY = (16.5, -23.27, 1800, 65, 0.60)


def altitude(observer, body, times):
    position = (observer.observatory_location + observer.eph["earth"]).at(
        observer.timescale_converter.from_datetimes(times)
    )
    return position.observe(observer.eph[body]).apparent().altaz()[0].degrees


def is_inside(intervals, times):
    return np.array([any(a <= time <= b for a, b in intervals) for time in times])


def near_a_bound(intervals, times):
    bounds = [bound for interval in intervals for bound in interval]
    return np.array([any(abs(time - b) <= MINUTE for b in bounds) for time in times])


CASES = {
    "short night, 7 h before": (MID, "2025-06-24 15:00:00", 1),
    "short night, 1 h before": (MID, "2025-06-24 21:00:00", 1),
    "short nights": (MID, "2025-06-24 15:00:00", 3),
    "shorter nights": (NORTH, "2025-05-13 12:00:00", 3),
    "Moon above the limit for 4 h": (GREY, "2025-06-12 06:00:00", 1),
    "Moon above the limit, 3 nights": (GREY, "2025-06-09 06:00:00", 3),
    "long night": (LOW, "2025-12-18 18:00:00", 2),
    "long night, grey time": ((-17.5, 28.75, 2200, 65, 0.60), "2025-12-04 12:00:00", 2),
}


@pytest.mark.parametrize("name", list(CASES))
def test_intervals_agree_with_the_altitudes(name):
    site, start, nights = CASES[name]
    observer = make_observer(*site)
    start = utc(start)
    stop = start + datetime.timedelta(days=nights + 1)
    times = [start + k * MINUTE for k in range((nights + 1) * 24 * 60)]

    sun = observer.get_sun_constraint_time_interval(start, stop, nights)
    moon = observer.get_moon_constraint_time_interval(start, stop)

    # The first nights of the range, one after the other
    sun_is_down = altitude(observer, "sun", times) < observer.max_sun_altitude
    assert len(sun) == nights
    checked = np.array([time <= sun[-1][1] for time in times])
    checked &= ~near_a_bound(sun, times)
    assert np.array_equal(is_inside(sun, times)[checked], sun_is_down[checked])

    # The Moon is below its limit, or dim enough
    phase = (
        observer.eph["earth"]
        .at(observer.timescale_converter.from_datetimes(times))
        .observe(observer.eph["moon"])
        .apparent()
        .fraction_illuminated(observer.eph["sun"])
    )
    moon_is_fine = altitude(observer, "moon", times) < observer.max_moon_altitude
    moon_is_fine |= phase < observer.max_moon_phase
    checked = ~near_a_bound(moon, times)
    assert np.array_equal(is_inside(moon, times)[checked], moon_is_fine[checked])


@pytest.mark.parametrize("hour", [3, 6, 9, 12, 15, 18, 21])
def test_short_night_does_not_depend_on_the_start_time(hour):
    """The night of 3 h 43 min that follows, not the one of the next day."""
    observer = make_observer(*MID)
    start = utc("2025-06-24 00:00:00") + datetime.timedelta(hours=hour)

    night = observer.get_sun_constraint_time_interval(
        start, start + datetime.timedelta(days=2), 1
    )
    runs = observer.get_time_window(start, 1)

    assert len(night) == 1
    assert abs(night[0][0] - utc("2025-06-24 21:48:18")) < datetime.timedelta(seconds=2)
    assert abs(night[0][1] - utc("2025-06-25 01:31:17")) < datetime.timedelta(seconds=2)
    assert len(runs) == 15
    assert runs[0] == night[0][0]


def test_no_run_while_the_moon_is_above_the_grey_limit():
    """Full Moon above 65 degrees from 22:28:45 to 02:11:53."""
    observer = make_observer(*GREY)

    runs = observer.get_time_window(utc("2025-06-12 06:00:00"), 1)

    moon_rise, moon_set = utc("2025-06-12 22:28:45"), utc("2025-06-13 02:11:53")
    before = [run for run in runs if run < moon_rise]
    after = [run for run in runs if run >= moon_rise]
    # 4 h 53 min of the night before, 2 h until the end of the night after
    assert len(before) == 19
    assert abs(before[0] - utc("2025-06-12 17:35:49")) < datetime.timedelta(seconds=2)
    assert len(after) == 8
    assert abs(after[0] - moon_set) < datetime.timedelta(seconds=2)


@pytest.mark.parametrize("nights", [1, 2, 3])
def test_fewer_nights_than_requested(nights):
    """Last night of the spring at 52 degrees north: the Sun stays above -18 degrees."""
    observer = make_observer(*NORTH)
    start = utc("2025-05-19 23:54:00")
    stop = start + datetime.timedelta(days=nights + 1)

    night = observer.get_sun_constraint_time_interval(start, stop, nights)

    assert len(night) == 1
    assert night[0][0] == start
    assert abs(night[0][1] - utc("2025-05-20 00:03:10")) < datetime.timedelta(seconds=2)
    # 9 minutes are less than a run
    assert observer.get_time_window(start, nights) == []
