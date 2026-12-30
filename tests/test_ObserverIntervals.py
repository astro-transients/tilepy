"""Interval arithmetic of ``Observer``: excluded time windows and intersections.

``Observer.veto_time_interval`` used to sample each observation window every
second and to keep the samples outside of the excluded windows. The values of
``SAMPLED`` were produced that way: the bounds are those of the first and last
samples kept, up to one second inside the exact ones.
"""

import datetime

import pytest
import pytz
import synthetic_cases as sc
from astropy.time import Time

from tilepy.include.PointingTools import (
    GetExcludedTimeWindows,
    NightDarkObservation,
    Observer,
)

UTC = datetime.UTC
SECOND = datetime.timedelta(seconds=1)


def utc(text):
    return datetime.datetime.fromisoformat(text).replace(tzinfo=UTC)


@pytest.fixture(scope="module")
def observer():
    return Observer(
        longitude=-17.5,
        latitude=28.75,
        elevation=2200,
        run_duration=datetime.timedelta(minutes=15),
        minimal_run_duration=datetime.timedelta(minutes=10),
        max_sun_altitude=-18,
        max_moon_altitude=-0.5,
        max_moon_phase=-1.0,
    )


FIRST = ["2025-12-19 00:10:07.250000", "2025-12-19 03:30:40.900000"]
SECOND_NIGHT = ["2025-12-20 00:10:30", "2025-12-20 02:31:00"]


def intervals():
    return [
        [utc(FIRST[0]), utc(FIRST[1])],
        [utc(SECOND_NIGHT[0]), utc(SECOND_NIGHT[1])],
    ]


VETOES = {
    "inside": [["2025-12-19 01:06:00", "2025-12-19 02:34:00"]],
    "over the start": [["2025-12-18 23:00:00", "2025-12-19 01:00:00"]],
    "over the end": [["2025-12-19 03:00:00", "2025-12-19 08:00:00"]],
    "covering": [["2025-12-18 23:00:00", "2025-12-19 08:00:00"]],
    "several": [
        ["2025-12-19 00:21:00", "2025-12-19 00:40:00"],
        ["2025-12-19 01:06:00", "2025-12-19 02:34:00"],
        ["2025-12-20 01:00:00", "2025-12-20 01:30:30"],
    ],
    "overlapping each other": [
        ["2025-12-19 01:00:00", "2025-12-19 02:00:00"],
        ["2025-12-19 01:30:00", "2025-12-19 02:30:00"],
    ],
    "nested and unsorted": [
        ["2025-12-19 02:40:00", "2025-12-19 02:50:00"],
        ["2025-12-19 01:00:00", "2025-12-19 02:00:00"],
        ["2025-12-19 01:10:00", "2025-12-19 01:20:00"],
    ],
    "outside": [["2025-12-19 10:00:00", "2025-12-19 12:00:00"]],
    "between the intervals": [["2025-12-19 03:30:41", "2025-12-20 00:10:30"]],
    "three seconds": [["2025-12-19 01:00:00", "2025-12-19 01:00:03"]],
    "fractions of a second": [["2025-12-19 01:06:00.5", "2025-12-19 02:34:00.25"]],
    "leaving 1.25 s": [["2025-12-19 00:10:08.5", "2025-12-19 08:00:00"]],
    "T separator": [["2025-12-19T01:06:00", "2025-12-19T02:34:00"]],
    "stop before start": [["2025-12-19 02:34:00", "2025-12-19 01:06:00"]],
    "none": [],
}

UNTOUCHED = [
    ["2025-12-19 00:10:07.250000", "2025-12-19 03:30:40.250000"],
    ["2025-12-20 00:10:30.000000", "2025-12-20 02:31:00.000000"],
]
INSIDE = [
    ["2025-12-19 00:10:07.250000", "2025-12-19 01:05:59.528590"],
    ["2025-12-19 02:34:00.967503", "2025-12-19 03:30:40.250000"],
    ["2025-12-20 00:10:30.000000", "2025-12-20 02:31:00.000000"],
]

# Output of the sampling implementation
SAMPLED = {
    "inside": INSIDE,
    "over the start": [
        ["2025-12-19 01:00:00.498753", "2025-12-19 03:30:40.250000"],
        ["2025-12-20 00:10:30.000000", "2025-12-20 02:31:00.000000"],
    ],
    "over the end": [
        ["2025-12-19 00:10:07.250000", "2025-12-19 02:59:59.096991"],
        ["2025-12-20 00:10:30.000000", "2025-12-20 02:31:00.000000"],
    ],
    "covering": [["2025-12-20 00:10:30.000000", "2025-12-20 02:31:00.000000"]],
    "several": [
        ["2025-12-19 00:10:07.250000", "2025-12-19 00:20:59.304189"],
        ["2025-12-19 00:40:00.399019", "2025-12-19 01:05:59.528590"],
        ["2025-12-19 02:34:00.967503", "2025-12-19 03:30:40.250000"],
        ["2025-12-20 00:10:30.000000", "2025-12-20 00:59:59.352236"],
        ["2025-12-20 01:30:30.569463", "2025-12-20 02:31:00.000000"],
    ],
    "overlapping each other": [
        ["2025-12-19 00:10:07.250000", "2025-12-19 00:59:59.498670"],
        ["2025-12-19 02:30:00.947557", "2025-12-19 03:30:40.250000"],
        ["2025-12-20 00:10:30.000000", "2025-12-20 02:31:00.000000"],
    ],
    "nested and unsorted": [
        ["2025-12-19 00:10:07.250000", "2025-12-19 00:59:59.498670"],
        ["2025-12-19 02:00:00.797955", "2025-12-19 02:39:59.997340"],
        ["2025-12-19 02:50:00.047207", "2025-12-19 03:30:40.250000"],
        ["2025-12-20 00:10:30.000000", "2025-12-20 02:31:00.000000"],
    ],
    "outside": UNTOUCHED,
    "between the intervals": UNTOUCHED,
    "three seconds": [
        ["2025-12-19 00:10:07.250000", "2025-12-19 00:59:59.498670"],
        ["2025-12-19 01:00:03.499003", "2025-12-19 03:30:40.250000"],
        ["2025-12-20 00:10:30.000000", "2025-12-20 02:31:00.000000"],
    ],
    "fractions of a second": INSIDE,
    "leaving 1.25 s": [
        ["2025-12-19 00:10:07.250000", "2025-12-19 00:10:08.250083"],
        ["2025-12-20 00:10:30.000000", "2025-12-20 02:31:00.000000"],
    ],
    "T separator": INSIDE,
    "stop before start": UNTOUCHED,
    "none": UNTOUCHED,
}


def assert_same_within_a_second(result, expected):
    assert len(result) == len(expected)
    for interval, reference in zip(result, expected):
        assert isinstance(interval, list)
        for time, text in zip(interval, reference, strict=True):
            assert isinstance(time, datetime.datetime)
            assert time.utcoffset() == datetime.timedelta(0)
            assert abs(time - utc(text)) <= SECOND, (time, text)


@pytest.mark.parametrize("name", list(VETOES))
def test_veto_agrees_with_the_sampling(observer, name):
    result = observer.veto_time_interval(intervals(), VETOES[name])
    assert_same_within_a_second(result, SAMPLED[name])


EXCLUDED_AS = {
    "aware datetime": [utc("2025-12-19 01:06:00"), utc("2025-12-19 02:34:00")],
    "naive datetime": [
        datetime.datetime(2025, 12, 19, 1, 6),
        datetime.datetime(2025, 12, 19, 2, 34),
    ],
    "other timezone": [
        datetime.datetime.fromisoformat("2025-12-19 02:06:00+01:00"),
        datetime.datetime.fromisoformat("2025-12-19 03:34:00+01:00"),
    ],
    "astropy Time": [Time("2025-12-19 01:06:00"), Time("2025-12-19 02:34:00")],
}


@pytest.mark.parametrize("name", list(EXCLUDED_AS))
def test_excluded_windows_as_times(observer, name):
    result = observer.veto_time_interval(intervals(), [EXCLUDED_AS[name]])
    assert_same_within_a_second(result, INSIDE)


INTERVAL_AS = {
    "naive": [
        datetime.datetime(2025, 12, 19, 0, 10, 7, 250000),
        datetime.datetime(2025, 12, 19, 3, 30, 40, 900000),
    ],
    "pytz": [
        pytz.utc.localize(datetime.datetime(2025, 12, 19, 0, 10, 7, 250000)),
        pytz.utc.localize(datetime.datetime(2025, 12, 19, 3, 30, 40, 900000)),
    ],
    "other timezone": [
        datetime.datetime.fromisoformat("2025-12-19 01:10:07.250000+01:00"),
        datetime.datetime.fromisoformat("2025-12-19 04:30:40.900000+01:00"),
    ],
}


@pytest.mark.parametrize("name", list(INTERVAL_AS))
def test_intervals_in_other_timezones(observer, name):
    result = observer.veto_time_interval([INTERVAL_AS[name]], VETOES["inside"])
    assert_same_within_a_second(result, INSIDE[:2])


# Start of the runs of the night of 2025-12-18 at the site of ``observer``: 43
# runs of 15 minutes from 19:40:33.33 without excluded window
RUNS_SAMPLED = {
    # 22 runs from 19:40:33.33, 16 from 02:34:00.96
    "inside": (
        [["2025-12-19 01:06:00", "2025-12-19 02:34:00"]],
        [("2025-12-18 19:40:33.328464", 22), ("2025-12-19 02:34:00.961796", 16)],
    ),
    "several": (
        [
            ["2025-12-18 21:21:00", "2025-12-18 21:40:00"],
            ["2025-12-19 01:06:00", "2025-12-19 02:34:00"],
            ["2025-12-19 06:00:00", "2025-12-19 09:00:00"],
        ],
        [
            ("2025-12-18 19:40:33.328464", 7),
            ("2025-12-18 21:40:00.511440", 14),
            ("2025-12-19 02:34:00.961796", 14),
        ],
    ),
}


@pytest.mark.parametrize("name", list(RUNS_SAMPLED))
def test_runs_agree_with_the_sampling(observer, name):
    excluded, blocks = RUNS_SAMPLED[name]
    expected = [
        utc(first) + k * observer.run_duration
        for first, n_runs in blocks
        for k in range(n_runs)
    ]

    runs = observer.get_time_window(utc("2025-12-18 18:00:00"), 1, excluded)

    assert len(runs) == len(expected)
    for run, reference in zip(runs, expected):
        assert abs(run - reference) <= SECOND


def test_runs_without_excluded_window(observer):
    runs = observer.get_time_window(utc("2025-12-18 18:00:00"), 1)
    assert len(runs) == 43
    assert abs(runs[0] - utc("2025-12-18 19:40:33.328464")) < SECOND
    assert runs[-1] - runs[0] == 42 * observer.run_duration


# ---------------------------------------------------------------------------
# Exact bounds
# ---------------------------------------------------------------------------


def test_bounds_are_those_of_the_intervals_and_of_the_windows(observer):
    result = observer.veto_time_interval(intervals(), VETOES["several"])

    assert result == [
        [utc(FIRST[0]), utc("2025-12-19 00:21:00")],
        [utc("2025-12-19 00:40:00"), utc("2025-12-19 01:06:00")],
        [utc("2025-12-19 02:34:00"), utc(FIRST[1])],
        [utc(SECOND_NIGHT[0]), utc("2025-12-20 01:00:00")],
        [utc("2025-12-20 01:30:30"), utc(SECOND_NIGHT[1])],
    ]


def test_no_empty_interval_is_left(observer):
    """Windows that start or stop at a bound of an interval."""
    excluded = [
        [FIRST[0], "2025-12-19 01:00:00"],
        ["2025-12-19 03:00:00", FIRST[1]],
        [SECOND_NIGHT[0], SECOND_NIGHT[1]],
    ]

    result = observer.veto_time_interval(intervals(), excluded)

    assert result == [[utc("2025-12-19 01:00:00"), utc("2025-12-19 03:00:00")]]


def test_spaces_around_the_times_are_ignored(observer):
    excluded = [["2025-12-19 01:06:00 ", " 2025-12-19 02:34:00"]]

    result = observer.veto_time_interval(intervals()[:1], excluded)

    assert result == [
        [utc(FIRST[0]), utc("2025-12-19 01:06:00")],
        [utc("2025-12-19 02:34:00"), utc(FIRST[1])],
    ]


def test_time_that_cannot_be_read(observer):
    with pytest.raises(ValueError, match="Cannot read 'tomorrow' as a time"):
        observer.veto_time_interval(intervals(), [["2025-12-19 01:06:00", "tomorrow"]])


def test_cost_does_not_depend_on_the_length_of_the_interval(observer):
    """400 days would be 35 million samples of one second."""
    start = utc("2025-01-01 00:00:00")
    stop = start + datetime.timedelta(days=400)
    excluded = [
        [
            start + datetime.timedelta(days=day),
            start + datetime.timedelta(days=day, hours=6),
        ]
        for day in range(-1, 401)
    ]

    result = observer.veto_time_interval([[start, stop]], excluded)

    assert len(result) == 400
    assert result[0] == [utc("2025-01-01 06:00:00"), utc("2025-01-02 00:00:00")]
    assert all(b - a == datetime.timedelta(hours=18) for a, b in result)


# ---------------------------------------------------------------------------
# File of excluded time windows
# ---------------------------------------------------------------------------

WINDOWS = [
    ["2025-12-19 00:01:00", "2025-12-19 00:20:00"],
    ["2025-12-19 01:06:00", "2025-12-19 04:34:00"],
]


def write(tmp_path, text):
    path = tmp_path / "veto.txt"
    path.write_text(text)
    return str(path)


def test_file_of_excluded_windows(tmp_path):
    text = "".join(f"{start},{stop}\n" for start, stop in WINDOWS)
    assert GetExcludedTimeWindows(write(tmp_path, text)) == WINDOWS
    # A single line gives a single window
    assert GetExcludedTimeWindows(write(tmp_path, text.splitlines()[0])) == WINDOWS[:1]


def test_file_with_spaces_comments_and_empty_lines(tmp_path):
    text = (
        "# start, stop (UTC)\n"
        "2025-12-19 00:01:00, 2025-12-19 00:20:00\n"
        "\n"
        "  2025-12-19 01:06:00 ,2025-12-19 04:34:00   # maintenance\n"
    )
    assert GetExcludedTimeWindows(write(tmp_path, text)) == WINDOWS


def test_file_without_window(tmp_path):
    assert GetExcludedTimeWindows(write(tmp_path, "")) == []
    assert GetExcludedTimeWindows(write(tmp_path, "# nothing tonight\n")) == []


def test_file_with_a_window_that_ends_before_its_start(tmp_path):
    text = "2025-12-19 04:34:00,2025-12-19 01:06:00\n2025-12-19 00:01:00,2025-12-19 00:20:00\n"
    assert GetExcludedTimeWindows(write(tmp_path, text)) == WINDOWS[:1]


@pytest.mark.parametrize(
    "line",
    [
        "2025-12-19 01:06:00",
        "2025-12-19 01:06:00,later",
        "2025-12-19 01:06:00;2025-12-19 04:34:00",
    ],
)
def test_file_with_a_line_that_is_not_a_window(tmp_path, line):
    path = write(tmp_path, f"2025-12-19 00:01:00,2025-12-19 00:20:00\n{line}\n")
    with pytest.raises(ValueError, match="veto.txt, line 2"):
        GetExcludedTimeWindows(path)


def test_runs_of_a_night_with_a_file_of_excluded_windows(tmp_path):
    """The file is read with spaces after the commas."""
    cfg = sc.write_config(tmp_path / "config.ini", **sc.SITE_A)
    obspar = sc.make_obspar(cfg, tmp_path / "unused.fits", tmp_path)
    start = utc("2025-12-18 18:00:00")
    all_runs = NightDarkObservation(start, obspar)

    obspar.vetoWindowsFile = write(
        tmp_path, "2025-12-19 01:06:00, 2025-12-19 02:34:00\n"
    )
    runs = NightDarkObservation(start, obspar)

    veto_start, veto_stop = utc("2025-12-19 01:06:00"), utc("2025-12-19 02:34:00")
    duration = datetime.timedelta(minutes=obspar.duration)
    minimal = datetime.timedelta(minutes=obspar.minDuration)
    before = [run for run in runs if run < veto_start]
    after = [run for run in runs if run >= veto_start]
    # Same runs as without the file while more than minDuration is left before
    # the window, then runs every 15 minutes from the end of the window
    assert len(before) == 22
    assert before == [run for run in all_runs if veto_start - run > minimal]
    assert len(after) == 16
    assert after == [veto_stop + k * duration for k in range(16)]


# ---------------------------------------------------------------------------
# Intersection of two lists of intervals
# ---------------------------------------------------------------------------


def hours(*bounds):
    """Intervals from pairs of hours of 2025-12-19."""
    day = utc("2025-12-19 00:00:00")
    return [
        [day + datetime.timedelta(hours=start), day + datetime.timedelta(hours=stop)]
        for start, stop in bounds
    ]


INTERSECTIONS = {
    "overlap": ([(0, 4)], [(2, 6)], [(2, 4)]),
    "nested": ([(0, 10)], [(2, 3), (5, 6)], [(2, 3), (5, 6)]),
    "disjoint": ([(0, 1)], [(2, 3)], []),
    "several": (
        [(0, 3), (5, 9), (11, 12)],
        [(1, 6), (8, 20)],
        [(1, 3), (5, 6), (8, 9), (11, 12)],
    ),
    "same": ([(1, 2), (3, 4)], [(1, 2), (3, 4)], [(1, 2), (3, 4)]),
    "empty": ([], [(1, 2)], []),
    # Intervals that only share a bound have no time in common
    "touching": ([(0, 2), (4, 6)], [(2, 4)], []),
}


@pytest.mark.parametrize("name", list(INTERSECTIONS))
def test_interval_intersection(observer, name):
    first, second, expected = INTERSECTIONS[name]
    assert observer.compute_interval_intersection(hours(*first), hours(*second)) == (
        hours(*expected)
    )
    assert observer.compute_interval_intersection(hours(*second), hours(*first)) == (
        hours(*expected)
    )
