"""
Exposures of a satellite around the South Atlantic Anomaly.

A passage through the SAA interrupts the exposures like a veto window or the
end of the night: an exposure is shortened to end at the entry if at least
``minDuration`` is left, and otherwise the next one starts at the exit.
"""

import datetime as dt
from itertools import pairwise
from types import SimpleNamespace

import pytest
import synthetic_cases as sc

from tilepy.include.PointingTools import (
    GetSatelliteName,
    GetSatelliteTime,
    Tools,
    saa_passages,
)
from tilepy.include.TilingDetermination import _blocked, _site_runs

UTC = dt.UTC
DATASET = str(sc.REPO_ROOT / "dataset")
THRESHOLD = 26500
START = sc.SPACE_TIME.replace(tzinfo=UTC)
MINUTE = dt.timedelta(minutes=1)
SECOND = dt.timedelta(seconds=1)


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return sc.Inputs(tmp_path_factory.mktemp("space"))


@pytest.fixture(scope="module")
def satellite(inputs):
    return GetSatelliteName("SYNTHSAT", str(inputs.tle))


def in_saa(satellite, time, threshold=THRESHOLD):
    """The test at one time, as the schedulers made it before."""
    return Tools.is_in_saa_opt(
        satellite, GetSatelliteTime(satellite, time), threshold, DATASET
    )


def exposures(table):
    """Start and end of the exposures of a schedule, with the UTC timezone."""
    result = []
    for row in table:
        begin = dt.datetime.fromisoformat(str(row["Time[UTC]"])).replace(tzinfo=UTC)
        result.append((begin, begin + float(row["Duration"]) * MINUTE))
    return result


def assert_outside_the_saa(satellite, table):
    """No exposure touches the SAA: tested every 15 seconds and at both ends."""
    spans = exposures(table)
    for begin, end in spans:
        time = begin
        while time < end:
            assert not in_saa(satellite, time), (begin, end, time)
            time += 15 * SECOND
        assert not in_saa(satellite, end), (begin, end)
    for (_, end), (begin, _) in pairwise(spans):
        assert begin >= end


# ---------------------------------------------------------------------------
# Passages
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("threshold", [21000, THRESHOLD])
def test_passages_agree_with_the_test_at_one_time(satellite, threshold):
    stop = START + dt.timedelta(hours=6)
    passages = saa_passages(satellite, START, stop, threshold, DATASET)
    assert len(passages) >= 2
    for entry, leave in passages:
        # Known to the second at both ends
        assert not in_saa(satellite, entry, threshold)
        assert in_saa(satellite, entry + SECOND, threshold)
        assert in_saa(satellite, leave - SECOND, threshold)
        assert not in_saa(satellite, leave, threshold)
    time = START
    while time < stop:
        inside = any(entry < time < leave for entry, leave in passages)
        assert in_saa(satellite, time, threshold) == inside, time
        time += 97 * SECOND


def test_passage_under_way_is_cut_at_the_period(satellite):
    entry, leave = saa_passages(
        satellite, START, START + dt.timedelta(hours=1), THRESHOLD, DATASET
    )[0]
    inside = entry + (leave - entry) / 2
    ((first, last),) = saa_passages(
        satellite, inside, leave + MINUTE, THRESHOLD, DATASET
    )
    # The tests are made at whole seconds after the start of the period
    assert first == inside
    assert abs(last - leave) <= SECOND
    assert saa_passages(satellite, START, inside, THRESHOLD, DATASET) == [
        (entry, inside)
    ]


def test_no_passage_without_threshold(satellite):
    # No coefficient file is read either
    assert saa_passages(satellite, START, START + 90 * MINUTE, 0, None) == []


# ---------------------------------------------------------------------------
# The rule, on the run generator
# ---------------------------------------------------------------------------


def satellite_parameters(**overrides):
    values = {
        "base": "space",
        "obs_name": "SAT",
        "duration": 15,
        "minDuration": 10,
        "vetoWindowsFile": None,
        "useGreytime": False,
        "timeResolution": "minutes",
    }
    return SimpleNamespace(**{**values, **overrides})


def runs(obs, blocked, minutes=90, **options):
    """Start (minutes after START) and length of the exposures."""
    remaining = {id(obs): 99}

    class Budget(dict):
        def __getitem__(self, key):
            return remaining[id(key)]

    generator = _site_runs(
        obs, START, START + minutes * MINUTE, Budget(), blocked=blocked, **options
    )
    return [
        ((begin - START).total_seconds() / 60, length) for begin, _, length in generator
    ]


PASSAGE = [(START + dt.timedelta(minutes=12, seconds=13), START + 40 * MINUTE)]


def test_exposure_ends_at_the_entry_if_the_minimum_fits():
    # 12 min 13 s before the entry: more than minDuration, written as 12 min
    assert runs(satellite_parameters(), PASSAGE) == [
        (0, 12.0),
        (40, 15.0),
        (55, 15.0),
        (70, 15.0),
    ]


def test_exact_length_with_seconds():
    obs = satellite_parameters(timeResolution="seconds")
    first = runs(obs, PASSAGE)[0]
    assert first == (0, pytest.approx(12 + 13 / 60))


def test_next_exposure_starts_at_the_exit_if_the_minimum_does_not_fit():
    obs = satellite_parameters(minDuration=13)
    assert runs(obs, PASSAGE) == [(40, 15.0), (55, 15.0), (70, 15.0)]


@pytest.mark.parametrize("minimum", [None, 0])
def test_satellite_without_minimum_takes_complete_exposures(minimum):
    obs = satellite_parameters(minDuration=minimum)
    assert runs(obs, PASSAGE) == [(40, 15.0), (55, 15.0), (70, 15.0)]
    # The last exposure does not fit before the end of the period either
    assert runs(obs, [], minutes=40) == [(0, 15.0), (15, 15.0)]


def test_passage_at_the_start_and_overlapping_intervals():
    blocked = [
        (START - MINUTE, START + 5 * MINUTE),
        (START + 4 * MINUTE, START + 8 * MINUTE),
        (START + 30 * MINUTE, START + 31 * MINUTE),
    ]
    assert _blocked(blocked) == [
        (START - MINUTE, START + 8 * MINUTE),
        (START + 30 * MINUTE, START + 31 * MINUTE),
    ]
    assert runs(satellite_parameters(), blocked, minutes=60) == [
        (8, 15.0),
        (31, 15.0),
        (46, 14.0),
    ]


def test_veto_windows_and_passages_follow_the_same_rule(tmp_path):
    veto = tmp_path / "veto.txt"
    veto.write_text(
        f"{PASSAGE[0][0]:%Y-%m-%d %H:%M:%S},{PASSAGE[0][1]:%Y-%m-%d %H:%M:%S}\n"
    )
    with_veto = runs(satellite_parameters(vetoWindowsFile=str(veto)), [])
    assert with_veto == runs(satellite_parameters(), PASSAGE)


def test_step_of_the_dedicated_scheduler():
    # A step of 3 minutes: the minimum cannot be longer than a complete exposure
    obs = satellite_parameters(duration=90)
    result = runs(obs, PASSAGE, minutes=60, step=3 * MINUTE)
    assert result[:5] == [(0, 3.0), (3, 3.0), (6, 3.0), (9, 3.0), (40, 3.0)]
    assert all(length == 3.0 for _, length in result)


# ---------------------------------------------------------------------------
# The schedulers
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("dimension", ["2D", "3D"])
def test_space_schedule_avoids_the_saa(inputs, satellite, tmp_path, dimension):
    case = sc.case_space_3d if dimension == "3D" else sc.case_space_2d
    table = case(inputs, tmp_path, duration=90, EarthDown=28)
    spans = exposures(table)
    assert len(spans) > 0
    assert_outside_the_saa(satellite, table)
    # Exposures on both sides of the passage that starts at 02:42:13
    entry, leave = saa_passages(
        satellite, START, START + 90 * MINUTE, THRESHOLD, DATASET
    )[0]
    assert any(end <= entry for _, end in spans)
    after = [begin for begin, _ in spans if begin >= leave]
    # After the passage the exposures follow each other from the exit, not
    # from the time steps counted from the start of the schedule
    assert after or dimension == "3D"  # no field of the 3D grid is visible then
    for begin in after:
        assert (begin - leave.replace(microsecond=0)) % (3 * MINUTE) == 0 * MINUTE
    assert (leave.replace(microsecond=0) - START) % (3 * MINUTE) != 0 * MINUTE
    assert len(set(zip(table["RA[deg]"], table["DEC[deg]"]))) == len(table)


def mixed_campaign(inputs, directory, **satellite_options):
    """A telescope and a satellite that takes 20 minute exposures."""
    ground = sc.make_obspar(
        inputs.config(maxRuns=4), inputs.map2d, directory, obs_time=sc.SPACE_TIME
    )
    space = sc.make_obspar(
        inputs.config(**sc._space(inputs, duration=20, maxRuns=6, **satellite_options)),
        inputs.map2d,
        directory,
        obs_time=sc.SPACE_TIME,
        dataset_dir=DATASET,
    )
    table, _ = sc.PGWinFoV_NObs(
        sc._skymap(ground), "TEST", sc.SPACE_TIME, None, [ground, space], str(directory)
    )
    return table[table["ObsName"] == "SYNTHSAT"], table[table["ObsName"] == "SITE-A"]


def test_satellite_of_a_campaign_avoids_the_saa(inputs, satellite, tmp_path):
    space, ground = mixed_campaign(inputs, tmp_path)
    assert len(ground) == 4
    assert len(space) >= 2
    assert_outside_the_saa(satellite, space)
    # The first exposure starts 15 min 13 s before the entry: it is shortened
    # (it was scheduled for 20 minutes, 5 of them inside the SAA)
    assert str(space["Time[UTC]"][0]) == "2024-06-16 02:27:00"
    assert space["Duration"][0] == 15.0
    # and the next ones are counted from the exit
    _, leave = saa_passages(satellite, START, START + 90 * MINUTE, THRESHOLD, DATASET)[
        0
    ]
    later = [begin for begin, _ in exposures(space)[1:]]
    assert all(begin >= leave for begin in later)
    assert (later[0] - leave.replace(microsecond=0)) % (20 * MINUTE) == 0 * MINUTE


def test_satellite_of_a_campaign_without_saa_test(inputs, tmp_path):
    space, _ = mixed_campaign(inputs, tmp_path, SAAThreshold=0)
    spans = exposures(space)
    assert [end - begin for begin, end in spans[:2]] == [20 * MINUTE, 20 * MINUTE]
    assert spans[1][0] == spans[0][1]
