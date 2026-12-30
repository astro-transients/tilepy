"""The files tilepy writes keep one format, whatever the scheduler."""

import re

import pytest
import synthetic_cases as sc
from astropy.io import ascii

# UTC, to the second, as in the schedules of the ground observatories
TIME = re.compile(r"\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}")
TIMED_CASES = [name for name in sc.CASES if not name.startswith("grid")]


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return sc.Inputs(tmp_path_factory.mktemp("formats"))


def written(table, directory):
    """The table as tilepy writes it and reads it back."""
    path = directory / "schedule.txt"
    ascii.write(table, path, overwrite=True, fast_writer=False)
    return ascii.read(path, format="basic", guess=False)


@pytest.mark.parametrize("case", TIMED_CASES)
def test_every_schedule_writes_time_the_same_way(inputs, tmp_path, case):
    schedule = written(sc.CASES[case](inputs, tmp_path), tmp_path)
    assert len(schedule) > 0
    for value in schedule["Time[UTC]"]:
        assert TIME.fullmatch(str(value)), value


@pytest.mark.parametrize(
    ("case", "columns"),
    [
        ("grid_2d", ["RA[deg]", "DEC[deg]", "PGW"]),
        ("grid_3d", ["ObsName", "RA[deg]", "DEC[deg]", "PGal"]),
    ],
)
def test_grid_schedule_columns(inputs, tmp_path, case, columns):
    schedule = written(sc.CASES[case](inputs, tmp_path), tmp_path)
    assert schedule.colnames == columns
