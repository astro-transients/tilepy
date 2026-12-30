"""Reference schedules for every scheduler, on synthetic offline inputs.

Each case of ``synthetic_cases.CASES`` is run and its pointings are compared
with the reference stored in ``tests/data/reference_schedules.json``. The cases
cover the single- and multi-observatory 2D and 3D schedulers (dark and grey
time, both galaxy strategies), the grid tiling and the space schedulers.

The purpose is to detect unintended changes: a refactoring or a speed-up must
leave the schedules untouched. When a change is meant to alter the schedules,
regenerate the reference with::

    TILEPY_UPDATE_REFERENCE=1 pytest tests/test_SchedulerRegression.py

and review the difference of the JSON file.
"""

import json
import os
from pathlib import Path

import pytest
import synthetic_cases

REFERENCE_FILE = Path(__file__).resolve().parent / "data" / "reference_schedules.json"
UPDATE = bool(os.environ.get("TILEPY_UPDATE_REFERENCE"))

# Coordinates are pixel centres or galaxy positions, so they either agree
# or differ by much more than this. Probabilities are sums over ~1000 pixels
# and are rounded to 4 decimals in most schedules.
COORD_TOL = 1e-4
PROB_TOL = 2e-4
PROB_COLUMNS = {"PGW", "Pgal", "PGal"}


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return synthetic_cases.Inputs(tmp_path_factory.mktemp("synthetic"))


def load_reference():
    if not REFERENCE_FILE.exists():
        return {}
    with REFERENCE_FILE.open(encoding="utf-8") as f:
        return json.load(f)


def assert_same_schedule(result, reference):
    assert len(result["pointings"]) == len(reference["pointings"])
    for i, (row, ref) in enumerate(zip(result["pointings"], reference["pointings"])):
        assert row.keys() == ref.keys()
        for name, value in row.items():
            where = f"pointing {i}, column {name}"
            if isinstance(value, float):
                tol = PROB_TOL if name in PROB_COLUMNS else COORD_TOL
                assert value == pytest.approx(ref[name], abs=tol), where
            else:
                assert value == ref[name], where
    for key in reference:
        if key != "pointings":
            assert result[key] == reference[key], key


@pytest.mark.parametrize("name", list(synthetic_cases.CASES))
def test_schedule_matches_reference(name, inputs, tmp_path):
    table = synthetic_cases.CASES[name](inputs, tmp_path)
    result = synthetic_cases.table_to_records(table)

    if UPDATE:
        reference = load_reference()
        reference[name] = result
        REFERENCE_FILE.write_text(
            json.dumps(reference, indent=1, sort_keys=True) + "\n", encoding="utf-8"
        )
        return

    reference = load_reference()
    assert name in reference, "no reference stored, see the module docstring"
    # A reference without pointings would not test anything
    assert len(reference[name]["pointings"]) > 0
    assert_same_schedule(result, reference[name])
