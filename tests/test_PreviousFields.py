"""Reading the file of the pointings that were already observed."""

from types import SimpleNamespace

import pytest

from tilepy.include.PointingTools import previous_fields

OBSPAR = SimpleNamespace(FOV=2.0, countSubtractedPointingsOutside=True)
HEADER = "Time[UTC] RA[deg] DEC[deg] PGW Round ObsName Duration FoV\n"


def fields(tmp_path, text):
    path = tmp_path / "pointings.txt"
    path.write_text(text)
    return [
        (round(coord.ra.deg, 4), round(coord.dec.deg, 4), radius)
        for coord, radius in previous_fields(str(path), OBSPAR, None, 64, True)
    ]


def test_schedule_of_a_ground_observatory(tmp_path):
    text = HEADER + '"2024-06-16 02:30:00" 240.1 20.1 0.05 1 A 15.0 3.5\n'
    assert fields(tmp_path, text) == [(240.1, 20.1, 3.5)]


@pytest.mark.parametrize("value", ["--", "", "nan", "0", "-2", "wide"])
def test_unusable_fov_falls_back_to_the_observatory(tmp_path, value):
    text = HEADER + f'"2024-06-16 02:30:00" 240.1 20.1 0.05 1 A 15.0 "{value}"\n'
    assert fields(tmp_path, text) == [(240.1, 20.1, 2.0)]


def test_file_without_fov_column(tmp_path):
    # The schedule of the grid and of the space scheduler
    assert fields(tmp_path, "RA[deg] DEC[deg] PGW\n240.1 20.1 0.05\n") == [
        (240.1, 20.1, 2.0)
    ]
    text = (
        "ObsName RA[deg] DEC[deg] PGW Time[UTC] Duration\n"
        'SAT 240.1 20.1 0.05 "2024-06-16 02:27:00" 1.0\n'
    )
    assert fields(tmp_path, text) == [(240.1, 20.1, 2.0)]


def test_older_column_names_and_unquoted_time(tmp_path):
    text = (
        "Time[UTC] RA(deg) DEC(deg) PGW Round ObsName Duration FoV\n"
        "2024-06-16 02:30:00 240.1 20.1 0.05 1 A 15 2.5\n"
    )
    assert fields(tmp_path, text) == [(240.1, 20.1, 2.5)]


def test_sexagesimal_coordinates(tmp_path):
    text = 'Time[UTC] RA DEC\n"2024-06-16 02:30:00" 16h00m24s +20d06m00s\n'
    assert fields(tmp_path, text) == [(240.1, 20.1, 2.0)]


@pytest.mark.parametrize("separator", ["\t", ","])
def test_other_separators_are_reported(tmp_path, separator):
    line = separator.join(["2024-06-16 02:30:00", "240.1", "20.1", "0.05"])
    header = separator.join(["Time[UTC]", "RA[deg]", "DEC[deg]", "PGW"])
    with pytest.raises(ValueError, match="line 2 of .*pointings.txt"):
        fields(tmp_path, f"{header}\n{line}\n")


def test_empty_file_and_header_only(tmp_path):
    assert fields(tmp_path, "") == []
    assert fields(tmp_path, HEADER) == []
