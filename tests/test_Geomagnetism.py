"""
Geomagnetic field used to flag the South Atlantic Anomaly.

``load_igrf_coeffs`` returned the first column of the IGRF file, the field of
1900, whatever the date of the observation, and ``is_in_saa_opt`` read
``igrf13coeffs.txt`` whatever ``igrfcoeffs`` was set to.
"""

import datetime
import shutil
from pathlib import Path

import pytest
import synthetic_cases as sc

from tilepy.include import _igrf
from tilepy.include.PointingTools import (
    GetSatelliteName,
    GetSatelliteTime,
    Tools,
    get_dipole_field,
    load_igrf_coeffs,
)

IGRF13 = Path(sc.REPO_ROOT) / "dataset" / "igrf13coeffs.txt"


def coefficient(coeffs, n, m):
    return next((g, h) for nn, mm, g, h in coeffs if (nn, mm) == (n, m))


def test_coefficients_of_the_requested_date():
    # Values of the file: g10 and h11 in 1900, 2010, 2015 and 2020, and their
    # secular variation after 2020
    assert coefficient(load_igrf_coeffs(IGRF13, 1900.0), 1, 0) == (-31543.0, 0.0)
    assert coefficient(load_igrf_coeffs(IGRF13, 2020.0), 1, 1) == (-1450.9, 4652.5)
    g10, _ = coefficient(load_igrf_coeffs(IGRF13, 2012.5), 1, 0)
    assert g10 == pytest.approx(0.5 * (-29496.57 - 29441.46))
    g11, h11 = coefficient(load_igrf_coeffs(IGRF13, 2022.5), 1, 1)
    assert g11 == pytest.approx(-1450.9 + 2.5 * 7.4)
    assert h11 == pytest.approx(4652.5 - 2.5 * 25.9)
    # Dates before the first epoch get the first epoch
    assert load_igrf_coeffs(IGRF13, 1850.0) == load_igrf_coeffs(IGRF13, 1900.0)


def test_default_is_the_last_epoch_and_dates_are_accepted():
    assert load_igrf_coeffs(IGRF13) == load_igrf_coeffs(IGRF13, 2020.0)
    mid_2021 = datetime.datetime(2021, 7, 2, 12)
    assert _igrf.decimal_year(mid_2021) == pytest.approx(2021.5)
    assert load_igrf_coeffs(IGRF13, mid_2021) == load_igrf_coeffs(IGRF13, 2021.5)
    aware = mid_2021.replace(tzinfo=datetime.timezone(datetime.timedelta(hours=2)))
    assert _igrf.decimal_year(aware) == pytest.approx(2021.5 - 2 / 8760)


def test_all_degrees_and_orders_are_returned():
    coeffs = load_igrf_coeffs(IGRF13)

    assert len(coeffs) == sum(n + 1 for n in range(1, 14))
    assert coeffs[:3] == [
        (1, 0, -29404.8, 0.0),
        (1, 1, -1450.9, 4652.5),
        (2, 0, -2499.6, 0.0),
    ]


def test_extrapolation_beyond_the_validity_is_reported_once(caplog):
    _igrf.load_model.cache_clear()
    with caplog.at_level("WARNING", logger="tilepy.include._igrf"):
        load_igrf_coeffs(IGRF13, 2024.9)
        assert not caplog.records
        load_igrf_coeffs(IGRF13, 2026.5)
        load_igrf_coeffs(IGRF13, 2027.5)
    assert len(caplog.records) == 1
    assert "valid until 2025" in caplog.records[0].getMessage()


def test_not_a_coefficient_file(tmp_path):
    wrong = tmp_path / "wrong.txt"
    wrong.write_text("# nothing\n")
    with pytest.raises(ValueError, match="not an IGRF coefficient file"):
        load_igrf_coeffs(wrong)


@pytest.fixture(scope="module")
def satellite(tmp_path_factory):
    tle = sc.write_tle(tmp_path_factory.mktemp("orbit") / "orbit.tle")
    return GetSatelliteName("SYNTHSAT", str(tle))


def test_saa_flag_uses_the_field_of_the_date(satellite):
    when = datetime.datetime(2024, 6, 16, 2, 30)
    time = GetSatelliteTime(satellite, when)
    subpoint = satellite.at(time).subpoint()
    position = (
        subpoint.latitude.degrees,
        subpoint.longitude.degrees,
        subpoint.elevation.km,
    )
    field_now = get_dipole_field(*position, load_igrf_coeffs(IGRF13, when))
    field_1900 = get_dipole_field(*position, load_igrf_coeffs(IGRF13, 1900.0))
    # The dipole has weakened by 7% since 1900, and its axis has moved
    assert 0.88 < field_now / field_1900 < 0.95

    between = 0.5 * (field_now + field_1900)

    assert Tools.is_in_saa_opt(satellite, time, between, IGRF13.parent)
    assert not Tools.is_in_saa_opt(satellite, time, 0.99 * field_now, IGRF13.parent)


def test_saa_flag_reads_the_given_coefficient_file(satellite, tmp_path):
    # A coefficient file under another name, with a field three times weaker
    weak = tmp_path / "weak.txt"
    lines = []
    for line in IGRF13.read_text().splitlines():
        parts = line.split()
        if parts and parts[0] in ("g", "h"):
            values = [f"{float(value) / 3:.3f}" for value in parts[3:]]
            line = " ".join(parts[:3] + values)
        lines.append(line)
    weak.write_text("\n".join(lines) + "\n")
    shutil.copy(IGRF13, tmp_path / "igrf13coeffs.txt")
    time = GetSatelliteTime(satellite, datetime.datetime(2024, 6, 16, 2, 30))

    assert not Tools.is_in_saa_opt(satellite, time, 15000, tmp_path)
    assert not Tools.is_in_saa_opt(satellite, time, 15000, tmp_path, "igrf13coeffs.txt")
    assert Tools.is_in_saa_opt(satellite, time, 15000, tmp_path, "weak.txt")
    assert Tools.is_in_saa_opt(satellite, time, 15000, "unused", str(weak))
