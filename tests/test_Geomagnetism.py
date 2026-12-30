"""
Geomagnetic field used to flag the South Atlantic Anomaly.

``load_igrf_coeffs`` returned the first column of the IGRF file, the field of
1900, whatever the date of the observation, and ``is_in_saa_opt`` read
``igrf13coeffs.txt`` whatever ``igrfcoeffs`` was set to.
"""

import datetime
import shutil
from pathlib import Path

import numpy as np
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


# ---------------------------------------------------------------------------
# Complete field
# ---------------------------------------------------------------------------

# (longitude, latitude, height in km, date) and the field strength in nT from
# an independent implementation of the IGRF (ppigrf 2.2.0). On a grid of 612
# points at 0 and 500 km the two agree to better than 0.001 nT.
REFERENCE = [
    ((0.0, 0.0, 0.0, datetime.datetime(2015, 1, 1)), 31862.12),
    ((-55.0, -26.0, 0.0, datetime.datetime(2015, 1, 1)), 22410.00),
    ((-45.0, -20.0, 550.0, datetime.datetime(2015, 1, 1)), 18542.73),
    ((137.0, -65.0, 0.0, datetime.datetime(2015, 1, 1)), 66682.74),
    ((100.0, 60.0, 550.0, datetime.datetime(2010, 1, 1)), 46922.87),
    ((-17.5, 28.75, 2.2, datetime.datetime(2012, 7, 2)), 38710.71),
]


@pytest.fixture(scope="module")
def model():
    return _igrf.load_model(str(IGRF13))


@pytest.mark.parametrize(("where", "expected"), REFERENCE)
def test_field_strength_agrees_with_the_reference(model, where, expected):
    lon, lat, height, date = where
    g, h = _igrf.coefficients_at(model, date)

    assert _igrf.field_strength(lat, lon, height, g, h) == pytest.approx(
        expected, abs=0.01
    )


def test_first_degree_is_a_dipole_at_the_centre_of_the_earth(model):
    g, h = _igrf.coefficients_at(model, 2020.0)
    rng = np.random.default_rng(6)
    lat = np.degrees(np.arcsin(rng.uniform(-1, 1, 50)))
    lon = rng.uniform(-180, 180, 50)
    height = rng.uniform(0, 1000, 50)

    strength = _igrf.field_strength(lat, lon, height, g, h, degree=1)

    # B = B0 (a / r)^3 sqrt(1 + 3 cos^2), with the angle to the dipole axis
    radius, colat = _igrf._geocentric(lat, height)
    moment = np.array([g[1, 1], h[1, 1], g[1, 0]])
    position = np.array(
        [
            np.sin(colat) * np.cos(np.radians(lon)),
            np.sin(colat) * np.sin(np.radians(lon)),
            np.cos(colat),
        ]
    )
    cosine = moment @ position / np.linalg.norm(moment)
    expected = (
        np.linalg.norm(moment)
        * (_igrf.REFERENCE_RADIUS / radius) ** 3
        * np.sqrt(1 + 3 * cosine**2)
    )
    np.testing.assert_allclose(strength, expected, rtol=1e-12)
    # A scalar position gives a float
    assert _igrf.field_strength(10.0, 20.0, 500.0, g, h, degree=1) == pytest.approx(
        _igrf.field_strength(np.array([10.0]), 20.0, 500.0, g, h, degree=1)[0]
    )


def test_the_field_is_weakest_over_the_south_atlantic(model):
    g, h = _igrf.coefficients_at(model, datetime.datetime(2024, 6, 16))
    lon, lat = np.meshgrid(np.arange(-180.0, 180.0, 2.0), np.arange(-60.0, 61.0, 2.0))

    complete = _igrf.field_strength(lat, lon, 500.0, g, h)
    dipole = _igrf.field_strength(lat, lon, 500.0, g, h, degree=1)

    weakest = np.unravel_index(np.argmin(complete), complete.shape)
    assert -75 < lon[weakest] < -30 and -35 < lat[weakest] < -10
    assert 17000 < complete.min() < 19000
    # Below 21000 nT: a region of South America and the South Atlantic
    region = complete < 21000
    assert lon[region].min() > -100 and lon[region].max() < 20
    assert lat[region].max() < 5
    # The dipole is nowhere that weak, and weakest all around the Earth
    assert dipole.min() > 23000
    band = dipole < 1.05 * dipole.min()
    assert len(np.unique(lon[band])) == lon.shape[1]


def test_saa_flag_is_set_over_the_south_atlantic_only(satellite):
    start = datetime.datetime(2024, 6, 16)
    flagged, longitudes, latitudes = [], [], []
    for minute in range(0, 1440, 2):
        time = GetSatelliteTime(satellite, start + datetime.timedelta(minutes=minute))
        subpoint = satellite.at(time).subpoint()
        flagged.append(Tools.is_in_saa_opt(satellite, time, 21000, IGRF13.parent))
        longitudes.append(subpoint.longitude.degrees)
        latitudes.append(subpoint.latitude.degrees)
    flagged = np.array(flagged)
    longitudes, latitudes = np.array(longitudes), np.array(latitudes)

    # About 8% of the time on this orbit, all of it between the Pacific
    # coast of South America and the west coast of Africa, south of the equator
    assert 0.04 < flagged.mean() < 0.12
    assert longitudes[flagged].min() > -100 and longitudes[flagged].max() < -10
    assert latitudes[flagged].max() < 2
