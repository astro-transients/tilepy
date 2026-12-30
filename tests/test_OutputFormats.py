"""The files tilepy writes keep one format, whatever the scheduler."""

import datetime as dt
import re

import pytest
import synthetic_cases as sc
from astropy.io import ascii

from tilepy.include.CampaignDefinition import ObservationParameters, check_durations
from tilepy.include.PointingTools import exposure_minutes
from tilepy.include.RankingObservationTimes import LoadPointingFile, RankingTimes_2D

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


# ---------------------------------------------------------------------------
# Minutes by default, seconds with ``timeResolution = seconds``
# ---------------------------------------------------------------------------


def cut_by_a_veto(inputs, directory, resolution, multi=False):
    """One exposure that starts at 02:30:24 and is cut by a veto 12.5 min later."""
    start = sc.OBS_TIME + dt.timedelta(seconds=24)
    veto = directory / "veto.txt"
    veto.write_text("2024-06-16 02:42:54,2024-06-16 03:30:00\n")
    sites = []
    for name in ("A", "B") if multi else ("A",):
        obs = sc.make_obspar(
            inputs.config(name=name, maxRuns=1), inputs.map2d, directory, obs_time=start
        )
        obs.vetoWindowsFile = str(veto)
        if resolution is not None:
            obs.timeResolution = resolution
        sites.append(obs)
    sky = sc._skymap(sites[0])
    if multi:
        table = sc.PGWinFoV_NObs(sky, "TEST", start, None, sites, str(directory))[0]
    else:
        table = sc.PGWinFoV(sky, "TEST", sites[0], str(directory))[0]
    return sites[0], sky, table, start


@pytest.mark.parametrize("multi", [False, True])
@pytest.mark.parametrize(
    ("resolution", "duration"), [(None, 12.0), ("minutes", 12.0), ("seconds", 12.5)]
)
def test_shortened_exposure_is_in_whole_minutes_by_default(
    inputs, tmp_path, multi, resolution, duration
):
    _, _, table, start = cut_by_a_veto(inputs, tmp_path, resolution, multi)
    assert len(table) > 0
    assert set(table["Duration"]) == {duration}
    # The start keeps its seconds in the schedule in both cases
    schedule = written(table, tmp_path)
    assert str(schedule["Time[UTC]"][0]) == start.strftime("%Y-%m-%d %H:%M:%S")


@pytest.mark.parametrize(
    ("resolution", "time", "duration"),
    [
        (None, "2024-06-16 02:30", 12.0),
        ("seconds", "2024-06-16 02:30:24", 12.5),
    ],
)
def test_ranking_files_follow_the_time_resolution(
    inputs, tmp_path, resolution, time, duration
):
    obs, sky, table, _ = cut_by_a_veto(inputs, tmp_path, resolution)
    path = tmp_path / "schedule.txt"
    ascii.write(table, path, fast_writer=False)
    RankingTimes_2D(
        obs, sky.getMap("prob", obs.HRnside), sky.is_nested, str(tmp_path), str(path)
    )
    for name in ("forAlerter", "forShifters", "Complete"):
        ranked = ascii.read(tmp_path / f"RankingObservationTimes_{name}.txt")
        assert str(ranked["Time"][0]) == time, name
    alerter = ascii.read(tmp_path / "RankingObservationTimes_forAlerter.txt")
    assert alerter["Duration"][0] == duration


def test_ranking_files_keep_their_columns(inputs, tmp_path):
    # The columns of the three files as they were before the schedule
    # carried the duration of each run
    obs, sky, table, _ = cut_by_a_veto(inputs, tmp_path, None)
    path = tmp_path / "schedule.txt"
    ascii.write(table, path, fast_writer=False)
    RankingTimes_2D(
        obs, sky.getMap("prob", obs.HRnside), sky.is_nested, str(tmp_path), str(path)
    )
    columns = {
        "Complete": [
            "Pointing",
            "Time",
            "RA[deg]",
            "DEC[deg]",
            "Pgw",
            "Pgal",
            "Observation window",
            "RA(HH:MM:SS) Dec (DD:MM:SS)",
            "PriorityGal",
            "PriorityGW",
        ],
        "forShifters": [
            "Pointing",
            "Time",
            "RA[deg]",
            "DEC[deg]",
            "Observation window",
            "Priority",
        ],
        "forAlerter": ["Target", "Id", "RA[deg]", "DEC[deg]", "Time", "Duration"],
    }
    for name, expected in columns.items():
        ranked = ascii.read(tmp_path / f"RankingObservationTimes_{name}.txt")
        assert ranked.colnames == expected, name


def test_pointing_file_times(tmp_path):
    path = tmp_path / "schedule.txt"
    path.write_text(
        "Time[UTC] RA[deg] DEC[deg] PGW Round ObsName Duration FoV\n"
        '"2024-06-16 02:30:24" 240.1 20.1 0.05 1 A 12.0 2.0\n'
        '"2024-06-16 02:59:59" 236.6 18.2 0.04 1 A 15.0 2.0\n'
    )
    assert list(LoadPointingFile(str(path))["Time"]) == [
        "2024-06-16 02:30",
        "2024-06-16 02:59",
    ]
    assert list(LoadPointingFile(str(path), "seconds")["Time"]) == [
        "2024-06-16 02:30:24",
        "2024-06-16 02:59:59",
    ]


def test_exposure_minutes():
    obs = ObservationParameters(duration=15, minDuration=10)
    assert exposure_minutes(15.0, obs) == 15.0
    assert exposure_minutes(14.99, obs) == 14.0
    assert exposure_minutes(12.5, obs) == 12.0
    assert exposure_minutes(10.0, obs) == 10.0
    obs.timeResolution = "seconds"
    assert exposure_minutes(12.5, obs) == 12.5
    # A complete exposure keeps a length that is not a whole number of minutes
    obs = ObservationParameters(duration=7.5, minDuration=2.5)
    assert exposure_minutes(7.5, obs) == 7.5
    assert exposure_minutes(7.4, obs) == 7.0
    # and so does the shortest one
    assert exposure_minutes(2.8, obs) == 2.5


@pytest.mark.parametrize("value", ["hours", "", "second"])
def test_unknown_time_resolution(inputs, value):
    with pytest.raises(ValueError, match="timeResolution"):
        ObservationParameters(timeResolution=value)
    cfg = inputs.config()
    cfg.write_text(cfg.read_text() + f"timeResolution = {value}\n")
    with pytest.raises(ValueError, match="timeResolution"):
        ObservationParameters().from_configfile(str(cfg))


def test_time_resolution_from_the_configuration(inputs):
    cfg = inputs.config()
    obs = ObservationParameters()
    obs.from_configfile(str(cfg))
    assert obs.timeResolution == "minutes"
    cfg.write_text(cfg.read_text() + "timeResolution = Seconds\n")
    obs.from_configfile(str(cfg))
    assert obs.timeResolution == "seconds"


# ---------------------------------------------------------------------------
# Exposure lengths that cannot be scheduled
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("option", ["duration", "minDuration"])
@pytest.mark.parametrize("value", ["0", "-5", "nan"])
def test_configuration_rejects_unusable_durations(inputs, option, value):
    cfg = inputs.config()
    text = re.sub(rf"(?m)^{option} = .*$", f"{option} = {value}", cfg.read_text())
    assert text != cfg.read_text()
    cfg.write_text(text)
    with pytest.raises(ValueError, match=option):
        ObservationParameters().from_configfile(str(cfg))


@pytest.mark.parametrize("multi", [False, True])
@pytest.mark.parametrize("algorithm", ["2D", "3D"])
@pytest.mark.parametrize(
    ("option", "value"),
    [("minDuration", 0), ("minDuration", None), ("minDuration", -1), ("duration", 0)],
)
def test_schedulers_reject_unusable_durations(
    inputs, tmp_path, multi, algorithm, option, value
):
    skymap = inputs.map3d if algorithm == "3D" else inputs.map2d
    obs = sc.make_obspar(
        inputs.config(algorithm=algorithm), skymap, tmp_path, inputs.galaxies
    )
    setattr(obs, option, value)
    sky = sc._skymap(obs)
    galaxies = str(inputs.galaxies)
    with pytest.raises(ValueError, match=f"'{option}' of SITE-A"):
        if multi and algorithm == "3D":
            sc.PGalinFoV_NObs(
                sky, "TEST", sc.OBS_TIME, None, galaxies, [obs], str(tmp_path)
            )
        elif multi:
            sc.PGWinFoV_NObs(sky, "TEST", sc.OBS_TIME, None, [obs], str(tmp_path))
        elif algorithm == "3D":
            sc.PGalinFoV(sky, "TEST", galaxies, obs, str(tmp_path))
        else:
            sc.PGWinFoV(sky, "TEST", obs, str(tmp_path))


def test_satellite_and_grid_durations():
    # A satellite without minDuration takes complete exposures only
    check_durations(ObservationParameters(base="space", duration=90))
    check_durations(ObservationParameters(base="space", duration=90, minDuration=0))
    check_durations(ObservationParameters(base="space", duration=90, minDuration=10))
    with pytest.raises(ValueError, match="duration"):
        check_durations(ObservationParameters(base="space", duration=0))
    with pytest.raises(ValueError, match="minDuration"):
        check_durations(
            ObservationParameters(base="space", duration=90, minDuration=-1)
        )
    # A grid has no times
    check_durations(ObservationParameters(base="grid"))
