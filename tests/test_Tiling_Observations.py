"""Tests of the Tiling_Observations command line tool.

The schedulers are replaced by recorders, so that these tests only check how
the command line arguments are parsed and to which scheduler they are sent.
"""

import importlib
import sys
from pathlib import Path

import pytest

from tilepy.include.CampaignDefinition import ObservationParameters

# tilepy.scripts exposes the function under the name of its module, so the
# module itself has to be imported explicitly.
script = importlib.import_module("tilepy.scripts.Tiling_Observations")

CONFIG_DIR = Path(__file__).resolve().parent.parent / "examples" / "config"
CFG_LST = str(CONFIG_DIR / "FollowupParameters_LST.ini")
CFG_MAGIC = str(CONFIG_DIR / "FollowupParameters_MAGIC.ini")


@pytest.fixture
def schedulers(monkeypatch):
    """Replace the schedulers and record the arguments they are called with."""
    calls = {"single": [], "universal": []}
    monkeypatch.setattr(script, "GetSchedule", calls["single"].append)
    monkeypatch.setattr(script, "GetUniversalSchedule", calls["universal"].append)
    return calls


def run_main(monkeypatch, tmp_path, cfg_args):
    """Run the command line tool on a gaussian map, return its exit code."""
    argv = [
        "Tiling_Observations",
        "-mode",
        "gaussian",
        "-ra",
        "10",
        "-dec",
        "20",
        "-sigma",
        "1",
        "-nside",
        "64",
        "-time",
        "2023-07-27 08:30:10",
        "-o",
        str(tmp_path / "output"),
        "-logname",
        str(tmp_path / "tiling_observations.log"),
        *cfg_args,
    ]
    monkeypatch.setattr(sys, "argv", argv)
    with pytest.raises(SystemExit) as excinfo:
        script.main()
    return excinfo.value.code


def test_single_parameters_object(schedulers):
    obspar = ObservationParameters()

    assert script.Tiling_Observations(obspar) == 0
    assert schedulers["single"] == [obspar]
    assert schedulers["universal"] == []


def test_list_with_one_observatory(schedulers):
    obspar = ObservationParameters()

    assert script.Tiling_Observations([obspar]) == 0
    assert schedulers["single"] == [obspar]
    assert schedulers["universal"] == []


def test_list_with_several_observatories(schedulers):
    obsparameters = [ObservationParameters(), ObservationParameters()]

    assert script.Tiling_Observations(obsparameters) == 0
    assert schedulers["single"] == []
    assert schedulers["universal"] == [obsparameters]


def test_empty_list_is_an_error(schedulers):
    assert script.Tiling_Observations([]) == 1
    assert schedulers["single"] == []
    assert schedulers["universal"] == []


def test_scheduler_error_gives_return_code_1(monkeypatch):
    def failing_scheduler(obspar):
        raise RuntimeError("scheduler failed")

    monkeypatch.setattr(script, "GetSchedule", failing_scheduler)

    assert script.Tiling_Observations(ObservationParameters()) == 1


def test_cli_one_config_file(schedulers, monkeypatch, tmp_path):
    assert run_main(monkeypatch, tmp_path, ["-cfg", CFG_LST]) == 0

    assert schedulers["universal"] == []
    (obspar,) = schedulers["single"]
    assert obspar.obs_name == "LST"
    assert obspar.mode == "gaussian"


@pytest.mark.parametrize(
    "cfg_args",
    [
        ["-cfg", CFG_LST, CFG_MAGIC],
        ["-cfg", CFG_LST, "-cfg", CFG_MAGIC],
    ],
    ids=["one flag", "repeated flag"],
)
def test_cli_several_config_files(schedulers, monkeypatch, tmp_path, cfg_args):
    assert run_main(monkeypatch, tmp_path, cfg_args) == 0

    assert schedulers["single"] == []
    (obsparameters,) = schedulers["universal"]
    assert [obspar.obs_name for obspar in obsparameters] == ["LST", "MAGIC"]


def test_cli_config_file_is_required(schedulers, monkeypatch, tmp_path, capsys):
    # argparse exits with code 2 on a usage error
    assert run_main(monkeypatch, tmp_path, []) == 2
    assert "-cfg" in capsys.readouterr().err
    assert schedulers["single"] == []
    assert schedulers["universal"] == []


def test_cli_missing_config_file(schedulers, monkeypatch, tmp_path):
    missing = str(tmp_path / "missing.ini")
    monkeypatch.setattr(
        sys,
        "argv",
        ["Tiling_Observations", "-mode", "gaussian", "-cfg", CFG_LST, missing],
    )

    with pytest.raises(FileNotFoundError, match=r"missing\.ini"):
        script.main()
    assert schedulers["universal"] == []
