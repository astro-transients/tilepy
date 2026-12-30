"""Tests of ObservationParameters: constructor and configuration file."""

import pytest

from tilepy.include.CampaignDefinition import ObservationParameters


def test_constructor_keeps_the_values_given():
    obspar = ObservationParameters(
        shape="polygon", numberSides=6, alphaR=0.3, betaR=0.7
    )

    assert obspar.shape == "polygon"
    assert obspar.numberSides == 6
    assert obspar.alphaR == 0.3
    assert obspar.betaR == 0.7


def test_constructor_defines_every_attribute_the_schedulers_read():
    # These were only created by from_configfile or add_parsed_args, so
    # parameters built in python raised AttributeError in the schedulers
    obspar = ObservationParameters()

    assert obspar.base is None
    assert obspar.stationsurl is None
    assert obspar.nside is None
    assert ObservationParameters(base="space").base == "space"


MINIMAL_CONFIG = """[observatory]
lat = 28.75
lon = -17.5
height = 2200
[visibility]
sunDown = -18.5
moonDown = -0.5
moonGrey = 62.5
moonPhase = 60
minMoonSourceSeparation = 30.5
maxMoonSourceSeparation = 145
[operations]
maxZenith = 70
FOV = 2.0
[tiling]
"""


def test_configfile_absent_text_options_are_none(tmp_path):
    cfg = tmp_path / "config.ini"
    cfg.write_text(MINIMAL_CONFIG)

    obspar = ObservationParameters()
    obspar.from_configfile(cfg)

    # They used to be the string "None", which is truthy and compares
    # unequal to None
    for name in ("obs_name", "base", "stationsurl", "shape", "algorithm", "strategy"):
        assert getattr(obspar, name) is None, name


def test_configfile_reads_text_options(tmp_path):
    cfg = tmp_path / "config.ini"
    cfg.write_text(
        MINIMAL_CONFIG.replace("[observatory]", "[observatory]\nname = X\nbase = space")
        + "algorithm = 3D\nstrategy = targeted\n"
    )

    obspar = ObservationParameters()
    obspar.from_configfile(cfg)

    assert (obspar.obs_name, obspar.base) == ("X", "space")
    assert (obspar.algorithm, obspar.strategy) == ("3D", "targeted")


def test_configfile_accepts_fractional_angles(tmp_path):
    cfg = tmp_path / "config.ini"
    cfg.write_text(MINIMAL_CONFIG)

    obspar = ObservationParameters()
    obspar.from_configfile(cfg)

    assert obspar.sunDown == -18.5
    assert obspar.moonGrey == 62.5
    assert obspar.minMoonSourceSeparation == 30.5


def test_missing_configfile_is_an_error(tmp_path):
    obspar = ObservationParameters()

    with pytest.raises(FileNotFoundError, match="does_not_exist.ini"):
        obspar.from_configfile(tmp_path / "does_not_exist.ini")
