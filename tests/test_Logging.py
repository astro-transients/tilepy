"""
Log messages of tilepy.

Every module added its own handler writing to the standard error stream and
set its own level. An application that sets up logging got each message
twice, and could not change the level in one place.

The checks run in a new interpreter: pytest puts handlers on the root logger.
"""

import json
import subprocess
import sys
import textwrap

import pytest

MODULES = [
    "tilepy.include.MapManagement.MapReader",
    "tilepy.include.MaskingTools",
    "tilepy.include.ObservationScheduler",
    "tilepy.include.PointingPlotting",
    "tilepy.include.PointingTools",
    "tilepy.include.RankingObservationTimes",
    "tilepy.include.TilingDetermination",
    "tilepy.include.UserConstraints",
    "tilepy.scripts.Tiling_Observations",
    "tilepy.scripts.PlottingTwoCampaigns",
]


def run(code):
    """Run ``code`` in a new interpreter; returns what it wrote to stdout and stderr."""
    prelude = "import logging, sys, warnings\nwarnings.simplefilter('ignore')\n"
    result = subprocess.run(
        [sys.executable, "-c", prelude + textwrap.dedent(code)],
        check=False,
        capture_output=True,
        text=True,
        timeout=300,
    )
    assert result.returncode == 0, result.stderr
    return result.stdout, result.stderr


@pytest.fixture(scope="module")
def loggers():
    out, _ = run(
        f"""
        import importlib, json
        for name in {MODULES!r}:
            importlib.import_module(name)
        found = {{
            name: [len(logger.handlers), logger.level, logger.propagate]
            for name, logger in logging.Logger.manager.loggerDict.items()
            if name.startswith("tilepy") and isinstance(logger, logging.Logger)
        }}
        print(json.dumps(found))
        """
    )
    return json.loads(out.splitlines()[-1])


def test_only_the_package_logger_has_a_handler_and_a_level(loggers):
    assert loggers.pop("tilepy") == [1, 20, True]
    assert set(MODULES) <= set(loggers)
    for name, (handlers, level, propagate) in loggers.items():
        assert (handlers, level, propagate) == (0, 0, True), name


def test_messages_are_shown_without_any_set_up():
    out, err = run(
        """
        import tilepy.include.PointingTools as module
        module.logger.info("to the terminal")
        module.logger.debug("not shown")
        print("done")
        """
    )
    assert err.count("to the terminal") == 1
    assert "not shown" not in err
    assert out.strip().endswith("done")


def test_application_with_logging_gets_each_message_once():
    _, err = run(
        """
        logging.basicConfig(format="app|%(name)s|%(message)s")
        import tilepy.include.PointingTools as module
        module.logger.info("one message")
        """
    )
    lines = [line for line in err.splitlines() if "one message" in line]
    assert lines == ["app|tilepy.include.PointingTools|one message"]


def test_level_is_set_in_one_place():
    _, err = run(
        """
        import tilepy.include.PointingTools as module
        import tilepy.include.TilingDetermination as other
        logging.getLogger("tilepy").setLevel(logging.WARNING)
        module.logger.info("quiet")
        other.logger.info("quiet")
        other.logger.warning("still shown")
        """
    )
    assert "quiet" not in err
    assert err.count("still shown") == 1


def test_level_chosen_before_the_import_is_kept():
    out, _ = run(
        """
        logging.getLogger("tilepy").setLevel(logging.ERROR)
        import tilepy
        print(logging.getLogger("tilepy").level)
        """
    )
    assert out.split()[-1] == "40"
