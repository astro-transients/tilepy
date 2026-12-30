"""The names that the packages announce in ``__all__`` exist."""

import importlib

import pytest


@pytest.mark.parametrize(
    "package",
    ["tilepy", "tilepy.include", "tilepy.include.MapManagement"],
)
def test_all_names_can_be_imported(package):
    # "from tilepy.include import *" failed: four names of __all__ were not
    # imported into the package
    module = importlib.import_module(package)

    missing = [
        name for name in getattr(module, "__all__", []) if not hasattr(module, name)
    ]

    assert missing == []
