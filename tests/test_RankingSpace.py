"""Ranking of the pointings of space observatories.

``Ranking_Space`` and ``Ranking_Space_AI`` read the pointing file with
``pandas.read_csv(..., delim_whitespace=True)``, an argument that pandas 3
removed, so both failed with a ``TypeError`` on current pandas.
"""

import numpy as np
import pandas as pd
import pytest
from astropy.io import ascii
from astropy.table import Table

from tilepy.include.RankingObservationTimes import Ranking_Space, Ranking_Space_AI


class Obspar:
    doPlot = False
    HRnside = 64


@pytest.fixture
def pointing_file(tmp_path):
    """A pointing file as GetUniversalSchedule writes it for a space observatory."""
    table = Table(
        {
            "ObsName": ["SAT"] * 5,
            "RA[deg]": [240.0, 240.4, 243.0, 239.6, 243.5],
            "DEC[deg]": [20.0, 20.3, 22.0, 19.7, 22.4],
            "PGW": [0.05, 0.09, 0.03, 0.07, 0.02],
        }
    )
    path = tmp_path / "SuggestedPointings_GWOptimisation_SAT.txt"
    ascii.write(table, path, overwrite=True, fast_writer=False)
    return path, table


def test_ranking_space(tmp_path, pointing_file):
    path, table = pointing_file

    Ranking_Space(str(tmp_path), str(path), Obspar(), 0.9, 0.2, None)

    ranked = pd.read_csv(tmp_path / "RankingObservations_Space.txt", sep="\t")
    # Every pointing is ranked once, starting with the most probable one
    assert sorted(ranked["PGW"]) == sorted(table["PGW"])
    assert ranked["PGW"][0] == max(table["PGW"])
    # With a strong weight on the distance, the nearest neighbours come next
    assert list(ranked["RA[deg]"][:3]) == [240.4, 240.0, 239.6]


def test_ranking_space_clustering(tmp_path, pointing_file):
    path, table = pointing_file

    Ranking_Space_AI(str(tmp_path), str(path), Obspar(), None)

    ranked = pd.read_csv(tmp_path / "RankingObservations_AI_Space.txt", sep="\t")
    assert sorted(ranked["PGW"]) == sorted(table["PGW"])
    assert list(ranked["Rank"]) == list(range(1, len(table) + 1))
    # Two groups of pointings ~3.5 deg apart, each sorted by probability
    for _, cluster in ranked.groupby("Cluster"):
        assert np.all(np.diff(cluster["PGW"]) <= 0)
    assert ranked["Cluster"].nunique() == 2
