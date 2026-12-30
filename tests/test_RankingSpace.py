"""Ranking of the pointings of space observatories.

``Ranking_Space`` and ``Ranking_Space_AI`` read the pointing file with
``pandas.read_csv(..., delim_whitespace=True)``, an argument that pandas 3
removed, so both failed with a ``TypeError`` on current pandas.
"""

from pathlib import Path

import healpy as hp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest
import synthetic_cases as sc
from astropy.io import ascii
from astropy.table import Table
from matplotlib import cm
from matplotlib.collections import QuadMesh
from matplotlib.colors import to_rgba

from tilepy.include.RankingObservationTimes import Ranking_Space, Ranking_Space_AI


class Obspar:
    doPlot = False
    HRnside = 64


class PlotObspar(Obspar):
    doPlot = True


class Skymap:
    """Sky map drawn under the pointings: a region elongated around them."""

    is_nested = True

    def __init__(self):
        self.prob = sc.elongated_probability(Obspar.HRnside, 12.0, 2.5)

    def getMap(self, name, nside):
        assert (name, nside) == ("prob", Obspar.HRnside)
        return self.prob


@pytest.fixture
def saved_figures(monkeypatch):
    """Figures saved by the ranking, by file name, kept open to inspect them."""
    figures = {}
    savefig, close = plt.savefig, plt.close

    def keep(fname, *args, **kwargs):
        figures[Path(fname).name] = plt.gcf()
        return savefig(fname, *args, **kwargs)

    monkeypatch.setattr(plt, "savefig", keep)
    monkeypatch.setattr(plt, "close", lambda *args: None)
    yield figures
    close("all")


def map_axes(figure):
    """The axes of the sky map of a figure."""
    (ax,) = [ax for ax in figure.axes if isinstance(ax, hp.projaxes.SphericalProjAxes)]
    return ax


def drawn_pointings(figure):
    """
    Circles drawn on the sky map of a figure, in drawing order.

    Returns their positions in the projection plane and their face colors,
    for circles drawn as lines with a marker or as a scatter plot.
    """
    ax = map_axes(figure)
    xy, colors = [], []
    for line in ax.lines:
        if line.get_marker() == "o":
            assert line.get_markersize() == 5
            assert line.get_markeredgewidth() == 0.3
            assert to_rgba(line.get_markeredgecolor()) == to_rgba("black")
            xy.extend(line.get_xydata())
            colors.extend([to_rgba(line.get_markerfacecolor())] * len(line.get_xdata()))
    for collection in ax.collections:
        # Same area as a marker of size 5
        assert list(collection.get_sizes()) == [25]
        assert list(collection.get_linewidths()) == [0.3]
        assert [tuple(c) for c in collection.get_edgecolors()] == [to_rgba("black")]
        xy.extend(collection.get_offsets())
        colors.extend(collection.get_facecolors())
    return ax, np.array(xy, dtype=float), np.array(colors, dtype=float)


def assert_pointings_drawn(figure, pointings, colors, centre):
    """
    The pointings are drawn in this order, at their position, with these
    colors, on a map centred on the pointing of index ``centre``.
    """
    ax, xy, drawn_colors = drawn_pointings(figure)
    x, y = ax.proj.ang2xy(
        np.array(pointings["RA[deg]"]), np.array(pointings["DEC[deg]"]), lonlat=True
    )
    assert np.allclose(xy, np.column_stack([x, y]), rtol=0, atol=1e-12)
    assert np.allclose(drawn_colors, colors)
    assert np.allclose(xy[centre], 0, rtol=0, atol=1e-12)
    # All the pointings are inside the map
    (xmin, xmax), (ymin, ymax) = ax.get_xlim(), ax.get_ylim()
    assert np.all((xy[:, 0] > xmin) & (xy[:, 0] < xmax))
    assert np.all((xy[:, 1] > ymin) & (xy[:, 1] < ymax))


def write_pointings(tmp_path, ra, dec, pgw):
    """A pointing file as GetUniversalSchedule writes it for a space observatory."""
    table = Table(
        {"ObsName": ["SAT"] * len(ra), "RA[deg]": ra, "DEC[deg]": dec, "PGW": pgw}
    )
    path = tmp_path / "SuggestedPointings_GWOptimisation_SAT.txt"
    ascii.write(table, path, overwrite=True, fast_writer=False)
    return path, table


@pytest.fixture
def pointing_file(tmp_path):
    return write_pointings(
        tmp_path,
        ra=[240.0, 240.4, 243.0, 239.6, 243.5],
        dec=[20.0, 20.3, 22.0, 19.7, 22.4],
        pgw=[0.05, 0.09, 0.03, 0.07, 0.02],
    )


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


def test_rankings_of_a_timed_schedule_keep_their_columns(tmp_path):
    # The space scheduler gives every field an exposure. The rankings order
    # the fields differently, so they do not repeat these times
    table = Table(
        {
            "ObsName": ["SAT"] * 4,
            "RA[deg]": [240.0, 240.4, 243.0, 239.6],
            "DEC[deg]": [20.0, 20.3, 22.0, 19.7],
            "PGW": [0.05, 0.09, 0.03, 0.07],
            "Time[UTC]": [f"2024-06-16 02:{minute}:00" for minute in (27, 28, 29, 30)],
            "Duration": [1.0] * 4,
        }
    )
    path = tmp_path / "SuggestedPointings_GWOptimisation_SAT.txt"
    ascii.write(table, path, overwrite=True, fast_writer=False)

    Ranking_Space(str(tmp_path), str(path), Obspar(), 0.9, 0.2, None)
    Ranking_Space_AI(str(tmp_path), str(path), Obspar(), None)

    ranked = pd.read_csv(tmp_path / "RankingObservations_Space.txt", sep="\t")
    assert list(ranked.columns) == [
        "ObsName",
        "RA[deg]",
        "DEC[deg]",
        "PGW",
        "distance_norm",
        "pgw_norm",
        "score",
    ]
    assert list(ranked["RA[deg]"]) == [240.4, 240.0, 239.6, 243.0]
    clustered = pd.read_csv(tmp_path / "RankingObservations_AI_Space.txt", sep="\t")
    assert list(clustered.columns) == [
        "ObsName",
        "RA[deg]",
        "DEC[deg]",
        "PGW",
        "Cluster",
        "Rank",
    ]


def test_ranking_space_plots(tmp_path, pointing_file, saved_figures):
    path, table = pointing_file

    Ranking_Space(str(tmp_path), str(path), PlotObspar(), 0.9, 0.2, Skymap())

    assert sorted(saved_figures) == [
        "RankingObservations_Space.png",
        "Ranking_BeforeOptimization.png",
    ]
    for name in saved_figures:
        assert (tmp_path / "Ranked_grid" / name).stat().st_size > 0

    # Pointings in ranked order, from yellow for the first to red for the last
    ranked = pd.read_csv(tmp_path / "RankingObservations_Space.txt", sep="\t")
    assert_pointings_drawn(
        saved_figures["RankingObservations_Space.png"],
        ranked,
        cm.autumn(np.linspace(1, 0, len(ranked))),
        centre=0,
    )

    # Pointings in the order of the file, from red for the least probable to
    # yellow for the most probable
    pointings = table.to_pandas()
    pgw = pointings["PGW"]
    assert_pointings_drawn(
        saved_figures["Ranking_BeforeOptimization.png"],
        pointings,
        cm.autumn((pgw - pgw.min()) / (pgw.max() - pgw.min())),
        centre=pgw.idxmax(),
    )


def test_ranking_space_clustering_plot(tmp_path, pointing_file, saved_figures):
    path, _table = pointing_file

    Ranking_Space_AI(str(tmp_path), str(path), PlotObspar(), Skymap())

    assert list(saved_figures) == ["RankingObservations_SpaceClustering.png"]
    for name in saved_figures:
        assert (tmp_path / "Ranked_grid" / name).stat().st_size > 0

    # Pointings in ranked order, from red for the first to yellow for the last
    ranked = pd.read_csv(tmp_path / "RankingObservations_AI_Space.txt", sep="\t")
    assert_pointings_drawn(
        saved_figures["RankingObservations_SpaceClustering.png"],
        ranked,
        cm.autumn(np.linspace(0, 1, len(ranked))),
        centre=0,
    )


def test_ranking_plots_draw_the_pointings_at_once(
    tmp_path, pointing_file, saved_figures
):
    path, table = pointing_file

    Ranking_Space(str(tmp_path), str(path), PlotObspar(), 0.9, 0.2, Skymap())
    Ranking_Space_AI(str(tmp_path), str(path), PlotObspar(), Skymap())

    assert len(saved_figures) == 3
    for figure in saved_figures.values():
        ax = map_axes(figure)
        # A single scatter plot: with a line per pointing, healpy draws the
        # whole figure again for each pointing
        assert [len(c.get_offsets()) for c in ax.collections] == [len(table)]
        assert not [line for line in ax.lines if line.get_marker() == "o"]


@pytest.mark.parametrize(
    ("ra", "pgw", "ranked_ra", "ranked_pgw"),
    [
        # The pointings left are at the position of the last ranked one: the
        # most probable comes first
        (
            [240.0, 242.0, 242.0, 242.0],
            [0.3, 0.2, 0.05, 0.1],
            None,
            [0.3, 0.2, 0.1, 0.05],
        ),
        # The pointings left have no probability: the nearest comes first
        ([240.0, 244.0, 242.0], [0.3, 0.0, 0.0], [240.0, 242.0, 244.0], None),
    ],
    ids=["same position", "no probability"],
)
def test_ranking_space_of_pointings_without_differences(
    tmp_path, ra, pgw, ranked_ra, ranked_pgw
):
    path, table = write_pointings(tmp_path, ra, [20.0] * len(ra), pgw)

    Ranking_Space(str(tmp_path), str(path), Obspar(), 0.9, 0.2, None)

    ranked = pd.read_csv(tmp_path / "RankingObservations_Space.txt", sep="\t")
    assert len(ranked) == len(table)
    if ranked_ra is not None:
        assert list(ranked["RA[deg]"]) == ranked_ra
    if ranked_pgw is not None:
        assert list(ranked["PGW"]) == ranked_pgw


@pytest.mark.parametrize("obspar", [Obspar, PlotObspar], ids=["files", "plots"])
def test_rankings_of_a_single_pointing(tmp_path, obspar):
    path, _table = write_pointings(tmp_path, [240.0], [20.0], [0.3])

    Ranking_Space(str(tmp_path), str(path), obspar(), 0.9, 0.2, Skymap())
    Ranking_Space_AI(str(tmp_path), str(path), obspar(), Skymap())

    ranked = pd.read_csv(tmp_path / "RankingObservations_Space.txt", sep="\t")
    assert ranked[["RA[deg]", "DEC[deg]", "PGW"]].values.tolist() == [
        [240.0, 20.0, 0.3]
    ]
    # A single pointing is a cluster
    ranked = pd.read_csv(tmp_path / "RankingObservations_AI_Space.txt", sep="\t")
    assert ranked[["RA[deg]", "DEC[deg]", "PGW"]].values.tolist() == [
        [240.0, 20.0, 0.3]
    ]
    assert ranked[["Cluster", "Rank"]].values.tolist() == [[0, 1]]
    plots = sorted(path.name for path in tmp_path.glob("Ranked_grid/*.png"))
    assert len(plots) == (3 if obspar.doPlot else 0)


def color_bar(figure, label):
    """The color bar of a figure with this label, as (axes, colors)."""
    (ax,) = [ax for ax in figure.axes if ax.get_ylabel() == label]
    (colors,) = [c for c in ax.collections if isinstance(c, QuadMesh)]
    return ax, colors


def test_ranking_plots_explain_the_colors_of_the_pointings(
    tmp_path, pointing_file, saved_figures
):
    path, table = pointing_file

    Ranking_Space(str(tmp_path), str(path), PlotObspar(), 0.9, 0.2, Skymap())
    Ranking_Space_AI(str(tmp_path), str(path), PlotObspar(), Skymap())

    # Each saved figure has a color bar, which gives the colors of its
    # pointings: ranks from 0, ranks from 1 and probabilities
    ranks = np.arange(len(table))
    pgw = table.to_pandas()["PGW"]
    for name, label, values in [
        ("RankingObservations_Space.png", "Pointing Rank", ranks),
        ("RankingObservations_SpaceClustering.png", "Pointing Rank", ranks + 1),
        ("Ranking_BeforeOptimization.png", "Probability (PGW)", pgw),
    ]:
        figure = saved_figures[name]
        ax, bar_colors = color_bar(figure, label)
        _ax, _xy, colors = drawn_pointings(figure)
        # Within a step of the 256 colors of the map
        assert np.allclose(bar_colors.to_rgba(values), colors, rtol=0, atol=1.01 / 255)
        assert bar_colors.get_clim() == (min(values), max(values))
        # The bar and its labels are inside the figure and do not cover the
        # sky map or its color bar
        figure.canvas.draw()
        bar = ax.get_tightbbox()
        assert bar.x0 >= 0
        assert bar.y0 >= 0
        assert bar.x1 <= figure.bbox.x1
        assert bar.y1 <= figure.bbox.y1
        others = [other for other in figure.axes if other is not ax]
        assert len(others) == 2
        for other in others:
            assert not bar.overlaps(other.get_tightbbox())


def test_ranking_plots_leave_no_figure_open(tmp_path, pointing_file):
    path, _table = pointing_file
    plt.close("all")

    Ranking_Space(str(tmp_path), str(path), PlotObspar(), 0.9, 0.2, Skymap())
    Ranking_Space_AI(str(tmp_path), str(path), PlotObspar(), Skymap())

    assert plt.get_fignums() == []
