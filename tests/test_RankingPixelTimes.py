"""Plots of the times at which the pixels of a space observatory are available."""

import datetime
from pathlib import Path

import healpy as hp
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pytest

from tilepy.include.RankingObservationTimes import (
    PlotAccRegionTimePix,
    PlotAccRegionTimeRadec,
)

NSIDE = 4
START = datetime.datetime(2024, 6, 16, 2, 0)
TIMES = [START + datetime.timedelta(minutes=10 * i) for i in range(4)]
# Pixels available at each time, with their probability
PIXELS_BY_TIME = [[5, 9], [9], [5, 9, 2], []]
PROBABILITIES_BY_TIME = [[0.2, 0.1], [0.1], [0.2, 0.1, 0.3], []]
# Rows of the plot, by increasing probability: pixel, probability and indices
# of the times at which it is available
ROWS = [(9, 0.1, [0, 1, 2]), (5, 0.2, [0, 2]), (2, 0.3, [2])]


@pytest.fixture
def saved_figures(monkeypatch):
    """Figures saved by the plots, by file name, kept open to inspect them."""
    figures = {}
    savefig, close = plt.savefig, plt.close

    def keep(fname, *args, **kwargs):
        figures[Path(fname).name] = plt.gcf()
        return savefig(fname, *args, **kwargs)

    monkeypatch.setattr(plt, "savefig", keep)
    monkeypatch.setattr(plt, "close", lambda *args: None)
    yield figures
    close("all")


def drawn_points(ax):
    """Points of the scatter plots of the axes, as (x, y, color), in drawing order."""
    points = []
    for collection in ax.collections:
        assert list(collection.get_sizes()) == [20]
        offsets = np.asarray(collection.get_offsets(), dtype=float)
        colors = np.broadcast_to(collection.get_facecolors(), (len(offsets), 4))
        edges = np.broadcast_to(collection.get_edgecolors(), (len(offsets), 4))
        assert np.array_equal(colors, edges)
        points.extend((x, y, tuple(color)) for (x, y), color in zip(offsets, colors))
    return points


def expected_points():
    colors = plt.cm.tab20(np.linspace(0, 1, len(ROWS)))
    return [
        (mdates.date2num(TIMES[i]), row, tuple(colors[row]))
        for row, (_pixel, _prob, indices) in enumerate(ROWS)
        for i in indices
    ]


def radec_label(pixel, is_nested):
    theta, phi = hp.pix2ang(NSIDE, pixel, nest=is_nested)
    return f"{np.degrees(phi):.1f}, {90 - np.degrees(theta):.1f}"


def test_pixel_times_plot_reference(tmp_path, saved_figures):
    PlotAccRegionTimePix(str(tmp_path), PIXELS_BY_TIME, PROBABILITIES_BY_TIME, TIMES)

    assert list(saved_figures) == ["Acc_Pointing_Times_Pix.png"]
    assert (tmp_path / "Occ_Space_Obs" / "Acc_Pointing_Times_Pix.png").stat().st_size
    (ax,) = saved_figures["Acc_Pointing_Times_Pix.png"].axes
    # A row per pixel, by increasing probability, with a point at each time
    # at which the pixel is available
    assert drawn_points(ax) == expected_points()
    assert list(ax.get_yticks()) == [0, 1, 2]
    assert [label.get_text() for label in ax.get_yticklabels()] == [
        "9 (p=0.10)",
        "5 (p=0.20)",
        "2 (p=0.30)",
    ]
    assert ax.get_xlabel() == "Time"
    assert ax.get_ylabel() == "Pixels sorted by ascending probability"
    assert ax.xaxis.get_major_formatter().format_data(mdates.date2num(START)) == "02:00"


@pytest.mark.parametrize("is_nested", [False, True], ids=["ring", "nested"])
def test_pixel_times_radec_plot_reference(tmp_path, saved_figures, is_nested):
    PlotAccRegionTimeRadec(
        str(tmp_path), PIXELS_BY_TIME, PROBABILITIES_BY_TIME, TIMES, NSIDE, is_nested
    )

    assert list(saved_figures) == ["Acc_Pointing_Times_Radec.png"]
    assert (tmp_path / "Occ_Space_Obs" / "Acc_Pointing_Times_Radec.png").stat().st_size
    (ax,) = saved_figures["Acc_Pointing_Times_Radec.png"].axes
    assert drawn_points(ax) == expected_points()
    assert list(ax.get_yticks()) == [0, 1, 2]
    # The rows are labelled with the position of the pixels
    assert [label.get_text() for label in ax.get_yticklabels()] == [
        f"{radec_label(pixel, is_nested)} (p={prob:.2f})" for pixel, prob, _ in ROWS
    ]
    assert radec_label(9, False) != radec_label(9, True)
    assert ax.get_xlabel() == "Time of Day"
    assert ax.get_ylabel() == "RA, Dec of Pixels (sorted by ascending probability)"


def test_pixel_times_plots_without_available_pixel(tmp_path, saved_figures):
    empty = [[] for _ in TIMES]

    PlotAccRegionTimePix(str(tmp_path), empty, empty, TIMES)
    PlotAccRegionTimeRadec(str(tmp_path), empty, empty, TIMES, NSIDE, False)

    assert sorted(saved_figures) == [
        "Acc_Pointing_Times_Pix.png",
        "Acc_Pointing_Times_Radec.png",
    ]
    for figure in saved_figures.values():
        (ax,) = figure.axes
        assert drawn_points(ax) == []
        assert list(ax.get_yticks()) == []


def test_pixel_times_plots_leave_no_figure_open(tmp_path):
    plt.close("all")

    PlotAccRegionTimePix(str(tmp_path), PIXELS_BY_TIME, PROBABILITIES_BY_TIME, TIMES)
    PlotAccRegionTimeRadec(
        str(tmp_path), PIXELS_BY_TIME, PROBABILITIES_BY_TIME, TIMES, NSIDE
    )

    assert plt.get_fignums() == []
