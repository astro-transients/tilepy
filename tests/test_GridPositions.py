"""
Positions of the 2D grid tiling.

``GetBestGridPos2D`` goes through the candidate positions from the most
probable one and keeps those that add more than ``minProbcut`` to what the
positions kept before them cover. The pixels of the candidates it did not
keep were marked as covered as well, so the thin crescents that the
neighbours of a kept position add removed the map ring by ring and hardly
any other position was kept.
"""

import healpy as hp
import numpy as np
import pytest

from tilepy.include.MaskingTools import GetBestGridPos2D

HR_NSIDE = 256
REDUCED_NSIDE = 64


@pytest.fixture(scope="module")
def localisation():
    """A Gaussian region of 6 deg: the map, its low-resolution version and
    the pixels of the 90% region."""
    npix = hp.nside2npix(HR_NSIDE)
    centre = hp.ang2vec(150.0, -20.0, lonlat=True)
    distance = np.arccos(
        np.clip(np.array(hp.pix2vec(HR_NSIDE, np.arange(npix))).T @ centre, -1, 1)
    )
    high = np.exp(-0.5 * (distance / np.radians(6.0)) ** 2)
    high /= high.sum()
    low = hp.ud_grade(high, REDUCED_NSIDE, power=-2)
    order = np.argsort(low)[::-1]
    region = order[np.cumsum(low[order]) < 0.9]
    return high, low, region


def tile(localisation, radius, min_prob_cut, max_runs=1000):
    high, low, region = localisation
    return GetBestGridPos2D(
        low,
        False,
        high,
        HR_NSIDE,
        REDUCED_NSIDE,
        region.copy(),
        radius,
        max_runs,
        [],
        False,
        None,
        0,
        [],
        min_prob_cut,
    )


def covered_by(positions, radius):
    covered = np.zeros(hp.nside2npix(HR_NSIDE), dtype=bool)
    for ra, dec in zip(positions["PIXRA"], positions["PIXDEC"]):
        disc = hp.query_disc(
            HR_NSIDE, hp.ang2vec(ra, dec, lonlat=True), np.radians(radius)
        )
        covered[disc] = True
    return covered


@pytest.mark.parametrize(
    ("radius", "min_prob_cut"), [(1.5, 0.005), (1.5, 0.02), (3.0, 0.02)]
)
def test_no_position_left_that_adds_more_than_the_cut(
    localisation, radius, min_prob_cut
):
    high, _, region = localisation

    positions = tile(localisation, radius, min_prob_cut)

    covered = covered_by(positions, radius)
    remaining = np.where(covered, 0.0, high)
    for pixel in region:
        disc = hp.query_disc(
            HR_NSIDE, hp.pix2vec(REDUCED_NSIDE, pixel), np.radians(radius)
        )
        assert remaining[disc].sum() <= min_prob_cut


def test_region_is_tiled_beyond_the_first_position(localisation):
    high, _, _ = localisation

    positions = tile(localisation, 1.5, 0.02)

    # The marginally best fields cover almost 30% of the map together.
    assert len(positions) == 12
    assert high[covered_by(positions, 1.5)].sum() == pytest.approx(0.299, abs=0.002)


def test_each_field_adds_the_most_remaining_probability(localisation):
    high, _, region = localisation
    positions = tile(localisation, 1.5, 0.005, max_runs=5)
    discs = [
        hp.query_disc(HR_NSIDE, hp.pix2vec(REDUCED_NSIDE, i), np.radians(1.5))
        for i in region
    ]
    remaining = high.copy()
    for row in positions:
        pixels = discs[list(region).index(row["PIX"])]
        best = max(remaining[disc].sum() for disc in discs)
        assert remaining[pixels].sum() == pytest.approx(best)
        assert row["PIXGAIN"] == pytest.approx(best)
        assert row["PIXFOVPROB"] == pytest.approx(high[pixels].sum())
        remaining[pixels] = 0
    assert positions["PIXGAIN"].sum() == pytest.approx(
        high[covered_by(positions, 1.5)].sum()
    )


def test_positions_are_those_of_the_candidates(localisation):
    _, _, region = localisation

    positions = tile(localisation, 3.0, 0.02)

    assert set(positions["PIX"]) <= set(region)
    assert len(set(positions["PIX"])) == len(positions)
    assert np.all(np.diff(positions["PIXGAIN"]) <= 0)
