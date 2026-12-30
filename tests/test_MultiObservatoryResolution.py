"""
Schedules for several observatories whose configurations give different map
resolutions.

The maps, the candidate positions and the observed pixels of such a schedule
are on the grids of the first observatory. The 2D steps took the resolutions
from the configuration of the observatory they were computed for instead: the
visibility mask of one grid was applied to the map of another one, and pixel
numbers of the two grids were compared with each other.
"""

import healpy as hp
import numpy as np
import pytest
import synthetic_cases as sc

from tilepy.include.MaskingTools import ZenithAngleCut
from tilepy.include.TilingDetermination import PGalinFoV_NObs, PGWinFoV_NObs


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return sc.Inputs(tmp_path_factory.mktemp("inputs"))


def two_sites(inputs, out_dir, second, skymap_file=None, galaxy_file=None, **common):
    """SITE-A with the default resolutions and SITE-B with those of ``second``."""
    site_a = inputs.config(**{**sc.SITE_A, **common})
    site_b = inputs.config(
        **{**sc.SITE_B, "FOV": 1.5, "duration": 20, **common, **second}
    )
    return [
        sc.make_obspar(
            cfg,
            skymap_file or inputs.map2d,
            out_dir,
            galaxy_file,
            obs_time=sc.NOBS_TIME,
        )
        for cfg in (site_a, site_b)
    ]


def schedule_2d(inputs, out_dir, second):
    obspars = two_sites(inputs, out_dir, second)
    pointings, _ = PGWinFoV_NObs(
        sc._skymap(obspars[0]),
        "SYNTH2D",
        obspars[0].obsTime,
        None,
        obspars,
        str(out_dir),
    )
    return sc.table_to_records(pointings)["pointings"]


@pytest.mark.parametrize(
    "second",
    [
        {"reducedNside": 64},
        {"reducedNside": 256},
        {"reducedNside": 64, "HRnside": 256},
    ],
)
def test_2d_schedule_uses_the_grids_of_the_first_observatory(inputs, tmp_path, second):
    reference = schedule_2d(inputs, tmp_path / "same", {})

    pointings = schedule_2d(inputs, tmp_path / "other", second)

    assert {row["ObsName"] for row in reference} == {"SITE-A", "SITE-B"}
    assert pointings == reference


def test_3d_schedule_uses_the_grids_of_the_first_observatory(inputs, tmp_path):
    def schedule(out_dir, second):
        obspars = two_sites(
            inputs,
            out_dir,
            second,
            inputs.map3d,
            inputs.galaxies,
            algorithm="3D",
            minProbcut=0.01,
        )
        pointings, _, _ = PGalinFoV_NObs(
            sc._skymap(obspars[0]),
            "SYNTH3D",
            obspars[0].obsTime,
            None,
            str(inputs.galaxies),
            obspars,
            str(out_dir),
        )
        return sc.table_to_records(pointings)["pointings"]

    reference = schedule(tmp_path / "same", {})

    pointings = schedule(tmp_path / "other", {"reducedNside": 64, "HRnside": 256})

    assert {row["ObsName"] for row in reference} == {"SITE-A", "SITE-B"}
    assert pointings == reference


def test_zenith_cut_masks_the_map_it_is_given(inputs, tmp_path):
    cfg = inputs.config(**sc.SITE_A)
    obspar = sc.make_obspar(cfg, inputs.map2d, tmp_path, obs_time=sc.NOBS_TIME)
    skymap = sc._skymap(obspar)
    coarse = skymap.getMap("prob", 64)
    assert obspar.reducedNside == 128

    observable, masked = ZenithAngleCut(
        coarse, skymap.is_nested, obspar.obsTime, obspar
    )

    obspar.reducedNside = 64
    expected_observable, expected = ZenithAngleCut(
        coarse, skymap.is_nested, obspar.obsTime, obspar
    )
    assert masked.shape == (hp.nside2npix(64),)
    assert observable == expected_observable
    np.testing.assert_array_equal(masked.mask, expected.mask)
    assert 0 < masked.mask.sum() < masked.size
