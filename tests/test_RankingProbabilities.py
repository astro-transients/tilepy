"""GW and galaxy probabilities inside the field of view of ranked pointings.

The probabilities computed by ``ProbabilitiesinPointings3D`` and
``PGGPGalinFOV`` are compared with a direct computation: the sum over the
pixels of the disc for the GW probability, the sum over the galaxies closer
than the radius of the field of view for the galaxy probability.

All tests are network-free.
"""

import astropy.units as u
import healpy as hp
import numpy as np
import pytest
import synthetic_cases as sc
from astropy.coordinates import SkyCoord
from astropy.table import Table

from tilepy.include import RankingObservationTimes
from tilepy.include.RankingObservationTimes import (
    PGGPGalinFOV,
    ProbabilitiesinPointings3D,
)

NSIDE = 64
FOV = 2.5
# Pointings in the middle of the galaxies, across RA = 0, at the poles and
# without any galaxy
POINTINGS = [
    (240.0, 20.0),
    (243.1234, 21.9876),
    (0.4, 10.0),
    (359.7, -5.0),
    (120.0, 89.5),
    (240.0, -89.0),
    (60.0, -40.0),
]


def sphere(rng, n):
    """Positions spread uniformly over the sky."""
    return rng.uniform(0.0, 360.0, n), np.degrees(np.arcsin(rng.uniform(-1.0, 1.0, n)))


@pytest.fixture(scope="module")
def catalogue():
    rng = np.random.default_rng(42)
    ra, dec = sphere(rng, 30000)
    # No galaxy around the last pointing
    last = SkyCoord(*POINTINGS[-1], unit="deg")
    keep = SkyCoord(ra, dec, unit="deg").separation(last) > 2 * FOV * u.deg
    ra, dec = ra[keep], dec[keep]
    # More galaxies around the first pointings, with a larger probability
    dp_dV = rng.uniform(0.0, 1e-9, ra.size)
    ra = np.concatenate([ra, 240.0 + rng.uniform(-8.0, 8.0, 3000)])
    dec = np.concatenate([dec, 20.0 + rng.uniform(-8.0, 8.0, 3000)])
    dp_dV = np.concatenate([dp_dV, rng.uniform(0.0, 2e-8, 3000)])
    return Table({"RAJ2000": ra, "DEJ2000": dec, "dp_dV": dp_dV})


@pytest.fixture(scope="module")
def prob():
    """Sky map centred on the first pointing, in NESTED and RING ordering."""
    nested = sc.elongated_probability(NSIDE, 12.0, 2.5)
    return {True: nested, False: hp.reorder(nested, n2r=True)}


def direct(catalogue, prob, ra, dec, total, is_nested=True):
    """Probabilities in the field of view, from all the galaxies."""
    centre = SkyCoord(ra, dec, unit="deg")
    disc = hp.query_disc(
        NSIDE, hp.ang2vec(ra, dec, lonlat=True), np.radians(FOV), nest=is_nested
    )
    prob = prob[is_nested]
    galaxies = SkyCoord(catalogue["RAJ2000"], catalogue["DEJ2000"], unit="deg")
    in_fov = galaxies.separation(centre).deg <= FOV
    return prob[disc].sum(), catalogue["dp_dV"][in_fov].sum() / total, in_fov.sum()


@pytest.mark.parametrize("is_nested", [True, False])
def test_probabilities_in_fov_reference(catalogue, prob, is_nested):
    total = catalogue["dp_dV"].sum()
    counts = []
    for ra, dec in POINTINGS:
        pgw, pgal = PGGPGalinFOV(
            catalogue, ra, dec, prob[is_nested], is_nested, total, FOV, NSIDE
        )
        expected_pgw, expected_pgal, count = direct(
            catalogue, prob, ra, dec, total, is_nested
        )
        counts.append(count)

        assert pgw == pytest.approx(expected_pgw, rel=1e-12)
        # The same galaxies, summed in the same order
        assert pgal == expected_pgal

    # Galaxies in every field of view but the last
    assert all(count > 5 for count in counts[:-1])
    assert counts[0] > 100
    assert counts[-1] == 0


def test_probabilities_in_pointings_reference(catalogue, prob):
    total = catalogue["dp_dV"].sum()
    pointings = Table(
        {
            "Pointing": range(len(POINTINGS)),
            "RA[deg]": [ra for ra, _dec in POINTINGS],
            "DEC[deg]": [dec for _ra, dec in POINTINGS],
        }
    )

    result = ProbabilitiesinPointings3D(
        catalogue, pointings, FOV, total, prob[True], True, NSIDE
    )

    assert result is pointings
    expected = [direct(catalogue, prob, ra, dec, total) for ra, dec in POINTINGS]
    # Rounded to 4 decimals
    assert list(result["Pgw"]) == [round(pgw, 4) for pgw, _pgal, _count in expected]
    assert list(result["Pgal"]) == [round(pgal, 4) for _pgw, pgal, _count in expected]
    assert result["Pgw"][0] > 0.02
    assert result["Pgal"][0] > 0.02
    assert np.all(result["Pgal"][:-1] > 0)
    assert result["Pgal"][-1] == 0


@pytest.mark.parametrize("fov", [0.05, 2.5, 30.0])
def test_galaxies_at_the_edge_of_the_field_of_view(prob, fov):
    centre = SkyCoord(243.1234, 21.9876, unit="deg")
    # Galaxies around the centre, from just inside to just outside the field
    distances = fov + np.array([-1e-3, -1e-7, -1e-11, 1e-11, 1e-7, 1e-3, 0.02])
    angles = np.linspace(0.0, 360.0, distances.size, endpoint=False)
    galaxies = centre.directional_offset_by(angles * u.deg, distances * u.deg)
    # The sum of the probabilities tells which galaxies are counted
    catalogue = Table(
        {
            "RAJ2000": galaxies.ra.deg,
            "DEJ2000": galaxies.dec.deg,
            "dp_dV": 2.0 ** np.arange(distances.size),
        }
    )

    _pgw, pgal = PGGPGalinFOV(
        catalogue, centre.ra.deg, centre.dec.deg, prob[True], True, 1.0, fov, NSIDE
    )

    galaxies = SkyCoord(catalogue["RAJ2000"], catalogue["DEJ2000"], unit="deg")
    in_fov = galaxies.separation(centre).deg <= fov
    assert in_fov[:2].all()
    assert not in_fov[-3:].any()
    assert pgal == catalogue["dp_dV"][in_fov].sum()


def test_galaxy_positions_are_computed_once(catalogue, prob, monkeypatch):
    sizes = []
    unit_vectors = RankingObservationTimes._unit_vectors

    def counting_unit_vectors(ra, dec):
        sizes.append(len(ra))
        return unit_vectors(ra, dec)

    monkeypatch.setattr(RankingObservationTimes, "_unit_vectors", counting_unit_vectors)
    pointings = Table(
        {
            "RA[deg]": [ra for ra, _dec in POINTINGS],
            "DEC[deg]": [dec for _ra, dec in POINTINGS],
        }
    )
    total = catalogue["dp_dV"].sum()

    ProbabilitiesinPointings3D(
        catalogue, pointings, FOV, total, prob[True], True, NSIDE
    )

    # Once for all the pointings
    assert sizes == [len(catalogue)]

    # The vectors of the galaxies can be given for a single pointing
    ra, dec = POINTINGS[0]
    vectors = unit_vectors(catalogue["RAJ2000"], catalogue["DEJ2000"])
    assert PGGPGalinFOV(
        catalogue, ra, dec, prob[True], True, total, FOV, NSIDE, catVec=vectors
    ) == PGGPGalinFOV(catalogue, ra, dec, prob[True], True, total, FOV, NSIDE)
    assert len(sizes) == 2
