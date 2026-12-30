"""Occultation mask of space observatories.

``OccultationCut`` passed the Sun and Moon avoidance angles as one-element
tuples, so ``healpy.query_disc`` received a one-element array as radius.
NumPy deprecated the implicit conversion to a scalar in 1.25 and raises a
``TypeError`` from 2.4 on, which broke both space schedulers.
"""

import datetime
from types import SimpleNamespace

import healpy as hp
import numpy as np
import pytest
from astropy.coordinates import EarthLocation

from tilepy.include.MaskingTools import (
    GetMoonOccultedPix,
    GetSunOccultedPix,
    OccultationCut,
)

NSIDE = 32
TIME = datetime.datetime(2024, 6, 16, 2, 50, 0)


@pytest.mark.filterwarnings("error::DeprecationWarning")
def test_occultation_cut_masks_sun_moon_and_earth():
    npix = hp.nside2npix(NSIDE)
    prob = np.full(npix, 1.0 / npix)
    obspar = SimpleNamespace(minProbcut=0.01, sunDown=47, moonDown=23, EarthDown=28)
    # A satellite 600 km above the equator
    position = np.array([6978.0, 0.0, 0.0])
    location = EarthLocation(lat=0, lon=0, height=600e3)

    observable, yprob, occulted = OccultationCut(
        prob, True, NSIDE, TIME, obspar, position, location
    )
    occulted = set(occulted)

    sun, _ = GetSunOccultedPix(NSIDE, True, obspar.sunDown, TIME)
    moon, _ = GetMoonOccultedPix(NSIDE, True, obspar.moonDown, TIME)
    assert set(sun) <= occulted
    assert set(moon) <= occulted
    # The discs have the requested radius
    for pixels, radius in ((sun, obspar.sunDown), (moon, obspar.moonDown)):
        expected = 0.5 * (1 - np.cos(np.radians(radius)))
        assert len(pixels) / npix == pytest.approx(expected, rel=0.02)

    # The Earth alone hides more than the Sun and the Moon; part of the sky is left
    assert len(occulted) > len(set(sun) | set(moon))
    assert observable
    assert 0.01 < yprob.sum() < 1 - len(set(sun) | set(moon)) / npix
