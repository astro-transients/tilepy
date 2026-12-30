"""
Where an observatory may point in grey time.

The schedulers used to apply the Moon distance cut in three different ways:

* ``ZenithAngleCut`` replaced the zenith mask by the Moon distance mask
  instead of combining the two;
* ``ComputeProbability2D`` used ``90 - maxZenith`` as the smallest distance
  to the Moon instead of ``minMoonSourceSeparation``;
* none of them used ``maxMoonSourceSeparation``, and
  ``FulfillsRequirementGreyObservations`` removed the galaxies around a Moon
  that had already set.

They now all select the directions above the zenith cut that are, while the
Moon is up, between the smallest and the largest allowed distance to it, as
``VisibilityWindow`` does when it ranks the pointings.
"""

import datetime
from types import SimpleNamespace

import astropy.units as u
import numpy as np
import pytest
import synthetic_cases as sc
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body
from astropy.table import Table
from astropy.time import Time

from tilepy.include._fast import (
    moon_separation_limits,
    pixel_grid,
    visible_from_ground,
)
from tilepy.include.CampaignDefinition import ObservationParameters
from tilepy.include.MaskingTools import (
    FulfillsRequirementGreyObservations,
    ZenithAngleCut,
)

NSIDE = 32
LOCATION = EarthLocation(lat=28.75 * u.deg, lon=-17.5 * u.deg, height=2200 * u.m)
# First quarter Moon on 14 June 2024: up in the evening, set after 01:30 UTC
MOON_UP = datetime.datetime(2024, 6, 14, 22, 30)
MOON_LOW = datetime.datetime(2024, 6, 15, 0, 45)
MOON_DOWN = datetime.datetime(2024, 6, 15, 3, 0)


def obspar_for(**overrides):
    values = {
        "reducedNside": NSIDE,
        "minProbcut": 0.01,
        "maxZenith": 60,
        "location": LOCATION,
        "useGreytime": True,
        "moonDown": -0.5,
        "minMoonSourceSeparation": 30,
        "maxMoonSourceSeparation": 145,
    }
    return SimpleNamespace(**{**values, **overrides})


def with_astropy(ra, dec, time):
    """Altitude, distance to the Moon and altitude of the Moon."""
    frame = AltAz(obstime=time, location=LOCATION)
    altaz = SkyCoord(ra, dec, frame="icrs", unit="deg").transform_to(frame)
    moon = get_body("moon", Time(time, scale="utc")).transform_to(frame)
    return altaz.alt.deg, altaz.separation(moon).deg, moon.alt.deg


@pytest.fixture(scope="module")
def sky():
    return pixel_grid(NSIDE, True)


@pytest.mark.parametrize("time", [MOON_UP, MOON_LOW])
@pytest.mark.parametrize(("smallest", "largest"), [(30, 145), (60, 100), (0, 360)])
def test_moon_up_restricts_the_distance_to_the_moon(sky, time, smallest, largest):
    ra, dec, xyz = sky
    obspar = obspar_for(
        minMoonSourceSeparation=smallest, maxMoonSourceSeparation=largest
    )
    alt, distance, moon_alt = with_astropy(ra, dec, time)
    assert moon_alt > 5

    visible = visible_from_ground(ra, dec, xyz, time, obspar)

    expected = (alt > 30) & (distance > smallest) & (distance < largest)
    assert np.array_equal(visible, expected)
    assert moon_separation_limits(time, obspar) == (smallest, largest)
    # Both cuts remove something, except the ones that cannot
    above = alt > 30
    assert (visible.sum() < above.sum()) == ((smallest, largest) != (0, 360))


def test_moon_down_leaves_the_zenith_cut_only(sky):
    ra, dec, xyz = sky
    obspar = obspar_for(minMoonSourceSeparation=60, maxMoonSourceSeparation=100)
    alt, distance, moon_alt = with_astropy(ra, dec, MOON_DOWN)
    assert moon_alt < -5

    visible = visible_from_ground(ra, dec, xyz, MOON_DOWN, obspar)

    assert moon_separation_limits(MOON_DOWN, obspar) is None
    assert np.array_equal(visible, alt > 30)
    # The cut on the distance would have removed directions that are fine
    assert (visible & ((distance < 60) | (distance > 100))).any()


def test_dark_time_observatory_ignores_the_moon(sky):
    ra, dec, xyz = sky
    obspar = obspar_for(useGreytime=False, minMoonSourceSeparation=60)
    alt, _, _ = with_astropy(ra, dec, MOON_UP)

    assert np.array_equal(visible_from_ground(ra, dec, xyz, MOON_UP, obspar), alt > 30)


def test_missing_limits_do_not_restrict(sky):
    ra, dec, xyz = sky
    obspar = obspar_for(minMoonSourceSeparation=None, maxMoonSourceSeparation=None)
    del obspar.moonDown
    alt, _, _ = with_astropy(ra, dec, MOON_UP)

    assert moon_separation_limits(MOON_UP, obspar) == (0.0, 360.0)
    assert np.array_equal(visible_from_ground(ra, dec, xyz, MOON_UP, obspar), alt > 30)


@pytest.mark.parametrize("is_nested", [True, False], ids=["nested", "ring"])
def test_zenith_angle_cut_combines_the_two_masks(is_nested):
    ra, dec, _ = pixel_grid(NSIDE, is_nested)
    prob = np.full(len(ra), 1.0 / len(ra))
    obspar = obspar_for(minMoonSourceSeparation=40, maxMoonSourceSeparation=110)
    alt, distance, _ = with_astropy(ra, dec, MOON_UP)

    observable, yprob = ZenithAngleCut(prob, is_nested, MOON_UP, obspar)

    masked = (alt < 30) | (distance < 40) | (distance > 110)
    assert np.array_equal(np.ma.getmaskarray(yprob), masked)
    assert observable
    assert yprob.sum() == pytest.approx(1 - masked.mean())
    # Pixels below the zenith cut stay masked far from the Moon, which was
    # not the case
    assert np.ma.getmaskarray(yprob)[(alt < 30) & (distance > 40)].all()


def test_zenith_angle_cut_counts_the_probability_that_can_be_observed():
    # All the probability is in the sky, but within 40 deg of the Moon
    ra, dec, _ = pixel_grid(NSIDE, True)
    alt, distance, _ = with_astropy(ra, dec, MOON_UP)
    prob = ((alt > 30) & (distance < 35)).astype(float)
    assert prob.sum() > 0
    prob /= prob.sum()

    for smallest, expected in ((40, False), (20, True)):
        obspar = obspar_for(minMoonSourceSeparation=smallest, minProbcut=0.3)
        observable, _ = ZenithAngleCut(prob, True, MOON_UP, obspar)
        assert observable is expected


def test_galaxies_at_an_allowed_distance_from_the_moon():
    rng = np.random.default_rng(4)
    ra = rng.uniform(0, 360, 500)
    dec = np.degrees(np.arcsin(rng.uniform(-1, 1, 500)))
    galaxies = Table({"RAJ2000": ra, "DEJ2000": dec})
    obspar = obspar_for(minMoonSourceSeparation=50, maxMoonSourceSeparation=120)
    _, distance, _ = with_astropy(ra, dec, MOON_UP)

    mask = FulfillsRequirementGreyObservations(MOON_UP, galaxies, obspar)

    assert np.array_equal(mask, (distance > 50) & (distance < 120))
    assert 0 < mask.sum() < len(mask)
    assert FulfillsRequirementGreyObservations(MOON_DOWN, galaxies, obspar).all()
    assert len(FulfillsRequirementGreyObservations(MOON_UP, galaxies[:0], obspar)) == 0


def test_largest_distance_defaults_to_no_limit(tmp_path):
    text = sc.CONFIG.format(**sc.CONFIG_DEFAULTS).replace(
        "maxMoonSourceSeparation = 145\n", ""
    )
    assert "maxMoonSourceSeparation" not in text
    cfg = tmp_path / "config.ini"
    cfg.write_text(text)
    obspar = ObservationParameters()

    obspar.from_configfile(str(cfg))

    assert obspar.maxMoonSourceSeparation == 360
    assert obspar.minMoonSourceSeparation == 30


# ---------------------------------------------------------------------------
# Schedules
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return sc.Inputs(tmp_path_factory.mktemp("synthetic"))


def moon_of_pointings(pointings):
    """Distance to the Moon and altitude of the Moon for each pointing."""
    distance, moon_alt = [], []
    for row in pointings:
        time = datetime.datetime.fromisoformat(str(row["Time[UTC]"]))
        _, d, m = with_astropy(row["RA[deg]"], row["DEC[deg]"], time)
        distance.append(float(d))
        moon_alt.append(float(m))
    return np.array(distance), np.array(moon_alt)


@pytest.mark.parametrize(
    "case", [sc.case_2d_greytime, sc.case_3d_integrated_greytime], ids=["2D", "3D"]
)
@pytest.mark.parametrize(
    "limits",
    [{"minMoonSourceSeparation": 65}, {"maxMoonSourceSeparation": 55}],
    ids=["smallest", "largest"],
)
def test_schedule_respects_the_limits_while_the_moon_is_up(
    inputs, tmp_path, case, limits
):
    # The localisation region lies 45 to 75 deg from the Moon
    unrestricted = case(inputs, tmp_path / "free")
    distance, moon_alt = moon_of_pointings(unrestricted)
    up = moon_alt > -0.5
    assert (distance[up] < 65).any() and (distance[up] > 55).any()

    pointings = case(inputs, tmp_path / "limited", **limits)

    distance, moon_alt = moon_of_pointings(pointings)
    up = moon_alt > -0.5
    assert up.any() and (~up).any()
    assert (distance[up] > limits.get("minMoonSourceSeparation", 0)).all()
    assert (distance[up] < limits.get("maxMoonSourceSeparation", 360)).all()
    # Once the Moon has set, the directions close to it are observed
    assert (distance[~up] < 65).any()
