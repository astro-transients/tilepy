"""
Previous pointings in a campaign of several observatories.

Which observatory a previous pointing is counted for, the size of the
region it removes from the map, and where the rankings of each observatory
are written. These are the documented rules (``countPrevious`` in the
README); the reference schedules do not exercise them.
"""

import healpy as hp
import numpy as np
import pytest
import synthetic_cases as sc

from tilepy.include.ObservationScheduler import GetUniversalSchedule

CENTRES = [(240.1172, 20.1055), (236.6016, 18.2100), (243.6328, 22.0243)]
MAX_A, MAX_B = 5, 6


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    return sc.Inputs(tmp_path_factory.mktemp("campaign_previous"))


def previous_file(directory, names, fov="2.0"):
    """Three earlier pointings; ``names`` gives ObsName, or None for no column."""
    header = "Time[UTC] RA[deg] DEC[deg] PGW Round"
    header += " Duration FoV\n" if names is None else " ObsName Duration FoV\n"
    lines = []
    for index, (ra, dec) in enumerate(CENTRES):
        name = "" if names is None else f"{names[index]} "
        lines.append(
            f'"2024-07-05 22:{15 * index:02d}:00" {ra} {dec} 0.05 1 {name}15 {fov}\n'
        )
    path = directory / "previous.txt"
    path.write_text(header + "".join(lines))
    return str(path)


def campaign(inputs, directory, pointings, count=(True, True), **site_a):
    sites = [
        sc.make_obspar(
            inputs.config(**{**site, "maxRuns": limit, "countPrevious": counted}),
            inputs.map2d,
            directory,
            obs_time=sc.NOBS_TIME,
        )
        for site, limit, counted in (
            ({**sc.SITE_A, **site_a}, MAX_A, count[0]),
            (sc.SITE_B, MAX_B, count[1]),
        )
    ]
    table = sc.PGWinFoV_NObs(
        sc._skymap(sites[0]), "TEST", sc.NOBS_TIME, pointings, sites, str(directory)
    )[0]
    names = [str(name) for name in table["ObsName"]]
    return table, (names.count("SITE-A"), names.count("SITE-B"))


@pytest.mark.parametrize(
    ("names", "expected"),
    [
        # A pointing named for an observatory uses one of its runs
        (["SITE-A"] * 3, (MAX_A - 3, MAX_B)),
        (["SITE-A", "SITE-A", "SITE-B"], (MAX_A - 2, MAX_B - 1)),
        # A file without names is counted for every observatory
        (None, (MAX_A - 3, MAX_B - 3)),
        # An observatory outside the campaign uses nobody's runs
        (["OTHER"] * 3, (MAX_A, MAX_B)),
    ],
)
def test_previous_pointings_are_counted_per_observatory(
    inputs, tmp_path, names, expected
):
    pointings = previous_file(tmp_path, names)
    assert campaign(inputs, tmp_path, pointings)[1] == expected
    # Without countPrevious the earlier pointings use no run
    assert campaign(inputs, tmp_path, pointings, count=(False, False))[1] == (
        MAX_A,
        MAX_B,
    )


def test_count_previous_is_a_setting_of_each_observatory(inputs, tmp_path):
    pointings = previous_file(tmp_path, None)
    assert campaign(inputs, tmp_path, pointings, count=(True, False))[1] == (
        MAX_A - 3,
        MAX_B,
    )


@pytest.mark.parametrize("names", [["SITE-A"] * 3, ["OTHER"] * 3, None])
def test_single_observatory_counts_every_previous_pointing(inputs, tmp_path, names):
    # Alone, an observatory does not look at the name of a previous pointing
    pointings = previous_file(tmp_path, names)
    for counted, expected in ((True, MAX_A - 3), (False, MAX_A)):
        site = sc.make_obspar(
            inputs.config(**{**sc.SITE_A, "maxRuns": MAX_A, "countPrevious": counted}),
            inputs.map2d,
            tmp_path,
            obs_time=sc.NOBS_TIME,
        )
        site.pointingsFile = pointings
        table = sc.PGWinFoV(sc._skymap(site), "TEST", site, str(tmp_path))[0]
        assert len(table) == expected


def test_previous_pointings_remove_their_region_whoever_observed(inputs, tmp_path):
    # The sky of an earlier pointing is not observed again, also when its
    # observatory is not in the campaign and no run is counted for it
    without = campaign(inputs, tmp_path, None)[0]
    covered = campaign(inputs, tmp_path, previous_file(tmp_path, ["OTHER"] * 3))[0]
    assert np.sum(covered["PGW"]) < 0.9 * np.sum(without["PGW"])
    for ra, dec in CENTRES:
        previous = hp.ang2vec(ra, dec, lonlat=True)
        new = hp.ang2vec(covered["RA[deg]"], covered["DEC[deg]"], lonlat=True)
        assert np.degrees(np.arccos(np.clip(new @ previous, -1, 1))).min() > 1.0


@pytest.mark.parametrize("fov", [0.7, 4.0])
def test_previous_pointing_removes_the_field_of_view_of_the_file(inputs, tmp_path, fov):
    # The first new pointing sees what the earlier fields left: the
    # probability of its field minus the part inside the earlier ones, with
    # the radius written in the file and not the one of the observatory
    pointings = previous_file(tmp_path, ["SITE-A"] * 3, fov=str(fov))
    sites = [
        sc.make_obspar(
            inputs.config(**sc.SITE_A), inputs.map2d, tmp_path, obs_time=sc.NOBS_TIME
        )
    ]
    sky = sc._skymap(sites[0])
    table = sc.PGWinFoV_NObs(
        sky, "TEST", sc.NOBS_TIME, pointings, sites, str(tmp_path)
    )[0]
    nside = sites[0].HRnside
    prob = sky.getMap("prob", nside)

    def disc(ra, dec, radius):
        return hp.query_disc(
            nside,
            hp.ang2vec(ra, dec, lonlat=True),
            np.radians(radius),
            nest=sky.is_nested,
        )

    seen = np.zeros(prob.size, dtype=bool)
    for ra, dec in CENTRES:
        seen[disc(ra, dec, fov)] = True
    first = table[0]
    field = disc(first["RA[deg]"], first["DEC[deg]"], sites[0].FOV)
    assert first["PGW"] == pytest.approx(prob[field][~seen[field]].sum(), abs=2e-4)
    # The two radii of this test give different answers
    other = np.zeros(prob.size, dtype=bool)
    for ra, dec in CENTRES:
        other[disc(ra, dec, sites[0].FOV)] = True
    assert seen.sum() != other.sum()


def test_rankings_of_a_campaign_are_written_per_observatory(inputs, tmp_path):
    sites = [
        sc.make_obspar(
            inputs.config(**{**site, "maxRuns": 3, "doRank": True}),
            inputs.map2d,
            tmp_path,
            obs_time=sc.NOBS_TIME,
        )
        for site in (sc.SITE_A, sc.SITE_B)
    ]
    GetUniversalSchedule(sites)
    (directory,) = tmp_path.glob("*/PGWinFoV_NObs")
    files = [
        "RankingObservationTimes_Complete.txt",
        "RankingObservationTimes_forShifters.txt",
        "RankingObservationTimes_forAlerter.txt",
    ]
    for site in ("SITE-A", "SITE-B"):
        # The schedule of the observatory stays next to the combined one
        assert (directory / f"SuggestedPointings_GWOptimisation_{site}.txt").is_file()
        for name in files:
            assert (directory / site / name).is_file(), (site, name)
    # Nothing is written where the last observatory used to overwrite the others
    assert not any((directory / name).exists() for name in files)
