# Review changelog: speed-ups, fixes and open findings

| | |
|---|---|
| Branch | `claude/dreamy-hamilton-js0cgg` |
| Base | `master` at `b8304b0` (2026-12-21) |
| Commits | 62, listed in [section 8](#8-commit-index); the commit that adds this file is the 63rd. The commits after it are listed in [section 11](#117-checks-of-this-section) |
| Date of this document | 2026-12-30 |

**Follow-up to the review** — [Section 10](#10-follow-up-fixes-from-the-code-review) covers the 19 fixes of a second review, with updated reference schedules and new medium and large measurements. [Section 11](#11-review-of-the-follow-up-fixes-and-corrections-to-them) reviews these fixes and lists what was corrected afterwards; where the two differ, section 11 holds.

This document supports the code review of the branch.
It records what a review of `src/tilepy/include`, the command line, the tests, the packaging and the CI found, how serious each finding is, what was changed and how the change was checked.
Findings that were *not* fixed are in [section 5](#5-findings-not-fixed-and-open-decisions).

## 1. Summary

The original review below describes the draft at `b5450ef`. For the current results see [section 10](#10-follow-up-fixes-from-the-code-review) and [section 11](#11-review-of-the-follow-up-fixes-and-corrections-to-them).

The scheduling loops repeated work that does not depend on the time step, and kept the observed pixels in Python lists.
Removing that makes the nine benchmark cases whose schedule is unchanged 8 to 12 times faster. Three grid and space cases gain more, but their schedule changes as well, so their times do not compare like for like ([section 7](#7-measurements)).
The review also found bugs: some break tilepy on current pandas and NumPy, some give wrong schedules, some drop observatories from a campaign.

| | Before | After |
|---|---|---|
| Benchmark, 12 scheduler cases, medium scale | 125.0 s | 13.1 s |
| Benchmark, large scale | 2016.8 s | 90.7 s |
| Tests collected | 219 | 774 (772 offline, 2 need the network) |
| `src/`: 16 files | | +3060 −2567 lines |
| `tests/`: 34 files | | +9375 lines |

Suggested reading order for a reviewer:

1. [Section 3](#3-changes-that-alter-results): every change that alters a schedule or an output. These need agreement on the science, not only on the code.
2. [Section 5](#5-findings-not-fixed-and-open-decisions): what is left to decide.
3. [Section 4](#4-entries-by-area): the entries, by area.
4. [Section 6](#6-deviations-from-the-plan-and-corrections): where the work departs from the agreed plan, and statements in commit messages that later turned out to be inexact.

Each entry has an ID (`SCHED-6`, `MAP-3`, ...) that review comments can refer to.
Source paths without a directory are in `src/tilepy/include/`.

## 2. How the changes were checked

| Check | Result on the original draft |
|---|---|
| Offline test suite, Python 3.12, NumPy 1.26.4, pandas 3.0.3, astropy 7.2.0, healpy 1.19.0 | 762 passed |
| Same, Python 3.12, NumPy 2.6.0, pandas 3.1.2, astropy 8.0.3, healpy 1.20.1 | 762 passed |
| Same, `uv sync --frozen --extra tests` on Python 3.13 | 762 passed |
| Same, `uv sync --frozen --extra tests` on Python 3.11 (NumPy 2.4.6) | 762 passed |
| Two network cases and ten offline CLI tests (`tests/test_ObservationScheduler.py`, `tests/test_Tiling_Observations.py`) | 12 passed, see the limits below |
| GitHub Actions on the push of `b5450ef`: `pytest tests/` on Python 3.11, 3.12 and 3.13 (NumPy 2.6.0, pandas 3.1.2, astropy 8.0.3, python-dateutil 4.0.0) | 774 passed on each |
| Same run: notebook `examples/launcher/Tiling_Observations_Nobs.ipynb` (HESS + LST) | passed on each |
| Reference schedules, `tests/test_SchedulerRegression.py` | unchanged when regenerated |
| `pre-commit run --all-files` (ruff, ruff format, codespell, file hygiene) | passed |
| Command line on three LVK sky maps, code at `b8304b0` against the head | [section 7](#7-measurements) |

How results were protected:

- **Reference schedules** (`NET-1`). Twelve cases cover every scheduler. The reference file was recorded with the source of `b8304b0` in `c083549` and is changed by four commits, which say so: `9633e9c`, `0e63083`, `f359686`, `434fcdb`.
- **Comparison with the replaced code.** The speed-ups of the scheduling loops, the map reading and the ranking have tests that compare the new code with the implementation it replaces, bit for bit where the entry says so.
- **Failing first.** The tests named under "Checked" in a bug-fix entry were seen to fail on the code before the fix. An entry without a "Checked" line has no test of its own.

CI ran on 19 pushes of the branch. The last 6 pass, from `7fdc9d6` on. The first 13 failed for two reasons, both described in `DEV-7`: `six` missing from a fresh installation (`CFG-2`), then a failure this branch introduced and later fixed (`SCHED-6`).

Limits of the checks:

- **No GLADE+.** The galaxy catalogue is not reachable from where this work was done. The 3D command-line runs and the local runs of the network tests used a synthetic catalogue in the GLADE+ layout (300 000 galaxies spread evenly over the sky). Effects on 3D schedules are therefore shown in direction and rough size only.
- **Single timings.** The benchmark and the command-line runs were timed once each, on a shared 4-core machine.
- **Component timings.** Timings marked † were measured when the change was made and were not repeated in the final verification.
- **No instrument data.** Nothing was compared with schedules that an observatory actually used.

## 3. Changes that alter results

Everything else on the branch leaves the schedules and output files of runs that worked before unchanged.
"Approved" marks the four changes that were agreed before the work started.

| ID | What changes | Size of the effect | Note |
|---|---|---|---|
| `GAL-1` | Galaxy weights on multi-order maps no longer scale with the size of the pixel | Share of the summed weight inside the 90% region of three LVK maps: 0.50, 0.43, 0.49 → 0.90, 0.89, 0.90 | Approved |
| `VIS-1` | Grey time: zenith and Moon-distance cuts are combined; `minMoonSourceSeparation` and `maxMoonSourceSeparation` are applied, and only while the Moon is up | Synthetic case: covered probability changes by up to 0.39 for strict limits, none for the limits of the examples (30°, 145°) | Approved |
| `SPACE-3` | South Atlantic Anomaly test uses the field of the observation date, not of 1900 | Field 7% weaker | Approved |
| `SPACE-4` | South Atlantic Anomaly test uses the complete IGRF field, not its dipole term | With `SAAThreshold = 25000`, a Swift-like orbit is flagged 26% of the time (was never) | Goes beyond what was approved; see `OPEN-1` |
| `SPACE-2` | Earth, Sun and Moon exclusion discs of space observatories are centred on these bodies | The Earth disc was 70° to 110° from the nadir, the Sun disc 50° to 130° from the Sun | New finding |
| `SCHED-5` | Grid tiling: only positions that are kept mark their pixels as covered | Gaussian region, FoV 1.5°, cut 0.005: 25 → 125 positions kept | New finding; can be dropped on its own |
| `SCHED-6` | 2D schedules for several observatories use one pixel grid | HESS + LST on S240422ed: 14 → 15 pointings, PGW 0.693 → 0.738 | Bug fix |
| `SCHED-1` | End of night of an observatory is tested with its own `useGreytime` | Depends on the campaign | Bug fix |
| `SCHED-2` | `PGalinFoV_NObs` reduces `maxRuns` by previous pointings only with `countPrevious` | Up to as many more pointings as the file holds | Bug fix |
| `SCHED-8` | `PGalinFoV_NObs`, integrated strategy: a slot without round-2 candidate is used for round 1 | One more pointing in the test case | Bug fix |
| `VIS-3`, `VIS-4` | Observatories of a campaign are no longer dropped when they have a night ahead; start times are exact to the second | Sites in the Americas were dropped; starts up to one minute earlier | Bug fix |
| `VIS-5` | Veto windows are cut at their bounds | Sub-second: a run after a veto starts at 02:34:00.000 instead of 02:34:00.96 | |
| `VIS-6` | Nights and Moon intervals shorter than six hours are found | A first run was scheduled 24 hours late at 43.9° N in June | Bug fix |
| `MAP-1` | Event names come from the sky map again | Output directory of a map downloaded from GraceDB: `S240915b` instead of `G511905`; of a Gaussian run: `gaussian_event` instead of `None` | Bug fix |
| `MAP-5` | A histogram-like RING map requested at higher resolution is split between children | Rare input | Bug fix |
| `MAP-7` | `PROBDENSITY` without unit is per steradian; pixels without finite probability count as zero | Only files that were read wrongly or not at all | Bug fix |
| `RANK-4` | Pgal in the ranking files equals Pgal of the schedule | 1% with the default catalogue cut, factor 1.8 with a cut of 0.3 | Bug fix |
| `RANK-11` | Space ranking plots show the colour bar of the pointings | Figure only | Can be dropped on its own |
| `CFG-1` | Configuration errors raise instead of giving an empty schedule | A 3D configuration without `strategy`, a missing file | Bug fix |
| `CFG-3` | tilepy no longer adds one log handler per module | Messages appear once | |
| `GAL-2` | A NaN in the first row of the catalogue no longer drops every galaxy | Rare input | Bug fix |
| `SCHED-3` | Two plots of the space schedulers are corrected (pixel ordering, centre of the clustering plot) | Figures only | Bug fix |
| `RANK-8` | Ranked space pointings are drawn as one scatter plot | Figures only: 0.13% of the pixels differ, on the outline of the markers | |
| `RANK-3` | No error is logged when a 2D schedule is plotted without galaxies | Log only | |

Not in this table, because the result does not change: the fast visibility (`PERF-3`) was approved as a change at the level of 20 arcsec but was implemented exactly (see `DEV-1`).

### 3.1 Changes to the interface

Found by comparing the function signatures of `src/tilepy/include` at the base and at the head. Arguments were only added, at the end and with a default, except where noted.

| Kind | Name | Entry |
|---|---|---|
| Removed | `MapReaderLegacy`, `validate_source_params` | `MAP-6` |
| Removed | `read_ranked_pointings` | `RANK-9` |
| Removed | `Tools.query_square`, `Tools.hexagon_vertices`, `decimal_year` | `CFG-4` |
| Removed | `Observer.get_excluded_constraint_time_interval`, `NextWindowTools.CheckWindowCreateArray`, `NextWindowTools.EndObservationWindow`, `Tools.UTCtoNamibia` | `VIS-7` |
| Attribute replaced | `HealpixMapReader.fits_map` → `header`, `primary_header`; `getMapHDUId` now needs the opened HDU list | `MAP-4` |
| Return value | `ObservationStartperObs`: one `SameNight` flag per observatory that takes part | `VIS-4` |
| Return value | `NextObservationWindow`, `NextObservationWindowGrey`: `False` when no window opens within 24 hours | `VIS-3` |
| Argument ignored | `GetEarthOccultedPix`: `time`, `satelliteLocation` | `SPACE-2` |
| Argument added | `GetSunOccultedPix`, `GetMoonOccultedPix`: `satellitePosition` | `SPACE-2` |
| Argument added | `Tools.is_in_saa_opt`, `SAA_Times`: `igrfcoeffs`; `load_igrf_coeffs`: `year` | `SPACE-3` |
| Return value | `load_igrf_coeffs`: by default the coefficients of the last epoch of the file, not those of 1900 | `SPACE-3` |
| Argument added | `SubtractPointings2D`: `nside`, `HRnside`; `PlotAccRegionTimeRadec`: `is_nested` | `SCHED-3` |
| Argument added | `GetObservationPeriod`: `ephemeris`, `msourcealtazs`; `PGGPGalinFOV`: `catVec` | `RANK-6`, `RANK-7` |
| Argument added | `ObservationParameters.__init__`: `base`, `stationsurl`, `nside` | `CFG-1` |
| Added | `MapReader.clearCache`, `SimpleHealpixMap.pix2ang`, `SimpleHealpixMap.ang2pix`, `Observer.search_step_days` | `MAP-4`, `MAP-8`, `VIS-6` |
| Meta data | `meta["sum_dP_dV"]` on the galaxy table returned by `PGalinFoV` and `PGalinFoV_NObs` | `GAL-3` |
| Exceptions | `ValueError` for a missing `strategy`, `FileNotFoundError` for a missing configuration file, `OSError` for a failed download | `CFG-1`, `MAP-2` |

## 4. Entries by area

Format of an entry: what the code did at `b8304b0` (**Finding**), how serious it is and whether results change (**Assessment**), what was done (**Fix**), how it was checked (**Checked**), then files and commits.
The commit messages hold the full measurements.

### 4.1 Safety net

#### NET-1 Reference schedules and benchmark

- **Finding.** No test compared a complete schedule with a known result. The two end-to-end tests assert nothing and need the network. The grid and space schedulers, the space ranking, the veto windows and the locprob reader had no test.
- **Assessment.** Prerequisite for everything else: without it no change could be shown to keep the schedules. Adds tests only.
- **Fix.** `tests/synthetic_cases.py` builds all inputs from fixed seeds: an elongated 2D/3D sky map, a galaxy catalogue in the GLADE+ HDF5 layout, configurations for ground, grid and space observatories, a TLE file for a Swift-like orbit. `tests/test_SchedulerRegression.py` runs twelve cases and compares the pointings with `tests/data/reference_schedules.json`. `benchmarks/bench_schedulers.py` times the same cases on larger inputs and can profile one case.
- **Checked.** The reference file was recorded with the unmodified code.
- **Commit.** `c083549`

### 4.2 Scheduler loops: speed, results identical

#### PERF-1 Observed pixels as a mask, FoV sums kept between time steps

- **Finding.** The pixels covered by earlier pointings were kept in Python lists and searched pixel by pixel (`x not in list`), or converted to an array for every candidate (`np.isin(disc, list)` in `GetBestGridPos2D`). `ComputeProbability2D` summed the high-resolution map over the FoV of every visible candidate at every time step.
- **Assessment.** Performance, quadratic in the number of pointings: 23 of 24 s in a 30-pointing grid tiling. Results unchanged.
- **Fix.** New internal module `_fast.py`. `CoveredPixels` is a boolean mask that offers what the code used of the list, so public functions accept either. `FoVSumCache` keeps the sum of each candidate and resets only the candidates near a new pointing.
- **Checked.** `tests/test_FastHelpers.py` compares `ComputeProbability2D` with lists and with masks over a sequence of pointings for bit-identical probabilities. Reference schedules unchanged. Benchmark, medium scale†: `grid_2d` 20.0 → 0.5 s, `space_2d` 22.9 → 3.8 s.
- **Files.** `_fast.py`, `MaskingTools.py`, `PointingTools.py`, `TilingDetermination.py`
- **Commit.** `c43f72e`

#### PERF-2 Galaxy sums in the FoV without rebuilding the catalogue

- **Finding.** `ModifyCatalogue` (integrated strategy) called `ComputePGalinFOV` for each of the first 100 galaxies at every time step. Each call built a `SkyCoord` of the whole catalogue, computed the separation twice and copied the table. `GetBestGridPos3D` did the same per candidate position.
- **Assessment.** Performance: 14 of 20 s in a 24-pointing schedule. Results unchanged.
- **Fix.** Coordinates are built once. `_fast.sums_in_circles` selects the galaxies near each centre with a dot product and computes the separation for those only, with the formula and operation order of astropy. `GetBestGridPos3D` keeps a mask instead of a new table per position.
- **Checked.** Tests compare with `ComputePGalinFOV` and with astropy to the last bit. Benchmark, medium scale†: `3d_integrated_greytime` 11.1 → 1.5 s, `3d_nobs_integrated` 15.9 → 2.4 s.
- **Files.** `MaskingTools.py`, `PointingTools.py`
- **Commit.** `bfd7922`

#### PERF-3 Horizontal coordinates only next to the visibility cuts

- **Finding.** `ZenithAngleCut` transformed every pixel of the reduced map from ICRS to AltAz with astropy at every time step, and `ComputeProbability2D` did the same for the candidates. Only the comparison with a cut is used.
- **Assessment.** Performance: 1.3 s per time step at NSIDE 512. Results unchanged (see `DEV-1`). **This commit introduced a failure that `SCHED-6` fixes**: from `713f994` to the parent of `7fdc9d6`, a 2D schedule for observatories with different `reducedNside` raises `MaskError`. Relevant when bisecting.
- **Fix.** `_fast.horizon_coordinates` takes the altitude as the angle to the ICRS direction of the zenith, and the Moon distance likewise: one small astropy transformation per time step. This differs from astropy by at most 42 arcsec (difference of aberration). Positions within 0.05° of a cut are then transformed with astropy, so the selection is exactly the one astropy makes.
- **Checked.** `tests/test_HorizonCoordinates.py` compares the masks with the previous implementation, dark and grey time, both pixel orderings. Per time step†: NSIDE 256 dark 318 → 86 ms, NSIDE 512 dark 1.27 s → 69 ms.
- **Files.** `_fast.py`, `MaskingTools.py`, `PointingTools.py`
- **Commit.** `713f994`

#### PERF-4 Matching of grid positions and occulted pixels

- **Finding.** The space schedulers built a k-d tree of all occulted pixels at every time step (`FindMatchingCoords`), computed an astropy separation between every visible pixel and all grid positions (`PGalinFoV_Space_NObs`), and tested pixels one by one (`FindMatchingPixList`). `PGWinFoV_NObs` parsed the TLE file at every iteration and `GetSatelliteTime` built a skyfield timescale per call.
- **Assessment.** Performance. Results unchanged. One behaviour change on an input that used to fail: an empty list of occulted pixels keeps every position instead of raising.
- **Fix.** A lookup of the pixel a position falls in replaces the tree; `_fast.pairs_closer_than` replaces the full separation matrix; orbital elements and timescale are read once.
- **Checked.** `tests/test_SpaceMatching.py` compares each helper with the implementation it replaces. Benchmark, medium scale†: `space_3d` 7.6 → 2.5 s.
- **Files.** `_fast.py`, `MaskingTools.py`, `PointingTools.py`, `TilingDetermination.py`
- **Commit.** `c045f25`

### 4.3 Scheduler loops: correctness

#### SCHED-1 `useGreytime` of the wrong observatory

- **Finding.** `PGWinFoV_NObs` and `PGalinFoV_NObs` loop over the observatories sorted by start time, without those that cannot observe. The end-of-night test read `obsparameters[j].useGreytime` with the index of the sorted list.
- **Assessment.** Wrong result whenever the order changes or an observatory is left out: an observatory without grey time could be kept on with the Moon up, or one with grey time be stopped early. Certain.
- **Fix.** The flag of the observatory being scheduled is used.
- **Checked.** `tests/test_NObsSchedulers.py` lists the later observatory first and checks which window test is applied to which observatory.
- **Files.** `TilingDetermination.py`
- **Commit.** `aeb7a63`

#### SCHED-2 `countPrevious` ignored by `PGalinFoV_NObs`

- **Finding.** `PGalinFoV_NObs` reduced `maxRuns` by the number of pointings in the pointing file also with `countPrevious = False`, and counted pointings outside the region.
- **Assessment.** Wrong result, inconsistent with the three other schedulers. Certain.
- **Fix.** The unconditional subtraction is removed.
- **Checked.** `tests/test_NObsSchedulers.py`: two previous pointings and `maxRuns = 3`, with and without `countPrevious`, both multi-observatory schedulers.
- **Files.** `TilingDetermination.py`
- **Commit.** `20b02b5`

#### SCHED-3 Grid and space schedulers on edge cases of their inputs

- **Finding.** (a) With `reducedNside = False` the working NSIDE comes from `GetBestNSIDE`, but the region pixels and the subtraction of previous pointings used `obspar.reducedNside`, which fails in healpy. (b) The time step `int(duration / maxRuns)` is 0 when `maxRuns > duration`: the loops never ended. (c) `PlotAccRegionTimeRadec` read pixels as RING whatever the map; the clustering plot of `Ranking_Space` was centred on a fixed position left from one event. (d) `PlotAccRegion` failed when no position could be observed. (e) Five `print()` calls dumped the probability map to stdout.
- **Assessment.** (a), (b), (d) break the run; (c) gives wrong plots. Certain.
- **Fix.** `SubtractPointings2D` takes the NSIDE of its maps as optional arguments; the schedulers return the NSIDE of the pixels they report. The time step is at least one minute.
- **Checked.** `tests/test_SpaceAndGridSchedulers.py`: grid tiling with previous pointings and an optimised NSIDE; a complete space schedule with plots and ranking.
- **Files.** `TilingDetermination.py`, `PointingTools.py`, `PointingPlotting.py`, `RankingObservationTimes.py`, `ObservationScheduler.py`
- **Commit.** `226a39c`

#### SCHED-4 Global random generator reseeded

- **Finding.** Every scheduler started with `random.seed()`, although nothing in tilepy draws from `random`.
- **Assessment.** Side effect on the caller: an application that seeds the global generator for reproducibility lost that after any call into tilepy. Results of tilepy unchanged.
- **Fix.** The calls are removed.
- **Files.** `TilingDetermination.py`
- **Commit.** `4ca9c93`

#### SCHED-5 Grid positions that are not kept covered their pixels

- **Finding.** `GetBestGridPos2D` keeps the candidates that add more than `minProbcut` to what the kept positions cover. It marked the pixels of *every* candidate as covered. The neighbours of a kept position each add a thin crescent below the cut, so they removed the map ring by ring and hardly any other position was kept. `GetBestGridPos3D` already removes only the galaxies of kept positions.
- **Assessment.** Wrong result for the 2D grid and space schedulers. This was not among the changes agreed beforehand; the commit touches nothing else and can be dropped on its own. Confidence in the diagnosis: high; whether the old behaviour was relied upon is for the maintainers to say.
- **Fix.** Only kept positions mark their pixels.
- **Checked.** `tests/test_GridPositions.py` (4 of 5 tests fail on the old code), including: after the change no candidate is left that would still add more than the cut. Reference cases `grid_2d` and `space_2d` keep 30 pointings, 8 of them at other positions.

  | FoV radius | `minProbcut` | Positions kept | Probability covered |
  |---|---|---|---|
  | 1.5° | 0.001 | 200 → 200 | 0.627 → 0.627 |
  | 1.5° | 0.005 | 25 → 125 | 0.236 → 0.816 |
  | 1.5° | 0.020 | 1 → 13 | 0.031 → 0.292 |
  | 3.0° | 0.005 | 36 → 119 | 0.477 → 0.926 |
  | 3.0° | 0.020 | 2 → 32 | 0.139 → 0.791 |

  Gaussian region of 6°, positions on NSIDE 64, `maxRuns = 200`. See `DEV-6` for two configurations in which the covered probability goes slightly down, and `OPEN-7` for what was not changed.
- **Files.** `MaskingTools.py`
- **Commit.** `434fcdb`

#### SCHED-6 One pixel grid for all observatories of a 2D schedule

- **Finding.** `PGWinFoV_NObs` reads the maps, the candidates and the observed pixels once, at the resolutions of the first observatory. `ZenithAngleCut` and `ComputeProbability2D` took `reducedNside` and `HRnside` from the configuration of the observatory being scheduled. With different values (128 for HESS and 256 for LST in the examples), the visibility mask of one grid was applied to the map of the other, and pixel numbers of two grids were compared.
- **Assessment.** Wrong result at `b8304b0`: numpy cut the mask to the length of the map, so pixels were masked by the visibility of other directions. Since `PERF-3` a crash. Found by the end-to-end run, not by the synthetic tests, whose observatories shared one resolution. The notebook test of CI, which runs HESS with LST, shows it too: it fails with this error on the eleven pushes from `ad7be9b` to `9d0cfd5` and passes from `7fdc9d6`.
- **Fix.** Both functions take the resolutions from the maps they are given. The resolutions of the other configurations are not used in a multi-observatory schedule; the 3D scheduler already worked this way.
- **Checked.** `tests/test_MultiObservatoryResolution.py`: a schedule for two observatories is the same whether the second configuration has the resolutions of the first or others. HESS + LST, example configurations, S240422ed, night of 2024-04-08:

  | | HESS + LST pointings | Total PGW | First LST pointing |
  |---|---|---|---|
  | `b8304b0` | 10 + 4 | 0.693 | 21:54:49 |
  | `7fdc9d6` | 9 + 6 | 0.738 | 20:54:49 |
  | End of the branch | 9 + 6 | 0.738 | 20:54:50 |

  LST can observe from 20:54; the wrong mask kept it waiting an hour. The second of difference in the last row comes with `504e626` (`VIS-3`). The commit message gives another split between the two observatories, see `DEV-6`.
- **Files.** `MaskingTools.py`, `PointingTools.py`, `TilingDetermination.py`
- **Commit.** `7fdc9d6`

#### SCHED-7 2D schedule when no observatory can observe

- **Finding.** `PGWinFoV_NObs` logged the name of the first observatory that can observe and raised `IndexError` when there is none, for example a single site without night in the next 24 hours. `PGalinFoV_NObs` returns an empty schedule.
- **Assessment.** Crash on a legitimate input. Certain.
- **Fix.** The names of all of them are logged; the empty schedule is returned.
- **Checked.** `tests/test_NObsSchedulers.py`: a site with the midnight Sun, 2D and 3D.
- **Files.** `TilingDetermination.py`
- **Commit.** `227018a`

#### SCHED-8 Round-1 fallback missing in one of the four 3D loops

- **Finding.** When a second round is due but has no galaxy left, three of the four 3D loops observe the round-1 galaxy instead. `PGalinFoV_NObs` with the integrated strategy had the test for it and the comment "fall back to round 1", but not the branch: the time slot stayed unused.
- **Assessment.** Wrong result with `secondRound = True` only. Certain: the comment states the intent and the three other copies implement it.
- **Fix.** The branch of the other loops is added.
- **Checked.** `tests/test_PGalinFoV.py` now checks the complete second-round schedule of the four loops (rounds 1, 2, 2, 1); the loop in question stopped after the third pointing.
- **Files.** `TilingDetermination.py`
- **Commit.** `fb4476d`

#### SCHED-9 The time step of the 3D schedulers in one place (issue #162)

- **Finding.** `PGalinFoV` and `PGalinFoV_NObs` each had the time step twice, once per strategy: eight copies of the galaxy selection and twelve of the code that records a pointing. They had drifted apart (`SCHED-8`, different log texts, different types of the time column).
- **Assessment.** Maintenance. The largest diff of the branch in one function, so it is the last commit and can be dropped on its own. Schedules unchanged.
- **Fix.** `_GalaxySchedule.observe` does the time step for the four loops. `TilingDetermination.py` is 692 lines shorter.
- **Checked.** Reference schedules and the second-round schedules of `SCHED-8` unchanged. The tables written by the command line for two LVK maps (one observatory; HESS with LST) are identical byte for byte before and after this commit.
- **What differs.** The log messages of the four copies are now the same and give the cut that is applied. `PGalinFoV` reports progress also for a time step without galaxy. A round-1 pointing made as fallback is plotted with the minimum zenith angle of the round-1 galaxies (only plots made with `doPlot`).
- **Kept as it was.** The type of the time column, see `OPEN-16`.
- **Files.** `TilingDetermination.py`
- **Commit.** `b5450ef`

### 4.4 Visibility and time windows

#### VIS-1 Moon distance limits in grey time

- **Finding.** With `useGreytime` the schedulers restricted the pointing directions in three ways, none of them the one the configuration describes. `ZenithAngleCut` *replaced* the zenith mask by the Moon-distance mask, so probability below the horizon counted as observable when it was far from the Moon. `ComputeProbability2D` used `90 - maxZenith` as the smallest distance to the Moon instead of `minMoonSourceSeparation`. `maxMoonSourceSeparation` was used by none. `FulfillsRequirementGreyObservations` (3D) removed the galaxies around the Moon also after moonset.
- **Assessment.** Wrong result in grey time. Approved beforehand. The definition chosen is the one `VisibilityWindow` already uses to rank the pointings.
- **Fix.** One definition for all: a direction has to be above the zenith cut and, while the Moon is above `moonDown`, between `minMoonSourceSeparation` and `maxMoonSourceSeparation` from it. A configuration without `maxMoonSourceSeparation` means no upper limit (the fallback was 0, which leaves no direction).
- **Checked.** `tests/test_GreyTimeMasks.py`. Reference schedules (limits 30° and 145°) unchanged. Synthetic grey-time schedules, first-quarter Moon 45° to 75° from the region and setting during the night, covered probability before → after:

  | Limits | 2D (PGW) | 3D (Pgal) |
  |---|---|---|
  | min 30°, max 145° | 0.660 → 0.660 | 0.716 → 0.716 |
  | min 55° | 0.660 → 0.656 | 0.618 → 0.711 |
  | min 65° | 0.660 → 0.584 | 0.248 → 0.639 |
  | max 60° | 0.660 → 0.636 | 0.716 → 0.601 |
  | max 50° | 0.660 → 0.540 | 0.716 → 0.519 |

- **Files.** `MaskingTools.py`, `PointingTools.py`, `_fast.py`, `CampaignDefinition.py`
- **Commit.** `2d6ef75`

#### VIS-2 Sun altitude sampled per night

- **Finding.** `Tools.IsDarkness` and `Tools.IsGreyness` asked astropy for the altitude of the Sun at every call, about 10 ms each. `CheckWindow` makes two such calls per iteration of the multi-observatory schedulers; the minute stepping of `TrustingDarknessSun` made one per minute plus two ephem sunrise searches.
- **Assessment.** Performance. Return values unchanged.
- **Fix.** `Tools._SunIsUp` samples the altitude every ten minutes in blocks of six hours per site. A time is passed to astropy only when the samples cannot decide: within 0.1° of `sunDown` where the altitude is smooth, within 1.5° near the zenith and the nadir.
- **Checked.** `tests/test_WindowsDarkness.py` pins `CheckWindow` and `CheckWindowGrey` on a grid of 36 hours for four sites and the second at which the conditions change; the values were produced by the previous code. La Palma†: `CheckWindow` every 15 min until dawn 400–440 ms → 32–39 ms; `TrustingDarknessSun` over 22 hours 15–16 s → 0.17–0.20 s.
- **Files.** `PointingTools.py`
- **Commit.** `b718ae0`

#### VIS-3 Start of each observatory of a campaign

- **Finding.** `NextWindowTools.NextObservationWindow` dropped observatories that have a night ahead. It decided whether it is daytime by comparing UTC hours of the request, the next sunset and the previous sunrise, which fails where daytime spans UTC midnight. With the Moon up it tested the darkness at the moonset of ephem, where the Moon is still 0.0002° above `moonDown`. At a site without night it raised `ephem.AlwaysUpError`, which stopped the scheduling for all observatories. The grey-time version never returned "no window".
- **Assessment.** Wrong result: sites in the Americas and the Pacific were dropped from campaigns, and any site with the Moon up at the requested time. Certain.
- **Fix.** Both functions return the first time within 24 hours at which `Tools.CheckWindow` (or `CheckWindowGrey`) holds, which is the test the schedulers apply to the following runs. It is found by a search in steps of one minute and a bisection to the second; `False` is returned if there is none. `ObservationStartperObs` is simplified accordingly.
- **Checked.** `tests/test_WindowsNextObservation.py`. Requested time → start:

  | Site and request (UTC) | Before | After |
  |---|---|---|
  | Baja California, 2024-07-06 02:30 (afternoon) | dropped | 04:26:21 |
  | Baja California, 2024-06-16 02:30, Moon up at dusk | dropped | 08:52:58 |
  | La Palma, 2024-06-16 00:00, Moon up | dropped | 02:15:30 |
  | Latitude 69.65°, 2024-06-21 | `AlwaysUpError` | left out |
  | La Palma, 2024-07-05 18:00 | 21:46:26 | 21:45:27 |
  | La Palma, 2024-07-06 04:38, 6 minutes of night left | next evening, 21:46:10 | next evening, 21:45:11 |

  The second commit fixes a regression of the first one, found by comparing with the base: for the last row the first commit scheduled a single run at 04:38. Reference schedules unchanged: both sites of the multi-observatory cases are dark at the requested time.
- **Not done.** The plan was to reuse the skyfield windows of `Observer`. They follow another grey-time rule than `Tools` (`OPEN-3`), so the search uses the `Tools` conditions.
- **Files.** `PointingTools.py`, `TilingDetermination.py`
- **Commits.** `504e626`, `73e2d8a`

#### VIS-4 `SameNight` flags of the wrong observatory

- **Finding.** `ObservationStartperObs` returned the `SameNight` flags in the order of the input list, next to the list of observatories that take part, sorted by start time. The schedulers read the flags with the index of the second list. With `[POLAR, SITE-A]`, where POLAR has no night, SITE-A got the flag of POLAR and was never scheduled; the loop ran idle until its iteration limit.
- **Assessment.** Wrong result (empty schedule) as soon as one observatory is left out. Certain.
- **Fix.** One flag per observatory that takes part.
- **Checked.** `tests/test_WindowsNextObservation.py`, both orders, 2D and 3D.
- **Files.** `TilingDetermination.py`
- **Commit.** `aa405d6`

#### VIS-5 Excluded time windows

- **Finding.** `Observer.veto_time_interval` sampled every observation window once per second, masked the samples inside the excluded windows and rebuilt the intervals from the gaps, with one astropy object per sample.
- **Assessment.** Performance: 4.4 s for one night with one excluded window. Results agree within one second; the bounds are now exact.
- **Fix.** The excluded windows are sorted and subtracted from the bounds of each interval. Input handling: `GetExcludedTimeWindows` reads files with spaces after the comma (these made the veto fail), returns an empty list for a file without window, names file and line of a bad line, and ignores with a warning a window that ends before its start. `compute_interval_intersection` no longer returns a zero-length interval for two intervals that share a bound.
- **Checked.** `tests/test_ObserverIntervals.py` compares with the output of the sampling for windows inside an interval, over its start, over its end, covering it and overlapping each other. Timings†: `veto_time_interval` 4.4 s → 0.25 ms; `get_time_window` for three nights 15.1 s → 52 ms.
- **Files.** `PointingTools.py`
- **Commit.** `c50ee1c`

#### VIS-6 Nights and Moon intervals shorter than six hours

- **Finding.** `Observer` searches risings and settings with skyfield, which samples the altitude every 6 hours by default and misses a rising and a setting that both fall between two samples. The windows then depended on the start time.
- **Assessment.** Wrong result for the single-observatory schedulers. At 43.9° N on 2025-06-24 (night 21:48–01:31) a start at 15:00 or 21:00 scheduled the first run 24 hours late. In grey time at 23.3° S with a limit of 65°, 42 runs covered a night of which 3.7 hours had the Moon above the limit, instead of 27. Certain.
- **Fix.** The altitude is sampled every 10 minutes (`Observer.search_step_days`). `get_sun_constraint_time_interval` no longer raises `IndexError` when the range holds fewer nights than requested.
- **Checked.** `tests/test_ObserverNights.py` compares the intervals with altitudes sampled every minute (12 of 19 tests fail on the old code). The search is not slower†: 44–46 ms for one night, 57–68 ms before.
- **Files.** `PointingTools.py`
- **Commit.** `d64e10c`

#### VIS-7 Helpers that nothing calls

- **Finding.** `Observer.get_excluded_constraint_time_interval` was defined without `self`. `NextWindowTools.CheckWindowCreateArray` mixed seconds and minutes. `Tools.UTCtoNamibia` added two hours to a time. `NextWindowTools.EndObservationWindow` returned a time before the start (La Palma, 2024-07-06 00:00 → 2024-07-05 20:19:42).
- **Assessment.** Dead code, two of the four wrong. No caller in the package, scripts, tests, documentation or examples.
- **Fix.** Removed. Left in place, see `OPEN-18`.
- **Files.** `PointingTools.py`
- **Commits.** `1d4fd79`, `ef156d2`

### 4.5 Space observatories

#### SPACE-1 Avoidance radii passed as tuples

- **Finding.** `OccultationCut` built `sun_sep` and `moon_sep` with a trailing comma, as one-element tuples, so `healpy.query_disc` got a one-element array as radius.
- **Assessment.** Breaks both space schedulers on NumPy ≥ 2.4, which refuses the implicit conversion to a scalar. Certain.
- **Fix.** Scalars.
- **Checked.** `tests/test_OccultationCut.py` runs `OccultationCut` with `DeprecationWarning` as error.
- **Files.** `MaskingTools.py`
- **Commit.** `2e1e51d`

#### SPACE-2 Earth, Sun and Moon discs in the wrong directions

- **Finding.** The three discs that `OccultationCut` removes from the sky of a satellite were not where the bodies are. Earth: the direction of the centre of the Earth, a right ascension and a declination, was taken for an azimuth and an altitude and transformed again; the disc was 70° to 110° from the nadir. Sun and Moon: geocentric positions with a distance were transformed to the ICRS, which gives the directions seen from the barycentre of the solar system; the Sun disc was 50° to 130° from the Sun.
- **Assessment.** Wrong result for every space schedule. New finding, not in the plan. Confidence high: the tests use geometry known without an ephemeris.
- **Fix.** Directions are taken from the geocentric vectors, for the Sun and the Moon minus the position of the satellite (the parallax of the Moon is up to 1° in low Earth orbit). `GetSunOccultedPix` and `GetMoonOccultedPix` get an optional `satellitePosition`; the `time` and `satelliteLocation` arguments of `GetEarthOccultedPix` are kept but no longer used.
- **Checked.** `tests/test_OccultationCut.py`: the nadir of the sub-satellite point, the Sun at a solstice and an equinox, the Moon during a solar and a lunar eclipse. The two synthetic space cases now return the 30 grid positions instead of 5 and 7; their start time was moved by 23 minutes to a window in which the region is not behind the Earth.
- **Files.** `MaskingTools.py`
- **Commit.** `9633e9c`

#### SPACE-3 IGRF coefficients of 1900

- **Finding.** `load_igrf_coeffs` returned the first column of the coefficient file, the field of 1900, for any observation. `is_in_saa_opt` read `igrf13coeffs.txt` whatever `igrfcoeffs` was set to, and parsed the file at every time step.
- **Assessment.** Wrong result: the dipole has weakened by 7% since 1900. Approved beforehand.
- **Fix.** New internal module `_igrf.py`: reads the file once, interpolates between epochs, applies the secular variation after the last one, and warns once beyond the five years a model is meant for. The space schedulers pass `obspar.igrfcoeffs`.
- **Checked.** `tests/test_Geomagnetism.py`. Reference schedules: pointings unchanged, SAA flags of the two space cases 4 → 11 of 31 time steps.
- **Files.** `_igrf.py`, `PointingTools.py`, `MaskingTools.py`, `TilingDetermination.py`
- **Commit.** `0e63083`

#### SPACE-4 South Atlantic Anomaly from a dipole field

- **Finding.** `is_in_saa_opt` compared `SAAThreshold` with the first degree of the IGRF, a dipole at the centre of the Earth. Such a field is weakest all along the geomagnetic equator; the anomaly exists because the real field is not that dipole. The flag was set in a band around the Earth, or never.
- **Assessment.** Wrong result: the test could not mark the anomaly. Goes beyond the approved change (date of the coefficients), because fixing the date alone would have flagged a third of every orbit. **`SAAThreshold` has to be chosen again**, see `OPEN-1`.
- **Fix.** `_igrf.field_strength` evaluates all 13 degrees (Schmidt semi-normalised Legendre functions by recurrence, geodetic position converted to geocentric). `get_dipole_field` is kept. The README describes the threshold and the grey-time limits as they now work.
- **Checked.** Agreement with an independent implementation (`ppigrf` 2.2.0) to better than 0.001 nT on 612 points at 0 and 500 km for 2012 and 2015; six of these values are in `tests/test_Geomagnetism.py`. Swift-like orbit (20.6° inclination, 470 km), three days in June 2024, share of the time below the threshold:

  | Threshold (nT) | 20000 | 21000 | 22000 | 23000 | 24000 | 25000 |
  |---|---|---|---|---|---|---|
  | Dipole, 1900 (was) | 0 | 0 | 0 | 0 | 0 | 0 |
  | Dipole, June 2024 | 0 | 0 | 0 | 0 | 0.03 | 0.35 |
  | Complete field, June 2024 | 0.05 | 0.08 | 0.11 | 0.15 | 0.20 | 0.26 |

  Below 21000 nT the satellite is between 88° W and 23° W, south of 2° S.
- **Files.** `_igrf.py`, `PointingTools.py`, `README.md`
- **Commits.** `f359686`, `cdfff4a`

### 4.6 Galaxies

#### GAL-1 Galaxy weight proportional to the size of the pixel

- **Finding.** `SkyMap.computeGalaxyProbability` multiplied the probability density at the position of a galaxy by the area of the map pixel it falls in. On a fixed-resolution map that is a constant. A multi-order map has large pixels where the density is low, so the product no longer says where the event is likely to be: galaxies far from the maximum got weights too large by powers of 4. The same localisation gave a different ranking of the galaxies depending on its pixelisation.
- **Assessment.** Wrong result for every 3D schedule on a multi-order map, which is what LVK distributes. Approved beforehand. The most consequential change of the branch.
- **Fix.** The density is multiplied by one solid angle for all galaxies, the area of the smallest pixel of the map. A fixed-resolution map gives the same values as before, bit for bit; a multi-order map gives the values of its rasterisation at its finest resolution.
- **Checked.** `tests/test_GalaxyProbability.py`: a multi-order map and its flat rasterisation rank the galaxies identically. On S230627c, S240422ed and S250206dm with 200 000 evenly spread galaxies, the share of the summed weight inside the 90% credible region goes from 0.50, 0.43, 0.49 to 0.90, 0.89, 0.90. The one comparison of `dp_dV` with an absolute number (`dp_dV < 2 * minProbcut` before the second round of the targeted strategy) behaves as before, since the best galaxies lie in the smallest pixels and keep their scale. Effect on a schedule: [section 7](#7-measurements).
- **Files.** `MapManagement/SkyMap.py`
- **Commit.** `6bcfe05`

#### GAL-2 Reading and filtering the catalogue

- **Finding.** `LoadGalaxies` read the whole table, 41 columns in the converted GLADE+ file, to keep five. `FilterGalaxies` took the largest `dp_dV` with the builtin `max`, element by element; with a NaN in the first row it returned NaN and every galaxy was dropped.
- **Assessment.** Performance and memory; one wrong result on a rare input.
- **Fix.** The table is read in blocks of 100 000 rows, keeping only the columns used. `np.nanmax` replaces `max`.
- **Checked.** `tests/test_GalaxyCatalogue.py`. On a table of 3 million rows and 26 columns (564 MB)†: 0.39 s and 650 MB → 0.28 s and 134 MB, same content; the maximum 0.76 s → 0.002 s. Not measured on the real GLADE+ file, which has wider rows.
- **Files.** `PointingTools.py`
- **Commit.** `613f09f`

#### GAL-3 Normalisation of Pgal handed to the ranking

- **Finding.** After `RANK-4`, `RankingTimes` read the catalogue file a second time and computed the probability of every galaxy again, to get one number: the sum over the whole catalogue.
- **Assessment.** Performance. Results unchanged.
- **Fix.** `PGalinFoV` and `PGalinFoV_NObs` keep the sum in the meta data of the galaxy table they return (`meta["sum_dP_dV"]`). A table without it is handled as before.
- **Checked.** `tests/test_RankingTimes3D.py`: the ranking of a schedule does not read the catalogue file, and gives the same result without the meta data.
- **Files.** `TilingDetermination.py`, `RankingObservationTimes.py`
- **Commit.** `20721aa`

### 4.7 Sky-map reading

#### MAP-1 Event names

- **Finding.** `HealpixMapReader.getSourceName` only returned the `OBJECT` keyword. The reader it replaced also named IceCube maps `<RUNID>_<EVENTID>`, LVK maps from GraceDB after the superevent of the URL, and Fermi-GBM maps `bn<yymmddfff>`. The Gaussian and locprob readers gave the name `None` when the user gave none.
- **Assessment.** Regression of an earlier refactoring. The event name is the output directory, so runs were written to another place: `G511905` instead of `S240915b`, all IceCube maps to `undefined`, Gaussian runs to `None`.
- **Fix.** The three cases are back; the GraceDB one is recognised from the parsed URL. A Fermi-GBM map without `OBJECT` falls back to the primary header, then to the file name.
- **Checked.** `tests/test_MapReaderNaming.py`
- **Files.** `MapManagement/MapReader.py`
- **Commit.** `72986ca`

#### MAP-2 Failed download

- **Finding.** `MapReader.downloadMap` waited after every failed attempt, the last one included: a URL that answers 404 cost 20 s. When all attempts failed it returned the file name anyway, and the reader reported "Map file not found" without the URL nor the reason. The map was written directly to its final name, so an interrupted download left a truncated file.
- **Assessment.** Misleading error and wasted time; a truncated file could be used by a later run.
- **Fix.** Waits only between attempts; raises `OSError` with the URL, the number of attempts and the reason. The download goes to a `.part` file that is renamed once complete.
- **Checked.** `tests/test_MapReaderDownload.py`
- **Files.** `MapManagement/MapReader.py`
- **Commit.** `eeb14d3`

#### MAP-3 Conversion of locprob images

- **Finding.** `LocProbMapReader._convert_locprob_to_healpix` called `wcs.pixel_to_world` once per pixel of the image.
- **Assessment.** Performance: minutes for a Fermi-GBM image. Result unchanged. See `OPEN-4` for a question about the content of these images.
- **Fix.** One call for all pixels with some probability, accumulated with `np.bincount` in the order of the loop.
- **Checked.** `tests/test_MapReaderLocProb.py` compares with the pixel-by-pixel conversion on an image that spans RA = 0 and has NaN, negative and zero pixels. On `glg_locprob_all_bn240612503_v00.fit`†: 158.7 s → 0.08 s, bit-identical map.
- **Files.** `MapManagement/MapReader.py`
- **Commit.** `bbc2e85`

#### MAP-4 Sky-map table read four times, file never closed

- **Finding.** `HealpixMapReader.getMap` opened the file and read one column per map: four passes for a 3D map, each decompressing a gzipped file entirely. The HDU list opened by the constructor was never closed.
- **Assessment.** Performance and a resource leak. Maps unchanged. **API change**: the `fits_map` attribute is replaced by `header` and `primary_header`; `getMapHDUId` takes the opened HDU list.
- **Fix.** The columns are read in one pass and kept until `clearCache()`, which `SkyMap` calls once it holds its maps.
- **Checked.** `tests/test_MapReaderHealpix.py`. Flat NSIDE 2048 map of S240915b†: reader and 3D `SkyMap` 22.2 s → 8.5 s, peak memory 4.2 → 3.5 GB; bit-identical for this file, for the multi-order map of the same event and for a Fermi-GBM map.
- **Files.** `MapManagement/MapReader.py`, `MapManagement/SkyMap.py`
- **Commit.** `4e2ccb6`

#### MAP-5 Rasterisation of single-resolution maps

- **Finding.** `SkyMap.getMap` sent every single-resolution map to `mhealpy.rasterize`, a Python loop over the pixels for such maps. The shortcut for RING maps used `healpy.ud_grade` whatever the map, so a histogram-like RING map requested at a higher resolution had its content copied to the children instead of shared between them.
- **Assessment.** Performance; one wrong result on a rare input.
- **Fix.** Density maps are resampled with numpy in both orderings, adding the children one after the other as mhealpy does, so the result is the same to the last bit. Single-precision maps take this path only when no pixels are merged. Histogram-like and multi-order maps are left to mhealpy and ligo.skymap.
- **Checked.** `tests/test_SkyMapRasterization.py`: bit-identical to mhealpy for 1242 combinations of ordering, resolutions, precision, byte order and special values. Timings†: NESTED 2048 → 512 6.5 s → 0.19 s; RING 1024 → 128 53.7 s → 0.33 s.
- **Files.** `MapManagement/SkyMap.py`
- **Commit.** `62c560c`

#### MAP-6 `MapReaderLegacy`

- **Finding.** The reader that `GaussianMapReader`, `LocProbMapReader` and `HealpixMapReader` replaced was still in the module: 444 lines that nothing creates, imports or exports.
- **Assessment.** Dead code. What it did better than the new readers was ported first (`MAP-1`, `MAP-3`).
- **Fix.** Removed, with `validate_source_params` and the `traceback` import, which only it used.
- **Files.** `MapManagement/MapReader.py`
- **Commit.** `e1a6133`

#### MAP-7 Maps with unusual columns or missing values

- **Finding.** `HealpixMapReader` stopped on valid files: a single column of another name (`TEMPERATURE`, `I_STOKES`), the unit `unknown`. A `PROBDENSITY` column without unit was taken for a probability per pixel and divided by the pixel area. One pixel without a finite probability made the cumulative probability NaN everywhere: `getPixIdArea` gave no pixel.
- **Assessment.** Breaks on valid inputs; two wrong results. Files that were read before give the same maps.
- **Fix.** The only column of a table is the probability. `unknown` means no unit. `PROBDENSITY` without unit is per steradian. Pixels without finite probability count as zero, with a warning; the distance layers keep their infinite values, which is how ligo.skymap marks pixels without distance.
- **Checked.** `tests/test_MapReaderHealpix.py`; snapshots of a multi-order, a flat and a Fermi-GBM map unchanged to the last bit.
- **Files.** `MapManagement/MapReader.py`
- **Commit.** `59ca917`

#### MAP-8 Unusable Gaussian and locprob inputs

- **Finding.** A Gaussian source with undefined `raSource`, `decSource` or `sigmaSource` failed with "float() argument must be a string or a real number". `sigmaSource = 0`, or one much smaller than the pixels, gave a map of NaN without error, as did a locprob image without positive pixel. A locprob file with a single HDU failed with "list index out of range". The maps of these readers lacked `pix2ang` and `ang2pix`, which `SkyMap` calls.
- **Assessment.** Unclear errors and silent NaN maps. Maps from valid inputs unchanged.
- **Fix.** `ValueError` naming the parameter or the pixel size; the primary HDU of a single-HDU file is used; the two methods are added.
- **Checked.** `tests/test_MapReaderGaussian.py`, `tests/test_MapReaderLocProb.py`
- **Files.** `MapManagement/MapReader.py`
- **Commit.** `28b58df`

### 4.8 Ranking and plots

#### RANK-1 Space ranking on pandas 3

- **Finding.** `Ranking_Space` and `Ranking_Space_AI` called `pd.read_csv(..., delim_whitespace=True)`, removed in pandas 3. pandas is not pinned.
- **Assessment.** Breaks with `TypeError` on a current installation. Certain.
- **Fix.** `sep=r"\s+"`.
- **Checked.** `tests/test_RankingSpace.py`
- **Files.** `RankingObservationTimes.py`
- **Commit.** `407d987`

#### RANK-2 One matplotlib line per plotted point

- **Finding.** `hp.projplot(ra, dec, "g.")` cuts the "line" wherever two consecutive points are far apart, so scattered pixels become one `Line2D` per point: 347 000 line objects for the occulted pixels of an NSIDE 128 map.
- **Assessment.** Performance: a space schedule with `doPlot` and `doRank` took 318 s, of which about 300 s in matplotlib. Figures unchanged.
- **Fix.** `hp.projscatter` for the marker-only overlays. The FoV circle of `ComputeProbability2D` was also drawn twice.
- **Checked.** The same run takes 14 s†.
- **Files.** `MaskingTools.py`, `PointingPlotting.py`, `PointingTools.py`
- **Commit.** `1cb97d4`

#### RANK-3 Errors logged for every 2D plot

- **Finding.** `PlotPointings_Pretty` gets an empty list instead of a galaxy table for a 2D schedule and logged two errors on every such run.
- **Assessment.** Noise that looks like a failure.
- **Fix.** The galaxies are drawn only when there are some.
- **Files.** `PointingPlotting.py`
- **Commit.** `9d0cfd5`

#### RANK-4 Pgal of the ranking normalised differently from the schedule

- **Finding.** `RankingTimes` gets the galaxies above `minimumProbCutForCatalogue` and divided by their sum; the scheduler divides by the sum over the whole catalogue. It also recomputed the probability of the galaxies it was given, which with the `mangrove` option replaced the mass-weighted values, in the ranking and in the table of the caller.
- **Assessment.** Wrong result: Pgal in the ranking files larger than in the pointing file, by 1% with the default cut of 0.01 and by a factor 1.8 with a cut of 0.3.
- **Fix.** The sum over the whole catalogue is used (since `GAL-3` taken from the scheduler); galaxies that already have a probability are used as they are.
- **Checked.** `tests/test_RankingTimes3D.py`
- **Files.** `RankingObservationTimes.py`
- **Commit.** `59e5d5e`

#### RANK-5 `VisibilityWindow` failed for a pointing below the zenith cut

- **Finding.** `GetVisibility` raised `IndexError` when a position is below the zenith cut at all pointing times. `VisibilityWindow` calls it for every pointing only to get the altitudes.
- **Assessment.** The ranking stopped although the observation window of that pointing can start later in the night.
- **Fix.** An empty window is returned.
- **Checked.** `tests/test_RankingObservationTimes.py`
- **Files.** `RankingObservationTimes.py`
- **Commit.** `83fcb38`

#### RANK-6 Sun, Moon and frames computed per pointing

- **Finding.** `VisibilityWindow` computed the positions of the Sun and the Moon at the 1000 times per night of the search again for each pointing, and transformed each position once per pointing time: the number of transformations grew with the square of the number of pointings.
- **Assessment.** Performance. Windows unchanged, altitudes bit-identical.
- **Fix.** Sun and Moon are computed once per call and handed to `GetObservationPeriod` through an optional argument; all pointings are transformed together.
- **Checked.** `tests/test_RankingObservationTimes.py`: 20 random pointings in dark time, grey time and grey time over 3 nights. Timings†: 19.4 s → 0.9 s for 20 pointings, 50.5 s → 0.7 s for 60.
- **Files.** `RankingObservationTimes.py`
- **Commit.** `23fb525`

#### RANK-7 Galaxy separations for the whole catalogue per pointing

- **Finding.** `PGGPGalinFOV` built a `SkyCoord` of the whole catalogue for every pointing of `ProbabilitiesinPointings3D`.
- **Assessment.** Performance. Pgw and Pgal bit-identical.
- **Fix.** Unit vectors once; a scalar product selects the galaxies near each pointing.
- **Checked.** `tests/test_RankingProbabilities.py`. For 1 million galaxies†: 2.07 s → 0.20 s.
- **Files.** `RankingObservationTimes.py`
- **Commit.** `0444d9f`

#### RANK-8 One plot call per ranked space pointing

- **Finding.** `Ranking_Space` and `Ranking_Space_AI` drew the pointings with one `hp.projplot` call each, and healpy redraws the figure at every call.
- **Assessment.** Performance. Ranked files unchanged; in the figures 0.13% of the pixels differ, on the one-pixel outline of the circles.
- **Fix.** One `hp.projscatter` call per figure.
- **Checked.** `tests/test_RankingSpace.py`. `Ranking_Space` for 100 pointings†: 19.7 s → 1.5 s.
- **Files.** `RankingObservationTimes.py`
- **Commit.** `80ae475`

#### RANK-9 Unused code in the ranking module

- **Finding.** `read_ranked_pointings` read back log lines by passing text from a file to `eval`; nothing calls it. Two plot functions built a sorted list they never used. `Ranking_Space` assigned unused variables.
- **Assessment.** Dead code; the `eval` on file content is the reason to remove rather than keep.
- **Fix.** Removed. The two plots of the pixel times had no test; `tests/test_RankingPixelTimes.py` describes them and passes before and after.
- **Files.** `RankingObservationTimes.py`
- **Commits.** `a4eb70c`, `f01c9f4`

#### RANK-10 Space rankings failed for one or for equal pointings

- **Finding.** `Ranking_Space_AI` passed a single pointing to `AgglomerativeClustering`, which needs two samples. `Ranking_Space` divides distances and probabilities by their maximum; when all pointings left were at the position of the last ranked one, or had zero probability, the scores were 0/0.
- **Assessment.** Crash on legitimate inputs: `GetUniversalSchedule` ranks as soon as there is one pointing.
- **Fix.** A single pointing is its own cluster; a 0/0 term counts as zero so that the other term decides.
- **Checked.** `tests/test_RankingSpace.py`; ranked files of 30 and 300 pointings unchanged byte for byte.
- **Files.** `RankingObservationTimes.py`
- **Commit.** `4970fa0`

#### RANK-11 Colour bar of the pointings missing from the saved plots

- **Finding.** The three plots of the space rankings created a figure for the colour bar of the pointings, then called `hp.gnomview`, which draws in a new figure. The saved plot had no colour bar for the pointings, and the first figure was never closed.
- **Assessment.** The plot does not say what the colours mean; figures leak. Changes the saved figures on purpose, so it can be dropped on its own.
- **Fix.** The colour bar is added to the figure of `gnomview`. Only the band under the colour bar of the sky map differs.
- **Checked.** `tests/test_RankingSpace.py`
- **Files.** `RankingObservationTimes.py`
- **Commit.** `81702b2`

### 4.9 Configuration, logging and package

#### CFG-1 Configuration parsing failed silently

- **Finding.** (a) `from_configfile` wrapped `fallback=None` in `str()`: a missing `name`, `base`, `strategy`... became the string `"None"`. (b) A 3D configuration without `strategy`, such as the HESS example, matched neither branch of the 3D schedulers and returned an empty schedule without a message. (c) `ConfigParser.read()` ignores missing files: a wrong path gave an observatory at latitude and longitude 0 with every cut at 0. (d) Sun and Moon thresholds were parsed with `int()`, which rejects `-18.5`. (e) The constructor did not create `base`, `stationsurl` and `nside`.
- **Assessment.** (b) and (c) give a wrong result that looks like "nothing observable". Certain.
- **Fix.** `None` is kept; a missing `strategy` raises `ValueError` naming the option; a missing file raises `FileNotFoundError`; thresholds are floats. The HESS example gets `strategy = integrated`, as the other IACT examples.
- **Checked.** `tests/test_ObservationParameters.py`, `tests/test_PGalinFoV.py`
- **Files.** `CampaignDefinition.py`, `TilingDetermination.py`, `MaskingTools.py`, `MapManagement/MapReader.py`, `examples/config/FollowupParameters_HESS.ini`
- **Commit.** `00eda9e`

#### CFG-2 `six`

- **Finding.** Six modules imported `six` to choose between the Python 2 and 3 names of `ConfigParser`. tilepy requires Python 3.11 and never declared `six`; it was installed through `python-dateutil`, whose versions 3 and 4 no longer need it.
- **Assessment.** Breaks `import tilepy.include` on a fresh installation with a current `python-dateutil`. Certain.
- **Fix.** `CampaignDefinition` imports the parser from the standard library; the other five modules did not use the name.
- **Checked.** Every module imported with `six` made unimportable, on NumPy 2.6, pandas 3.1 and astropy 8.0. CI shows the failure and the fix: on 2026-12-30 the unit-test step of the pushes of `4ca9c93` and `713f994`, which have the workflow and the imports of the base, stopped at `ModuleNotFoundError: No module named 'six'` with python-dateutil 4.0.0 installed. The last CI run of `master` dates from 2026-12-21 and passed; a new run is expected to fail in the same way, which was not tried.
- **Files.** `CampaignDefinition.py` and five other modules
- **Commit.** `ad7be9b`

#### CFG-3 One log handler per module

- **Finding.** Eight modules and the two scripts each added a handler writing to stderr and set their level to INFO.
- **Assessment.** An application with its own logging set-up got every message of tilepy twice, and had to change the level of each module logger to see fewer. Relevant for services that embed tilepy.
- **Fix.** The modules only create their logger. The logger `tilepy` has the level INFO and one handler, which writes to stderr only while the root logger has no handlers. `logging.getLogger("tilepy").setLevel(logging.WARNING)` quietens the whole package. The scripts add their terminal handler themselves.
- **Checked.** `tests/test_Logging.py`, in fresh interpreters. See `DEV-3` for why this is not the `NullHandler` that was planned.
- **Files.** `src/tilepy/__init__.py`, eight modules, two scripts
- **Commit.** `6e589c3`

#### CFG-4 Helpers that could not be called

- **Finding.** `Tools.query_square` and `Tools.hexagon_vertices` are class methods without `cls`; `decimal_year` has no caller.
- **Assessment.** Dead code, not exported.
- **Fix.** Removed. The README says that the 3D scheduling of ground observatories needs `strategy`.
- **Files.** `PointingTools.py`, `README.md`
- **Commit.** `5cec744`

#### CFG-5 scikit-learn imported with every import of tilepy

- **Finding.** `Ranking_Space_AI` is the only user of scikit-learn, imported at module level.
- **Assessment.** Import time: about 0.3 s of 1.9 s.
- **Fix.** Imported where it is used.
- **Files.** `RankingObservationTimes.py`
- **Commit.** `5fc2c70`

#### CFG-6 `from tilepy.include import *` failed

- **Finding.** `__all__` of `tilepy.include` lists four names that the package did not import: `FindMatchingCoords`, `FindMatchingPixList`, `TransformPixToRaDec`, `TransformRADecToPix`.
- **Assessment.** `AttributeError` on a star import. Present at the base.
- **Fix.** The four names are imported.
- **Checked.** `tests/test_PackageExports.py`: every name in `__all__` of the packages exists.
- **Files.** `__init__.py`
- **Commit.** `60a1d5c`

### 4.10 Packaging and CI

#### CI-1 `requests` not declared for the tests

- **Finding.** `tests/conftest.py` imports `requests`; it was only installed because `ligo.skymap` depends on it indirectly.
- **Fix.** Added to the `tests` extra. No locked version changes.
- **Files.** `pyproject.toml`, `uv.lock`
- **Commit.** `f13d8e0`

#### CI-2 CI actions, pip cache, Python 3.13

- **Finding.** `checkout@v3`, `setup-python@v4` and `cache@v3` declare the node16 runtime, which GitHub-hosted runners no longer provide. No pip cache. Python 3.13 not tested.
- **Assessment.** The old action versions rely on a runtime that the hosted runners have dropped. Python 3.13 works.
- **Fix.** Current major versions; `setup-python` caches pip downloads; 3.13 added to the matrix with `fail-fast: false`. The `fail-fast` setting was not asked for: it keeps the jobs of the other Python versions running when one fails.
- **Checked.** The updated workflow ran on GitHub for every push since `ad7be9b`, with three jobs for Python 3.11 to 3.13.
- **Files.** `.github/workflows/ci.yml`, `.github/workflows/deploy.yml`, `README.md`, `pyproject.toml`
- **Commit.** `d01e6ef`

#### CI-3 Legacy hook id

- **Finding.** The pre-commit id `ruff` is a legacy alias of `ruff-check` and is reported on every run.
- **Fix.** Renamed.
- **Files.** `.pre-commit-config.yaml`
- **Commit.** `f673275`

#### CI-4 Dependency pins that nothing needs

- **Finding.** `ipython<9` (tilepy does not import IPython); `setuptools>=64,<71` in three places (for `gdpyc` 1.1, which imported `pkg_resources`); `numpy<2` in the docs extra (from healpy 1.16).
- **Assessment.** The pins hold back installations for no reason.
- **Fix.** Removed; `gdpyc>=1.2` is required instead, and imported in `GetGalacticExtinction`, its only user.
- **Files.** `pyproject.toml`, `uv.lock`, `docs/conf.py`, `PointingTools.py`
- **Commit.** `e1a16b2`

#### CI-5 Locked versions without wheels for Python 3.13

- **Finding.** `uv.lock` pinned NumPy 1.26.4 and SciPy 1.13.1, which have no wheels for Python 3.13: `uv sync --frozen` failed there.
- **Assessment.** Touches only `uv.lock` and can be dropped on its own. It moves many versions at once (NumPy to 2.4.6 / 2.6.0, pandas to 3.1.2, astropy to 8.0.3, healpy to 1.20.1).
- **Fix.** `uv lock --upgrade`.
- **Checked.** `uv sync --frozen --extra tests` and the offline suite on Python 3.11 and 3.13.
- **Files.** `uv.lock`
- **Commit.** `1a63219`

## 5. Findings not fixed and open decisions

These were the open findings on the original draft. OPEN-5, OPEN-7, OPEN-8 and OPEN-9 were addressed in [section 10](#10-follow-up-fixes-from-the-code-review); [section 11.6](#116-statements-of-the-earlier-sections-that-no-longer-hold) says how far.
`OPEN-1` to `OPEN-5` affect results and need a decision by someone who knows the instruments.

#### OPEN-1 `SAAThreshold` in the Swift example

- **Finding.** `examples/config/FollowupParameters_SWIFT.ini` has `SAAThreshold = 25000`. That value never flagged anything with the 1900 dipole. With the complete field (`SPACE-4`) it flags 26% of a Swift-like orbit, far more than the anomaly.
- **Why left.** The value is an instrument choice.
- **Recommendation.** 21000 to 22000 nT (8% to 11% of the orbit, a region between 88° W and 23° W south of 2° S), or the contour the mission uses, if it is known.

#### OPEN-2 IGRF-14

- **Finding.** The bundled coefficients are IGRF-13, meant for dates up to 2025. Extrapolated to the end of 2026 they differ from IGRF-14 by up to 190 nT at 500 km. The code warns once beyond the validity of the file.
- **Why left.** The IGRF-14 file is not reachable from where this work was done.
- **Recommendation.** Add `igrf14coeffs.txt` to the dataset and point `igrfcoeffs` to it. The reader takes the file format as it is; no code change is expected, but this was not tested.

#### OPEN-3 Two definitions of grey time

- **Finding.** `Observer.get_moon_constraint_time_interval` (single-observatory schedulers) accepts the Moon below `moonGrey` at any phase, or above it when the phase is below `moonPhase`. `Tools.IsGreyness` (multi-observatory schedulers, ranking) wants the Moon below `moonGrey`, and below `moonDown` when the phase exceeds `moonPhase`. For Baja California on 2024-06-16 the first gives a start at 04:25:37, the second at 08:52:57. The Moon rise and set times also differ by about 3 minutes between the two (ephem with refraction, skyfield without).
- **Why left.** Choosing one changes the schedules of one family of schedulers; it is a decision about the observing rules.
- **Recommendation.** Decide which rule the instruments follow, implement it once, and call it from both places. Until then a campaign can give an observatory other times than its own single-observatory schedule.

#### OPEN-4 Content of Fermi-GBM `glg_locprob_all` images

- **Finding.** The image of these files has `BUNIT = 'significance'`: the value is 1 minus the enclosed probability, not a probability density. `LocProbMapReader` normalises it as a probability, which is only right for a circular Gaussian. Separately, the default `mode="healpix"` of the command line and of `add_parsed_args` makes the detection of locprob files by name unreachable: a locprob file reaches the locprob reader only with `-mode locprob`.
- **Why left.** The conversion from significance to density needs a decision on the method, and a check against the `glg_healpix_all` map of the same burst.
- **Recommendation.** Prefer the `glg_healpix_all` file of a burst when it exists; otherwise derive the density from the significance contours. Until then the reader should warn about the unit.

#### OPEN-5 Space schedulers need a position to be visible for the whole `duration`

- **Finding.** `PGWinFoV_Space_NObs` and `PGalinFoV_Space_NObs` collect the occulted pixels of every time step and keep the positions that are never occulted. The Earth disc has the angular radius of the Earth plus `EarthDown`: 69° + 28° = 97° at 470 km. Over one orbit the nadir goes around a great circle, and every direction is within 90° of some point of a great circle. With the example values (`duration = 90`, about one orbit, `EarthDown = 28`) no position can remain. This follows from the geometry; the example file was not run, as it needs a TLE download.
- **Why left.** The fix is a change of algorithm: assign each position a time at which it is visible, which the per-step tables already allow.
- **Recommendation.** Schedule each position in a window in which it is visible, instead of requiring all of them. Until then `duration` has to be well below one orbit.

#### OPEN-6 `SkyMap.getPixIdArea`

- **Finding.** The map is sorted again for every new pair of fraction and NSIDE (2.1 s on a map of 50 million pixels, NSIDE 2048†), although the order does not depend on the fraction. The selection uses `<=` on the cumulative sum, so the pixel that crosses the fraction is left out and the region holds slightly less than asked.
- **Recommendation.** Keep the sorted order per NSIDE; include the crossing pixel. The second point changes the region by one pixel and therefore the reference schedules.

#### OPEN-7 Grid tiling: choice of the `maxRuns` positions

- **Finding.** After `SCHED-5`, `GetBestGridPos2D` keeps every position that adds more than the cut, then the first `maxRuns` in order of the probability in their *whole* field of view. With more kept positions than `maxRuns`, overlapping positions near the maximum are preferred to positions that add more. See `DEV-6` for two measured cases.
- **Recommendation.** Rank by the probability a position adds, as the time-ordered schedulers do.

#### OPEN-8 `downloadMap` writes to the working directory

- **Finding.** The sky map is saved under the last part of its URL in the current directory. An existing file of that name is overwritten, and it is used when the download fails. Two events whose files have the same name (`bayestar.multiorder.fits,1`) therefore share one file, and a failed download can silently give the map of the other event.
- **Recommendation.** Download to the output directory of the event, or to a cache keyed by the URL.

#### OPEN-9 `LoadPointingFile` drops the seconds

- **Finding.** The time of a pointing is rebuilt from the hour and the minute only. A previous pointing at 21:46:32 is read as 21:46:00.
- **Assessment.** Affects the ranking and the subtraction of previous pointings by less than a minute.
- **Recommendation.** Parse the full time.

#### OPEN-10 Flat-sky distances in the space rankings

- **Finding.** `distance()` adds differences of right ascension and declination in quadrature, without the cosine of the declination. `Ranking_Space_AI` clusters on raw RA and Dec, so a region across RA = 0 is split in two.
- **Recommendation.** Use the angular separation, and cluster on unit vectors.

#### OPEN-11 Figures left open

- **Finding.** `RankingTimes` and `RankingTimes_2D` leave the figure of `EvolutionPlot` open. `PlotPointings`, `PointingPlottingGWCTA` and `SAA_Times` leave theirs open as well.
- **Why left.** The notebooks display these figures after the call.
- **Recommendation.** Return the figure and let the caller close it; close it in the command-line path.

#### OPEN-12 `GetObservationPeriod` returns text

- **Finding.** The window is returned as the string `"start-->end"`, and `"[]-->[]"` when there is none; callers split the string.
- **Recommendation.** Return a pair of times or `None`.

#### OPEN-13 Rank colours differ between the two space ranking plots

- **Finding.** `Ranking_Space` draws the first rank in yellow, `Ranking_Space_AI` in red.
- **Recommendation.** One convention.

#### OPEN-14 Record blocks of the 2D loops

- **Finding.** `PGWinFoV` and `PGWinFoV_NObs` still repeat the code that records a pointing. `SCHED-9` only covers the 3D schedulers, as issue #162 asks.
- **Recommendation.** The same treatment, in a separate change.

#### OPEN-15 Packaging leftovers

- `MOCpy` and `fastparquet` are hard dependencies but are only used by scripts under `src/tilepy/tools/`. They could move to an extra.
- `tools/ConvertGalaxyCatalog.py` reads with `engine="fastparquet"`, which pandas 3.1 deprecates, and calls `logging.basicConfig` at import.
- `tools/tobeadapted/NiceEarthPlot.py` cannot be imported.
- skyfield 1.55 raises a `DeprecationWarning` with NumPy 2.5 and later.
- `astropy_header = true` in the pytest configuration is an unknown option unless `pytest-astropy-header` is installed.

#### OPEN-16 Type of the time column of `PGalinFoV_NObs`

- **Finding.** The integrated strategy returns the times as `datetime` objects, the targeted strategy as text.
- **Why left.** Callers may depend on either.
- **Recommendation.** `datetime` for both, as `PGWinFoV_NObs`.

#### OPEN-17 Paths in `tests/test_cases.json`

- **Finding.** The network tests read the dataset from `../dataset/`, relative to the directory from which pytest is started, not from the `dataset/` directory of the repository.

#### OPEN-18 Unused helpers left in place

- **Finding.** `Tools.NextSunset`, `Tools.PreviousSunrise`, `Tools.NextMoonset`, `Tools.PreviousMoonset`, `Tools.TrustingDarknessSun`, `Tools.TrustingGreynessSun` and `NextWindowTools.AddRunDuration_to_StartingTime` have no caller in the package any more.
- **Why left.** They work, and are of the kind that external scripts may call.
- **Recommendation.** Deprecate, then remove.

#### OPEN-19 Left out on purpose

Splitting `PointingTools.py` (issue #48), the rotation of the field of view (#158) and a field of view per subtracted pointing (#159) are larger changes with their own issues and were not part of this work.

## 6. Deviations from the plan and corrections

#### DEV-1 Fast visibility is exact

The plan allowed the visibility masks to differ from astropy at the level of 20 arcsec, and the reference schedules to be regenerated. `PERF-3` instead passes the positions next to a cut to astropy, so the masks are the same and the reference schedules did not change.

#### DEV-2 The SAA fix goes further than approved

Approved: use the coefficients of the observation date. Done in addition: evaluate the complete field (`SPACE-4`), because the dipole of the right date flags a band around the Earth. This makes `OPEN-1` necessary.

#### DEV-3 Logging keeps a default handler

Planned: a `NullHandler` on the package logger, handlers only in the command line. That would have silenced the launcher scripts and the notebooks, which rely on the messages. `CFG-3` keeps a default handler that steps aside once the application has configured logging.

#### DEV-4 Start times use the `Tools` conditions

Planned: reuse the windows of `Observer` for the start of each observatory. They follow another grey-time rule (`OPEN-3`), so `VIS-3` searches with the conditions of `Tools`, which the multi-observatory loops apply to the following runs.

#### DEV-5 Fixes that were not in the plan

`SPACE-2` (directions of the discs), `SCHED-5` (grid coverage), `SCHED-6` to `SCHED-8`, and the `fail-fast: false` setting of `CI-2` were found during the work. `SCHED-5` and `SPACE-2` change results without having been discussed beforehand.

#### DEV-6 Inexact statements in commit messages

The commits are pushed and were not rewritten. Three statements in their messages are inexact:

- `434fcdb` (`SCHED-5`) says "With a very small cut nothing changes". Measured afterwards: FoV 3.0°, cut 0.001: covered probability 0.760 → 0.756; FoV 1.5°, cut 0.005, `maxRuns = 20`: 0.198 → 0.178. In both cases more positions are kept than `maxRuns` allows, and the final choice among them is the one described in `OPEN-7`.
- `7fdc9d6` (`SCHED-6`) gives the pointings of HESS and LST as 8 + 7. The tables written at that commit hold 9 + 6. The total of 15 and the PGW of 0.738 are right.
- `7fdc9d6` also says that schedules with two resolutions failed "since 2d6ef75". They failed since `713f994` (`PERF-3`).

#### DEV-7 Regressions introduced and fixed on the branch

- `713f994` → `7fdc9d6`: 2D schedules for observatories with different `reducedNside` raised `MaskError` in between (`PERF-3`, `SCHED-6`).
- `504e626` → `73e2d8a`: an observatory got a single run in the last minutes of its night (`VIS-3`).

A bisection over the branch can stop on these ranges for unrelated reasons.

The CI runs of the branch reflect the first one. Of the 19 pushes:

| Pushes | Result | Reason |
|---|---|---|
| `4ca9c93`, `713f994` | Unit tests fail | `No module named 'six'`: present at the base, fixed by `ad7be9b` (`CFG-2`) |
| 11 pushes from `ad7be9b` to `9d0cfd5` | Notebook test fails | `MaskError`: introduced by `713f994`, fixed by `7fdc9d6` |
| 6 pushes from `7fdc9d6` to `b5450ef` | Pass on Python 3.11, 3.12, 3.13 | |

The second regression was never pushed on its own: no CI run falls between `504e626` and `73e2d8a`.

#### DEV-8 Commits that can be left out

Each of these reverts cleanly on the original draft (`ea01555`). They no longer do after the follow-up of section 10, which rewrites the same functions:

| Commit | Entry | Reason to consider leaving it out |
|---|---|---|
| `1a63219` | `CI-5` | Moves every locked version at once |
| `434fcdb` | `SCHED-5` | Changes grid and space tilings, not discussed beforehand |
| `81702b2` | `RANK-11` | Changes saved figures |
| `b5450ef` | `SCHED-9` | Large refactoring of the 3D schedulers |

Reverting `434fcdb` also restores the reference schedules of `grid_2d` and `space_2d`.

## 7. Measurements

All times are wall-clock seconds of single runs on a shared 4-core machine (Python 3.12, NumPy 1.26.4, astropy 7.2.0, healpy 1.19.0).

### 7.1 Scheduler benchmark

`benchmarks/bench_schedulers.py` runs the twelve reference cases on larger synthetic inputs.
"Before" is the source of `b8304b0`, "after" the original draft at `b5450ef`.
The large "before" run took 34 minutes and overlapped with test runs on the same machine, so its ratios are less certain than those of the medium scale.

| Scale | Localisation region (σ major × minor) | Galaxies | `maxRuns` | `reducedNside` |
|---|---|---|---|---|
| medium | 20° × 4° | 30 000 | 40 | as in the tests |
| large | 30° × 6° | 150 000 | 60 | 256 |

**Medium scale**

| Case | Before (s) | After (s) | Ratio | Pointings |
|---|---|---|---|---|
| `2d` | 2.44 | 0.92 | 2.7 | 8 |
| `2d_greytime` | 7.70 | 1.26 | 6.1 | 24 |
| `3d_integrated` | 2.84 | 0.32 | 9.0 | 8 |
| `3d_targeted` | 0.85 | 0.23 | 3.7 | 8 |
| `3d_integrated_greytime` | 11.10 | 0.91 | 12.2 | 24 |
| `2d_nobs` | 10.22 | 1.81 | 5.6 | 39 |
| `3d_nobs_integrated` | 15.93 | 1.22 | 13.1 | 29 |
| `3d_nobs_targeted` | 5.35 | 0.87 | 6.2 | 42 |
| `grid_2d` | 19.98 | 0.30 | 67.0 | 12 → 30 ‡ |
| `grid_3d` | 11.88 | 1.13 | 10.5 | 30 |
| `space_2d` | 22.85 | 1.77 | 12.9 | 0 → 30 ‡ |
| `space_3d` | 13.84 | 2.39 | 5.8 | 7 → 30 ‡ |
| **Total** | **124.98** | **13.11** | **9.5** | |

**Large scale**

| Case | Before (s) | After (s) | Ratio | Pointings |
|---|---|---|---|---|
| `2d` | 14.62 | 3.03 | 4.8 | 8 |
| `2d_greytime` | 50.97 | 4.26 | 12.0 | 24 |
| `3d_integrated` | 10.75 | 1.21 | 8.9 | 7 |
| `3d_targeted` | 1.42 | 0.91 | 1.6 | 8 |
| `3d_integrated_greytime` | 44.90 | 3.67 | 12.2 | 13 |
| `2d_nobs` | 82.17 | 8.39 | 9.8 | 22 |
| `3d_nobs_integrated` | 54.19 | 5.26 | 10.3 | 14 |
| `3d_nobs_targeted` | 11.28 | 4.27 | 2.6 | 43 |
| `grid_2d` | 501.05 | 2.55 | 196.1 | 1 → 30 ‡ |
| `grid_3d` | 362.79 | 21.76 | 16.7 | 30 |
| `space_2d` | 528.92 | 7.27 | 72.8 | 0 → 30 ‡ |
| `space_3d` | 353.74 | 28.09 | 12.6 | 9 → 30 ‡ |
| **Total** | **2016.81** | **90.65** | **22.2** | |

‡ The schedule of these cases changes (`SPACE-2`, `SCHED-5`), so the two times do not measure the same work: the run after returns more pointings.
The 9 cases with the same number of pointings take 68.3 s → 8.7 s at the medium scale (7.9 times faster) and 633.1 s → 52.7 s at the large scale (12.0 times).

### 7.2 Command line on LVK sky maps

`python -m tilepy.scripts.Tiling_Observations` with the example configurations, which make the plots, and for LST the ranking; the source of `b8304b0` against the branch.
The sky maps are the public multi-order maps of S230627c, S240422ed and S250206dm from GraceDB.
The galaxy catalogue is synthetic (300 000 galaxies spread evenly over the sky, GLADE+ layout).
"3D" configurations are the examples with `distCut = 1000`, and for the last row also `minProbcut = 0.005`, so that the synthetic catalogue gives a schedule.

| Case | Before (s) | After (s) | Pointings | Total PGW | Total Pgal |
|---|---|---|---|---|---|
| Gaussian (RA 240°, Dec 20°, σ 5°), LST, 2D | 17.9 | 11.5 | 4 → 4 | 0.352 → 0.352 | |
| S240422ed, HESS, 2D | 34.5 | 20.0 | 10 → 10 | 0.564 → 0.564 | |
| S230627c, LST, 2D | 19.6 | 11.7 | 4 → 4 | 0.247 → 0.247 | |
| S230627c, LST, 3D | 14.9 | 10.8 | 2 → 4 | 0.007 → 0.240 | 0.045 → 0.272 |
| S240422ed, HESS + LST, 2D | 92.7 | 36.7 | 14 → 15 | 0.693 → 0.738 | |
| S250206dm, HESS + LST, 3D | 140.1 | 87.8 | 17 → 32 | 0.054 → 0.312 | 0.109 → 0.332 |

- The pointing tables of the first three cases are identical byte for byte.
- The two 3D cases change with `GAL-1` and with nothing else: at the parent of `6bcfe05` their tables are identical to those of the base, at `6bcfe05` they are the final ones, apart from LST starting one second later (`VIS-3`). Before, the schedule followed galaxies in large pixels far from the maximum (first pointing of the single-observatory case at Dec +82.6° with a PGW of 0.005); after, it follows the localisation (first pointing with a PGW of 0.061).
- The 2D case with two observatories changes with `SCHED-6`.
- "After" was run at `227018a` for the 2D cases; the two later commits only touch the 3D schedulers. The 3D cases were run again at the head of the branch, with identical tables.
- These runs include imports, the reading of the map and the plots, which is why the ratios are smaller than in the benchmark.

## 8. Commit index

The 62 commits in the order of the branch.
"Results" says whether the outputs change for inputs that worked before:
**yes**, see [section 3](#3-changes-that-alter-results);
**no**;
**crash fixed**, the code failed before on the inputs concerned;
**errors only**, an input that was already unusable gets another error;
**rare input**, a result changes only for an unusual file;
**log output**, only the log changes;
**figures**, only saved figures change (`RANK-11` on purpose, `RANK-8` on the outline of the markers, `SCHED-3` corrects two plots);
**–**, no change to the package (tests, CI, documentation, lock file).

| # | Commit | Subject | Entry | Results |
|---|---|---|---|---|
| 1 | `c083549` | Add offline reference schedules and a scheduler benchmark | `NET-1` | – |
| 2 | `407d987` | Fix ranking of space pointings on pandas 3 | `RANK-1` | crash fixed |
| 3 | `2e1e51d` | Pass scalar Sun and Moon avoidance radii to query_disc | `SPACE-1` | crash fixed |
| 4 | `aeb7a63` | Read useGreytime from the observatory being scheduled | `SCHED-1` | yes |
| 5 | `20b02b5` | Honour countPrevious in PGalinFoV_NObs | `SCHED-2` | yes |
| 6 | `00eda9e` | Make configuration parsing fail loudly instead of silently | `CFG-1` | yes |
| 7 | `1cb97d4` | Draw point overlays as one collection instead of one line per point | `RANK-2` | no |
| 8 | `226a39c` | Fix the grid and space schedulers for edge cases of their inputs | `SCHED-3` | crash fixed, figures |
| 9 | `4ca9c93` | Do not reseed the global random generator in the schedulers | `SCHED-4` | no |
| 10 | `c43f72e` | Keep observed pixels in a mask and FoV sums between time steps | `PERF-1` | no |
| 11 | `bfd7922` | Sum galaxy probabilities in the FoV without rebuilding the catalogue | `PERF-2` | no |
| 12 | `713f994` | Transform to horizontal coordinates only next to the visibility cuts | `PERF-3` | no |
| 13 | `c045f25` | Match grid positions and occulted pixels without searching the whole sky | `PERF-4` | no |
| 14 | `f13d8e0` | Declare requests in the tests extra | `CI-1` | – |
| 15 | `d01e6ef` | Update CI actions, cache pip downloads and test Python 3.13 | `CI-2` | – |
| 16 | `f673275` | Use the ruff-check hook id in the pre-commit configuration | `CI-3` | – |
| 17 | `ad7be9b` | Stop importing six | `CFG-2` | crash fixed |
| 18 | `9633e9c` | Centre the Earth, Sun and Moon discs of space observatories on these bodies | `SPACE-2` | yes |
| 19 | `2d6ef75` | Apply the Moon distance limits consistently in grey time | `VIS-1` | yes |
| 20 | `6bcfe05` | Weight galaxies by the probability density, not by the size of their pixel | `GAL-1` | yes |
| 21 | `0e63083` | Use the IGRF coefficients of the date of the observation | `SPACE-3` | yes |
| 22 | `f359686` | Evaluate the complete IGRF field to find the South Atlantic Anomaly | `SPACE-4` | yes |
| 23 | `cdfff4a` | Describe the SAA threshold and the grey-time Moon limits as they now work | `SPACE-4` | – |
| 24 | `e1a16b2` | Drop the dependency pins that nothing needs any more | `CI-4` | – |
| 25 | `1a63219` | Upgrade the locked dependencies so that uv sync works on Python 3.13 | `CI-5` | – |
| 26 | `434fcdb` | Let only the grid positions that are kept cover their pixels | `SCHED-5` | yes |
| 27 | `6e589c3` | Set up logging once for the package instead of in every module | `CFG-3` | log output |
| 28 | `613f09f` | Read the galaxy catalogue in blocks and take its maximum with numpy | `GAL-2` | rare input |
| 29 | `5cec744` | Remove three unused helpers that could not be called | `CFG-4` | no |
| 30 | `72986ca` | Restore the event names derived from the sky map | `MAP-1` | yes |
| 31 | `eeb14d3` | Make a failed sky map download fail clearly and without waiting | `MAP-2` | errors only |
| 32 | `bbc2e85` | Vectorise the conversion of locprob images to HEALPix | `MAP-3` | no |
| 33 | `4e2ccb6` | Read the sky map table once and close the FITS file | `MAP-4` | no (interface, see 3.1) |
| 34 | `62c560c` | Rasterize single-resolution sky maps with numpy | `MAP-5` | rare input |
| 35 | `e1a6133` | Remove the unused MapReaderLegacy class | `MAP-6` | no |
| 36 | `59ca917` | Read HEALPix maps with unusual columns or missing values | `MAP-7` | rare input |
| 37 | `28b58df` | Fail clearly on unusable Gaussian and locprob inputs | `MAP-8` | errors only |
| 38 | `9d0cfd5` | Do not log errors when a 2D schedule is plotted without galaxies | `RANK-3` | log output |
| 39 | `7fdc9d6` | Use one pixel grid for all observatories of a 2D schedule | `SCHED-6` | yes |
| 40 | `59e5d5e` | Normalise Pgal of the ranking with the whole galaxy catalogue | `RANK-4` | yes |
| 41 | `83fcb38` | Do not fail in VisibilityWindow for a pointing below the zenith cut | `RANK-5` | crash fixed |
| 42 | `23fb525` | Compute Sun, Moon and frames once in VisibilityWindow | `RANK-6` | no |
| 43 | `0444d9f` | Compute galaxy separations only around each ranked pointing | `RANK-7` | no |
| 44 | `80ae475` | Draw the ranked space pointings with one scatter plot per figure | `RANK-8` | figures |
| 45 | `a4eb70c` | Remove the unused read_ranked_pointings | `RANK-9` | no |
| 46 | `4970fa0` | Do not fail in the space rankings for one or equal pointings | `RANK-10` | crash fixed |
| 47 | `81702b2` | Show the color bar of the pointings in the space ranking plots | `RANK-11` | figures |
| 48 | `f01c9f4` | Remove unused code from the ranking module | `RANK-9` | no |
| 49 | `20721aa` | Give the normalisation of the galaxy probability to the ranking | `GAL-3` | no |
| 50 | `5fc2c70` | Import scikit-learn only for the clustered space ranking | `CFG-5` | no |
| 51 | `b718ae0` | Sample the Sun altitude per night instead of at every darkness test | `VIS-2` | no |
| 52 | `504e626` | Find the start of each observatory from the darkness conditions | `VIS-3` | yes |
| 53 | `aa405d6` | Give one SameNight flag per observatory that takes part | `VIS-4` | yes |
| 54 | `c50ee1c` | Subtract the excluded time windows from the bounds of the intervals | `VIS-5` | yes |
| 55 | `d64e10c` | Find the nights and Moon intervals shorter than six hours | `VIS-6` | yes |
| 56 | `1d4fd79` | Remove three helpers that nothing calls | `VIS-7` | no |
| 57 | `ef156d2` | Remove EndObservationWindow, which returned a time before the start | `VIS-7` | no |
| 58 | `73e2d8a` | Start an observatory only when a window of minDuration is open | `VIS-3` | yes |
| 59 | `60a1d5c` | Import the four names of `__all__` that tilepy.include did not define | `CFG-6` | crash fixed |
| 60 | `227018a` | Return an empty 2D schedule when no observatory can observe | `SCHED-7` | crash fixed |
| 61 | `fb4476d` | Fall back to round 1 in the integrated schedule for several observatories | `SCHED-8` | yes |
| 62 | `b5450ef` | Do the time step of the 3D schedulers in one place | `SCHED-9` | no |

## 9. Reproducing the checks

Install the package with its test dependencies:

```bash
pip install -e ".[tests]"
```

Offline suite including the CLI tests

```bash
python -m pytest tests -q --deselect tests/test_ObservationScheduler.py
```

Reference schedules, and a check that regenerating them changes nothing:

```bash
pytest tests/test_SchedulerRegression.py -q
```

```bash
TILEPY_UPDATE_REFERENCE=1 pytest tests/test_SchedulerRegression.py -q
```

```bash
git status --short tests/data/reference_schedules.json
```

Benchmark against the base. The benchmark script is not in the base, so the source of the base is put in front of the installed package:

```bash
git worktree add ../tilepy-base b8304b0
```

```bash
PYTHONPATH=../tilepy-base/src python benchmarks/bench_schedulers.py --scale medium --json before.json
```

```bash
python benchmarks/bench_schedulers.py --scale medium --json after.json --compare before.json
```

Profile of one case:

```bash
python benchmarks/bench_schedulers.py --only 3d_integrated --profile 25
```

A test seen to fail on the base (here `GAL-1`); the same pattern works for the other entries, except where a test imports a helper that the base does not have:

```bash
PYTHONPATH=../tilepy-base/src pytest tests/test_GalaxyProbability.py -q
```

Linters:

```bash
pre-commit run --all-files
```

Command line, two observatories (the sky map and the dataset directory are yours to provide):

```bash
python -m tilepy.scripts.Tiling_Observations -skymap S240422ed.fits -time "2024-04-08 18:00:00" -i dataset -cfg examples/config/FollowupParameters_HESS.ini examples/config/FollowupParameters_LST.ini -o out
```

## 10. Follow-up fixes from the code review

These entries describe the changes after `ea01555`. The numbers correspond to the 19 findings in the independent review. Sections 1–9 record the original draft and its measurements. This section supersedes earlier descriptions where the behavior changed.

### Alert input and catalogue handling

| Review | Changes and checks |
|---|---|
| 1, 4 · MAP-1, MAP-2, OPEN-8 | Downloads use a prefix derived from the full URL to separate different events with the same basename. Each attempt writes into a private temporary directory on the destination filesystem. A complete download replaces its own destination atomically. Failure raises `OSError`, even when an older file exists. Tests simulate a stale GraceDB file, two events sharing a basename, an interrupted retry and an unrelated partial file. |
| 18 · MAP-7, MAP-8 | Mask negative and nonfinite HEALPix probabilities, including the finite `hp.UNSEEN` sentinel, before unit conversion. Leave the distance layers alone. Reject maps without a positive pixel. Ignore nonfinite image values, require a positive finite image sum and reject nonpositive or nonfinite Gaussian widths. |
| 5 · GAL-2, GAL-3 | Exclude invalid galaxy weights before computing both the catalogue cut and its normalization. All four 3D scheduling paths share this calculation. A wholly unusable catalogue raises a clear error. A test sets just the first distance to NaN and checks both integrated and targeted schedules. |
| 13 · GAL-3, RANK-4 | Keep the existing equal contributions of position and mass, normalized to the retained positional weight. Re-sort the weighted catalogue, then divide by the original full-catalogue sum. If no mass contribution is available, retain the positional weights. Tests check the sum, ordering, ranking and a 20° field that used to give `Pgal = 1.5093`. |
| 3 · RANK-4 | Ranking works on a separate table when adding probabilities to a raw catalogue. It keeps the scheduler's weights and denominator when supplied. Ranking the same raw table twice gives identical probabilities and leaves its columns intact. |

### Ground observations and ranking

| Review | Changes and checks |
|---|---|
| 2 · VIS-1, PERF-2 | Apply altitude, Moon and user cuts to field centres before shortlisting 100 for integrated scoring. Galaxies in the enlarged region still contribute to the fields. Optimize the zenith angle among eligible centres. The 30°–45° Moon test starts at 22:30 UTC on June 14, 2024, recovering 3½ hours. |
| 6 · VIS-3 | Locate a rising edge of instantaneous visibility to the second, then check the minimum duration. This catches a window with only seconds of valid starts, including the example at 49.336° N, and searches through the last second of the day. |
| 7, 8 · SCHED-2, VIS-4 | Merge the active sites' time streams in chronological order before committing coverage. Equal-time runs keep the order of the streams, sorted by first start and then input order. Each site has its own `maxRuns` and `countPrevious`. Named prior pointings count against their site, while unlabelled history applies to all participating sites that count previous runs. Coverage is shared. The tests include unequal limits, three cadences and prior observations from just one site. |
| 9 · VIS-5, OPEN-9 | Split runs at veto boundaries. Carry a shortened exposure that meets the minimum through the schedule, altitude plot and ranking exports, including the alerter file. Preserve seconds when reading the schedule. The test with a 02:42–03:00 veto accepts a 12-minute run at 02:30 and no run during the veto. |
| 10 · RANK-4 | Multi-site ground ranking calls the 3D ranker with the scheduler's catalogue when applicable. Write each site's rankings and altitude plot under its own observatory subdirectory. Individual and combined schedule files keep their locations. |
| 14 · SCHED-8, SCHED-9 | A round-two candidate must pass the same strategy-specific probability threshold as the approved first-round candidate. Otherwise the latter is retained. The integrated regression uses `minProbcut = 0.015`. |

### Grid and satellite scheduling

| Review | Changes and checks |
|---|---|
| 12 | A single space or grid configuration goes through `GetUniversalSchedule`, including at the command line. The single ground path is unchanged. |
| 15, 16 · SCHED-3 | A spent budget returns an empty table with the normal columns before plotting or orbit lookup. Grid and space share the same history handling. The 3D grid removes previously covered galaxies using the circular or polygonal field while preserving the original denominator. Tests replay the winning tile and exercise both zero and negative remaining counts. |
| 17 · SCHED-5, OPEN-7 | The 2D grid selects the field with the largest additional probability at every step. Since gains can only fall, a priority queue rechecks only candidates that could still win. The existing `PGW` column gives the whole field. Sum the new `PGW_added` column to obtain unique newly covered probability. Tests compare each greedy choice with exhaustive HEALPix sums. On the 30-tile synthetic grid the union rose from **16.34% to 62.60%**. |
| 11 · SPACE-4, OPEN-5 | Require a centre to be visible and outside the SAA at both ends of an exposure. Skip vetoed intervals. A zero threshold bypasses coefficient loading. Each usable interval receives at most one unused field in grid priority order. The interval length follows the existing sampling step in whole minutes, at least one minute. Output includes `Time[UTC]` in ISO format and the exposure `Duration` in minutes. The two ranking files retain the assigned times even when sorted by priority. |
| 19 · PERF-4 | Keep a boolean union of occulted pixels and a visibility array for candidate centres at each sample. Return unique pixel indices for the diagnostic plot. The union no longer excludes a centre throughout the orbit. Tests check that the returned indices are unique and bounded by the map size. |

The satellite assignments use sampled visibility. They do not model slews or resolve crossings between samples. The Swift threshold remains an instrument choice (OPEN-1). The changes do not revise the single-site and multi-site definitions of grey time (OPEN-3).

### Verification

The new [review regression tests](tests/test_ReviewRegressions.py) cover the original 28 checks and additional cases for vetoed runs, disabled SAA checks, exact budget exhaustion, polygonal history, the public dispatchers, invalid normalization and one full orbit. [Grid tests](tests/test_GridPositions.py) compare the first five draws against an exhaustive search. The download, per-site budget and Mangrove tests now check the revised behavior.

The [reference schedules](tests/data/reference_schedules.json) were regenerated and inspected. In the small integrated 3D case, ten otherwise untested galaxies enter the first 100 at 04:00. The selected field has an altitude of 40.34° in place of 35.52° under the existing zenith weighting. Multi-site changes begin at the 01:00 tie, with shortened runs near dawn. The 2D grid now reports marginal gains. Fifteen one-minute slots survive in each 30-minute space case. The other small cases are unchanged to the test tolerances.

- **Offline suite.** 809 passed with two live-download cases deselected. The original 28 standalone checks also passed. The ten CLI tests use local recorders and were included in the offline count. No live alert downloads, real GLADE+ catalogue or mission telemetry were used.
- **Local maps.** The BAYESTAR multi-order map and GBM map `glg_healpix_all_bn240612503_v00.fit` both summed to one within rounding at NSIDE 128 and 512. The 2D GBM campaign starting July 6, 2024 at 00:00 UTC produced six HESS and four LST runs in time order. Previously LST received eight against its limit of four.
- **Orbit.** With the synthetic orbit, 90 minutes, `EarthDown=28` and the test threshold of 26,500 nT, ten of 31 samples were flagged. The 2D and 3D schedulers returned seven and six timed exposures respectively. The former whole-orbit filter returned none.
- **Memory.** With the same 90-minute synthetic 2D orbit and SAA disabled, peak process RSS dropped from 769 MiB to 354 MiB. The draft returned zero rows and the fixed run returned 15. Each measurement used a fresh macOS process, including imports and fixture generation. The original helper alone used over 230 MiB to flatten 4,599,339 pixel entries. The fixed path has no flattening step.

### Benchmark rerun

The table gives wall-clock seconds and the number of pointings in parentheses. All measurements used the draft's `benchmarks/bench_schedulers.py`, synthetic inputs and locked dependencies on macOS ARM64, Python 3.11.8, NumPy 2.4.6, Astropy 8.0.3, pandas 3.1.2 and healpy 1.20.1. Master is `b8304b0`. The draft is `b5450ef`, identical in code to `ea01555`. The large scale was rerun on the draft and the fixed code. Each column reports a single run, with totals from unrounded timings.

| Case | Medium master | Medium draft | Medium fixed | Large draft | Large fixed |
|---|---:|---:|---:|---:|---:|
| `2d` | 1.30 (8) | 0.45 (8) | 0.45 (8) | 1.55 (8) | 1.48 (8) |
| `2d_greytime` | 4.05 (24) | 0.55 (24) | 0.54 (24) | 2.23 (24) | 2.09 (24) |
| `3d_integrated` | 1.28 (8) | 0.14 (8) | 0.14 (8) | 0.64 (7) | 0.58 (8) |
| `3d_targeted` | 0.32 (8) | 0.10 (8) | 0.10 (8) | 0.49 (8) | 0.47 (8) |
| `3d_integrated_greytime` | 4.80 (24) | 0.39 (24) | 0.37 (24) | 1.91 (13) | 1.92 (13) |
| `2d_nobs` | 5.29 (39) | 0.76 (39) | 0.78 (39) | 3.44 (22) | 3.48 (22) |
| `3d_nobs_integrated` | 6.79 (29) | 0.51 (29) | 0.53 (28) | 2.46 (14) | 2.52 (15) |
| `3d_nobs_targeted` | 2.84 (42) | 0.36 (42) | 0.38 (42) | 1.76 (43) | 1.87 (43) |
| `grid_2d` | 59.52 (12) | 0.15 (30) | 0.15 (30) | 1.25 (30) | 1.12 (30) |
| `grid_3d` | 4.49 (30) | 0.50 (30) | 0.48 (30) | 17.06 (30) | 16.31 (30) |
| `space_2d` | failed | 0.75 (30) | 0.22 (15) | 3.29 (30) | 0.96 (15) |
| `space_3d` | failed | 1.07 (30) | 0.50 (15) | 18.19 (30) | 11.55 (15) |
| **Nine cases** | **31.16** | **3.75** | **3.76** | **31.54** | **30.73** |
| **All twelve** | incomplete | **5.72** | **4.62** | **54.27** | **44.36** |

The nine cases used in the original review exclude `grid_2d`, `space_2d` and `space_3d`. They ran **8.3× faster than master** at medium scale and within 1% of the draft total. Some schedules now differ for the reasons above, so these compare the same inputs and workload definitions. A shorter time for space scheduling also reflects fewer assigned exposures. On master both space cases hit the NumPy scalar conversion error. A complete twelve-case ratio against master would be misleading.

Run from the checkout using the test environment. For timings of another revision use its `src` as the first entry in `PYTHONPATH` and the same benchmark script.

```bash
export MPLBACKEND=Agg PYTHONPATH=src:tests
python -m pytest -q tests --deselect tests/test_ObservationScheduler.py
python -m pytest -q tests/test_ReviewRegressions.py tests/test_GridPositions.py
python benchmarks/bench_schedulers.py --scale medium
python benchmarks/bench_schedulers.py --scale large
```

## 11. Review of the follow-up fixes, and corrections to them

[Section 10](#10-follow-up-fixes-from-the-code-review) was written with commit `469abf5`, which fixes 19 findings of a second review.
This section is the review of that commit: whether each finding is real, whether its fix is right, what else it changed, and what was corrected afterwards.
"Draft" is `ea01555`, the branch before the follow-up; "follow-up" is `469abf5`.

**Result.** 18 of the 19 findings are faults of the draft; the other one (17) is a limit that the draft listed as open. Every fix does what it describes.
The follow-up also changed outputs beyond the findings (time formats, columns of schedule and ranking files) and removed the reuse of an earlier download; these were corrected.
One fix was incomplete: a satellite could still be scheduled inside the South Atlantic Anomaly.
The corrections follow nine decisions of the maintainers, listed in [11.2](#112-corrections).

### 11.1 The 19 findings

"Real" means that the test of the follow-up fails on the draft for the stated reason, or that a script reproduces the fault there.
"Checked" names a test that does not use the tests of the follow-up.

| Review | Real on the draft | Fix: checked how | Verdict |
|---|---|---|---|
| 1, 4 Downloads | Yes. A file of another event with the same name was used, and a foreign `.part` file was removed. | Read; four download tests rewritten. | Correct for the separation of events and the atomic download. Refusing an earlier file of the *same* URL was not asked for and broke runs without network: restored (`bc3ed37`). |
| 18 Unusable maps | Yes. A map with `UNSEEN` pixels summed to −4.9·10³⁰ and gave a 90% area of 470.0 instead of 459.9 deg²; negative pixels were kept. | Five valid maps (three LVK multi-order maps, two synthetic): identical arrays at four resolutions before and after. Maps with NaN, infinite, negative and `UNSEEN` pixels: sum 1 after. | Correct. A map without any positive pixel is now an error (`Map contains no positive probability`); it used to give an empty map. |
| 5 Unusable galaxy weights | Yes. One NaN distance gave no pointing (integrated) or NaN `Pgal` (targeted). | The schedule with NaN distances equals the schedule of the catalogue without these rows. | Correct. NaN *coordinates* are not covered ([11.5](#115-open-points)). |
| 13 Mangrove weights | Yes. `Pgal` reached 1.5093 for a 20° field; the largest possible value was 1.978. | New weights are exactly half the old ones for all 935 selected galaxies; same order of the galaxies. | Correct and justified ([11.3](#113-measurements)). |
| 3 Ranking changed the catalogue | Yes. The ranking added a column to the caller's table; a second ranking gave other values (0.1006 instead of 0.0929). | Ranking twice gives the schedule's values twice; the table is unchanged. | Correct. |
| 2 Candidates of the integrated strategy | Yes. With a Moon distance limit of 30°–45° the first pointing was at 02:00 instead of 22:30. | 84 single-site schedules before and after ([11.3](#113-measurements)). | Correct. It also changes integrated schedules in dark time by a few fields. |
| 6 Start of the night | Yes. 2 of 108 cases started a night late. | 108 cases (6 sites, dark and grey time, 9 dates) against a search second by second: 0 differ. | Correct. |
| 7, 8 Several observatories | Yes. Every site used `maxRuns` and `countPrevious` of the first one; pointings were not committed in time order. | Budgets of 3/7, 7/3, 1/20 and 0/5 are each respected; three sites over a full night: rows in time order, no overlap within a site. | Correct. It changes every campaign whose sites have different `maxRuns` ([11.4](#114-changes-of-behaviour-that-are-kept)). |
| 9 Excluded time windows | Yes. A run ended 3 minutes inside an excluded window. | 24 schedules with random windows, 714 runs, 38 shortened: none overlaps a window, the dawn or another run of its site. | Correct. The follow-up also wrote seconds and fractional durations to the ranking files and added a column to two of them: corrected (`60925f3`, `19fa7e8`). |
| 10 Ranking of a 3D campaign | Yes. The files of the last site overwrote the others, with `Pgal` 0. | Files of each site are in their own directory; `Pgal` equals the schedule. | Correct. The location of the ranking files changes ([11.4](#114-changes-of-behaviour-that-are-kept)). |
| 14 Second round below the cut | Yes. | Read. The test has 18 second-round rows, the smallest at 0.0158 for a cut of 0.015. | Correct. |
| 12 One space or grid configuration | Yes. From the command line a grid configuration wrote the ground schedule to `PGinFoV/`. | The same command now writes the grid to `GetBestTiles2D/`. | Correct. The command line guide still described the old rule: corrected (`d05343d`). |
| 15, 16 Budget and history of the grid | Yes. A spent budget gave 320 or 245 rows or an `IndexError`; the 3D grid ignored previous pointings. | Runs with `maxRuns = 0` and with `minProbcut = 0.9`, grid and space, 2D and 3D. | Correct. An empty schedule now ends with exit code 0 and writes no file; files of an earlier run in the same directory stay. |
| 17 Order of the grid positions | A known limit (`OPEN-7`), not a fault. | 432 configurations against a plain search of the best remaining position at every step: largest difference 9·10⁻¹⁹. | Correct for 2D; the 3D grid still orders by the whole field. The new output column was not needed: removed (`13cfdd0`). |
| 11 Space scheduler | Yes. A satellite that is always inside the SAA got 30 pointings; a 90 minute window gave none; a threshold of 0 without `datasetDir` failed. | Every exposure against the SAA test at single times, every 15 s ([11.3](#113-measurements)). | The new design works. The SAA was tested at the ends of fixed steps only, and at the start only for a satellite in a campaign: corrected (`b8a2816`). |
| 19 Occulted pixels | Yes. In the 90 minute case the list held 4,599,339 entries for 196,608 different pixels, all those of the map. | Peak memory of the 90 minute case: 714 → 318 MiB on Linux (section 10 gives 769 → 354 on macOS). | Correct. |

### 11.2 Corrections

| Decision of the maintainers | Change | Commit |
|---|---|---|
| One time format | Every schedule writes `Time[UTC]` as `YYYY-MM-DD HH:MM:SS`. The space schedule of the follow-up used the ISO form with `T`. | `13cfdd0` |
| No new output column unless needed | `PGW_added` removed from the grid schedule; `PGW` is the probability in the whole field, as before. | `13cfdd0` |
| Bring back the download fallback | When the download fails, the file of an earlier download of the same URL is used, with a warning. The name still starts with a hash of the URL, so the file of another event can never be taken. | `bc3ed37` |
| Minutes by default, seconds on request | Ranking files write `HH:MM` again. `Duration` is in whole minutes: a shortened run is rounded down, so it never passes a window or the dawn. `timeResolution = seconds` in `[general]` gives exact durations and seconds in the ranking files. Schedule files keep `HH:MM:SS` in both cases. | `60925f3` |
| `minDuration = 0` is not allowed | A ground observatory needs `minDuration > 0` and `duration > 0`. A value of zero or less written in a configuration file is refused when the file is read; a missing one when a schedule is asked for. A satellite without `minDuration` (the Swift example) takes complete exposures only. | `60925f3` |
| SAA like the end of the night | A passage through the SAA is found to the second and treated as an excluded window: an exposure is shortened to end at the entry if `minDuration` is left, otherwise it starts at the exit. The dedicated space scheduler and a satellite in a campaign use the same run generator as the ground observatories. | `b8a2816` |
| Mangrove: keep if justified | Kept, see 11.3. | — |
| Map cleaning: keep if correct | Kept, see 11.3. | — |
| 3D candidates: what is the result | Measured, see 11.3. | — |

Found by the review itself and fixed:

| Finding | Change | Commit |
|---|---|---|
| A `FoV` column with a masked or empty value stopped the run with `could not convert string to float`; a file with tabs or commas gave an unclear error. | The field of view of the observatory is used; the error names the file and the line. | `d05343d` |
| `RankingObservationTimes_Complete.txt` and `_forShifters.txt` had a new `Duration` column. | Removed. The alerter file has always had this column and now carries the duration of each run. | `19fa7e8` |
| `RankingObservations_Space.txt` and `_AI_Space.txt` repeated `Time[UTC]` and `Duration` of the schedule, in an order that contradicts them. | The space rankings keep their earlier columns. | `19fa7e8` |
| Rules that no test covered: which observatory a previous pointing is counted for, alone and in a campaign; the field of view taken from the file; the directory of the rankings; the shape of a previous grid field; negative galaxy weights. Of nine deliberately wrong copies of the follow-up, seven passed all 809 tests, one failed reference schedules only and one failed a single ranking test. | `tests/test_CampaignPrevious.py`, `tests/test_GalaxyWeights.py` and one test in `tests/test_PreviousFields.py`. Each of the seven copies now fails at least one of them. | `19fa7e8` |
| Three tests of the follow-up could not fail for the fault they are named after: two accepted either an error or a clean map, one accepted any start before a valid time. | They assert the result: the invalid value is left out and the map sums to 1; the start is 23:59:41, the first second at which an observation can begin. | `19fa7e8` |

One deviation from the decision on `minDuration`: the check at the reading of the configuration file applies to values that are written there. Five existing tests read partial files without these options, so a missing option is refused by the schedulers instead.

### 11.3 Measurements

**Mangrove weights.** The old weight was `P + a·P·G`, with `a` chosen so that the second term sums to the sum of `P` as well. The weights therefore summed to twice the sum of `P`, while `Pgal` is divided by the sum of `P` alone. The new weight is half of it. Order of the galaxies and relative weights are the same; `Pgal` of a field is half its former value and cannot exceed 1. Consequence for users of mangrove: `minProbcut` is compared with a value that is half as large as before, so a cut tuned on the old values keeps fewer pointings.

**Map cleaning before the unit conversion.** Arrays of the five valid maps are identical (hash of the array at the raw resolution and at NSIDE 64, 128 and 512). The conversion cannot create invalid values, so nothing is lost by cleaning before it.

**3D candidate selection.** 84 single-site schedules (three sizes of map and catalogue, two strategies, seven settings, two dates):

| Strategy | Condition | Schedules that change | Pointings | Summed `Pgal` | Change per schedule |
|---|---|---|---|---|---|
| targeted | dark | 0 of 24 | 349 → 349 | 4.811 → 4.811 | none |
| targeted | grey, default Moon limits | 0 of 6 | 132 → 132 | 2.149 → 2.149 | none |
| targeted | grey, tight Moon limits, Moon far | 0 of 6 | 118 → 118 | 1.995 → 1.995 | none |
| targeted | grey, tight Moon limits, Moon up | 6 of 6 | 105 → 136 | 1.682 → 1.868 | −3.6% to +80% |
| integrated | dark | 15 of 24 | 244 → 251 | 5.968 → 6.047 | −3.8% to +16% (9 better, 5 worse) |
| integrated | grey, default Moon limits | 2 of 6 | 110 → 110 | 2.687 → 2.685 | −1.2% to +0.8% |
| integrated | grey, tight Moon limits, Moon far | 2 of 6 | 107 → 107 | 2.605 → 2.611 | +0.8% to +0.9% |
| integrated | grey, tight Moon limits, Moon up | 6 of 6 | 77 → 123 | 2.058 → 2.591 | +0.4% to +91% |

The gain is where a constraint removes many of the 100 best galaxies: the cuts are now applied before the 100 are chosen, so the list is refilled. In dark time the integrated strategy changes by a few fields in both directions, because the zenith weighting now sees the list before the cut. Run times are unchanged (107.5 s before, 101.9 s after for the 84 schedules).

**SAA.** On the follow-up, a satellite in a campaign with a ground site (20 minute exposures) had 3 of 6 exposures inside the SAA for 290, 495 and 780 s. After `b8a2816`: 0 s; the first exposure is shortened to 15 minutes and the next ones start at the exit. The dedicated scheduler was already free of SAA time on the synthetic orbit; its exposures are now counted from each exit. `saa_passages` agrees with the test at single times for 154 passages; one day of orbit takes under a second.

**Benchmark.** `benchmarks/bench_schedulers.py`, the three versions one after the other on the same machine (Linux, 4 cores, Python 3.12), seconds with the number of pointings; best of two runs at medium scale, one run at large scale:

| Case | Medium draft | Medium follow-up | Medium now | Large draft | Large follow-up | Large now |
|---|---:|---:|---:|---:|---:|---:|
| `2d` | 0.63 (8) | 0.54 (8) | 0.65 (8) | 3.29 (8) | 3.51 (8) | 4.20 (8) |
| `2d_greytime` | 0.95 (24) | 0.93 (24) | 1.22 (24) | 5.06 (24) | 7.30 (24) | 5.91 (24) |
| `3d_integrated` | 0.34 (8) | 0.34 (8) | 0.38 (8) | 1.34 (7) | 1.45 (8) | 1.42 (8) |
| `3d_targeted` | 0.25 (8) | 0.25 (8) | 0.26 (8) | 1.20 (8) | 1.20 (8) | 1.27 (8) |
| `3d_integrated_greytime` | 0.85 (24) | 0.85 (24) | 0.78 (24) | 4.08 (13) | 4.43 (13) | 4.34 (13) |
| `2d_nobs` | 1.62 (39) | 1.72 (39) | 1.67 (39) | 8.50 (22) | 10.34 (22) | 8.11 (22) |
| `3d_nobs_integrated` | 1.17 (29) | 1.15 (28) | 1.32 (28) | 5.34 (14) | 6.06 (15) | 5.10 (15) |
| `3d_nobs_targeted` | 0.77 (42) | 0.78 (42) | 0.85 (42) | 4.43 (43) | 4.34 (43) | 5.10 (43) |
| `grid_2d` | 0.31 (30) | 0.34 (30) | 0.35 (30) | 3.00 (30) | 2.34 (30) | 3.44 (30) |
| `grid_3d` | 1.00 (30) | 1.23 (30) | 0.93 (30) | 22.8 (30) | 20.7 (30) | 22.0 (30) |
| `space_2d` | 1.69 (30) | 0.57 (15) | 0.64 (15) | 7.43 (30) | 2.76 (15) | 2.70 (15) |
| `space_3d` | 3.14 (30) | 1.25 (15) | 1.24 (15) | 28.1 (30) | 20.0 (15) | 17.6 (15) |

Single cases vary by up to 50% between two runs on this machine (`grid_3d` large on the follow-up: 33.2 s and 20.7 s). Within that scatter neither the follow-up nor the corrections change the run time of the ground and grid cases. The space cases are faster, with half as many pointings.

**Reference schedules**, draft → now:

| Case | Change |
|---|---|
| `2d`, `2d_greytime`, `3d_targeted`, `3d_integrated_greytime` | identical |
| `3d_integrated` | one of 8 fields (04:00); summed `Pgal` 0.4121 → 0.4114 |
| `2d_nobs` | order of the two sites at equal times; 32 of 36 fields in common; summed `PGW` 0.7709 → 0.7728; the run that reaches the dawn lasts 14 minutes instead of 15 |
| `3d_nobs_integrated` | order at equal times; 26 of 27 fields in common; summed `Pgal` 0.7495 → 0.7503 |
| `3d_nobs_targeted` | order at equal times, same 39 fields; the run at dawn 14 minutes instead of 15 |
| `grid_2d` | other fields: summed whole-field `PGW` 1.0231 → 0.6472, covered probability 16.34% → 62.60% |
| `grid_3d` | last digits only |
| `space_2d`, `space_3d` | 30 → 15 rows, one per exposure, with `Time[UTC]` and `Duration` |

**Command line on LVK maps**, draft → now, six cases. Every text file of the four single-site cases (the schedule and the three ranking files) is identical byte for byte. In the campaign of HESS and LST, LST gets its own `maxRuns = 4` instead of the 20 of HESS: 6 → 4 runs in 2D, with the 13 other rows identical; 18 → 4 runs in 3D, where HESS keeps 15 runs of which 5 change field. The ranking files of LST are in `LST/`.

### 11.4 Changes of behaviour that are kept

These come with the follow-up, are correct as implemented, and change what users see. They are listed for a decision.

- **`maxRuns` and `countPrevious` per observatory.** Every campaign whose configuration files have different `maxRuns` changes: in the examples, LST (`maxRuns = 4`) with HESS (`maxRuns = 20`), and MAGIC in the notebook that the CI runs.
- **Previous pointings and their observatory.** In a campaign a previous pointing is counted for the observatory named in its `ObsName`; a file without that column is counted for every observatory; a name that is not in the campaign is counted for nobody. The region of every previous pointing is removed from the map in all cases. A single observatory and the grid count every row whatever its name, as before, so the same file can count differently alone and in a campaign.
- **Field of view of a previous pointing** is the `FoV` of the file (the field of the observatory before). Ground schedulers remove a circle, the grid a polygon of the current `numberSides`.
- **Ranking files of a campaign** are in `<directory>/<ObsName>/` (one common set before, overwritten by the last observatory). The targets of the alerter file are named after that directory, so they change from `PGWinFoV_NObs_0` to `LST_0`.
- **Space schedule.** One field per exposure step; new columns `Time[UTC]` and `Duration`; `duration` is the whole window and the step is `duration / maxRuns` in whole minutes. Fewer rows than before for the same settings. The space rankings still order the fields by probability and slewing distance, without regard to these times.
- **Downloaded maps** are named `<20 hex digits>-<name of the file>`.
- **The run that reaches the dawn** is shortened to end with the night (14 instead of 15 minutes in two reference cases) where it used to run past it.
- **Empty schedules** of the grid and space schedulers return without error and without files.

### 11.5 Open points

- **Not run here:** the notebooks (the CI runs one of three), real GLADE+ catalogues, Fermi-GBM maps, a real TLE download. The Fermi-GBM name detection was read, not run: the hash prefix has no `n`, so `bn<digits>` cannot match inside it.
- **Occultation** by the Earth, Sun and Moon is still tested at the two ends of an exposure, not in between.
- **NaN coordinates in a catalogue**: a NaN declination stops with an error of healpy, a NaN right ascension is accepted. As on the draft.
- **Mangrove without the mass column** fails with a `KeyError` of PyTables, as on the draft.
- **Notebooks**, as before the follow-up: `Tiling_Orchestrator.ipynb` calls `RankingTimes_2D` with four arguments; `Tiling_Observations_Nobs_Paper_Plots.ipynb` names a configuration file `LPL` that does not exist.
- **Helpers without a caller** since the follow-up: `TransformPixToRaDec`, `FindMatchingPixList`, `FindMatchingCoords`, `_fast.pairs_closer_than`. They are still exported, and three are still tested.
- **Tests of the follow-up that stay weak:** the dispatch test of a single space or grid configuration uses a mock; `test_second_round_respects_integrated_cut` passes without checking anything if a schedule has no second-round row (it has 18 today).

### 11.6 Statements of the earlier sections that no longer hold

- Section 10, findings 1 and 4: "Failure raises `OSError`, even when an older file exists" holds only when no file of the same URL exists.
- Section 10, finding 9: seconds and exact durations reach the ranking files with `timeResolution = seconds` only.
- Section 10, finding 17: there is no `PGW_added` column.
- Section 10, finding 11 and the paragraph below the table: SAA passages are resolved to the second, not sampled. "809 passed" is the count of the follow-up.
- Section 5: `OPEN-7` is solved for the 2D grid only. `OPEN-8` is solved for the name of the file; the file is still written to the working directory. `OPEN-9` is now the setting `timeResolution`.
- `PERF-4`: the helpers it describes are no longer called by the schedulers (11.5).
- `DEV-8`: the four commits revert cleanly on the draft, not on the follow-up, which rewrites the same functions.
- Sections 1 and 2: 2 of the 774 tests of the draft need the network. The four offline runs of section 2 also left out the 10 command line tests, which do not; hence 762.

### 11.7 Checks of this section

| Check | Result |
|---|---|
| Offline suite of the follow-up, four environments | 809 passed, 2 deselected, on the three whose count was recorded; the fourth ended without failure |
| Tests of the follow-up run on the draft | 45 fail, 23 pass; the failures are the findings of 11.1 |
| Offline suite now, four environments | 905 passed, 2 deselected, on each |
| `pre-commit run --all-files` | passed |
| GitHub Actions on the follow-up and on `d05343d`, Python 3.11, 3.12, 3.13 | passed |

Commits after the draft:

| Commit | Subject |
|---|---|
| `469abf5` | Fix scheduling, map handling and ranking issues found in review (the follow-up) |
| `13cfdd0` | Keep the grid schedule columns and write one time format in all schedules |
| `bc3ed37` | Use the map of an earlier download of the same URL when a download fails |
| `60925f3` | Whole minutes by default, seconds on request, and refuse unusable durations |
| `b8a2816` | Treat a passage through the SAA like a veto window or the end of the night |
| `d05343d` | Previous pointings: fall back on an unusable FoV, report unreadable lines |
| `19fa7e8` | Ranking files keep their columns; tests for the rules on previous pointings |
