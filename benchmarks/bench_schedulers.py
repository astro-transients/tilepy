"""Time the schedulers on synthetic, offline inputs.

The cases are those of ``tests/synthetic_cases.py`` (the ones compared with
reference schedules in ``tests/test_SchedulerRegression.py``), run on a larger
localisation region and galaxy catalogue so that the scheduling loops dominate.

Examples
--------
Time all cases and keep the result::

    python benchmarks/bench_schedulers.py --json before.json

Compare with an earlier run::

    python benchmarks/bench_schedulers.py --json after.json --compare before.json

Profile one case::

    python benchmarks/bench_schedulers.py --only 3d_integrated --profile 25
"""

import argparse
import cProfile
import json
import logging
import pstats
import sys
import tempfile
import time
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tests"))

import synthetic_cases

# Size of the synthetic inputs: "small" is what the regression tests use
SCALES = {
    "small": {
        "inputs": {},
        "sizes": {},
    },
    "medium": {
        "inputs": {"sigma_major": 20.0, "sigma_minor": 4.0, "n_galaxies": 30000},
        "sizes": {"maxRuns": 40},
    },
    "large": {
        "inputs": {"sigma_major": 30.0, "sigma_minor": 6.0, "n_galaxies": 150000},
        "sizes": {"maxRuns": 60, "reducedNside": 256},
    },
}


def run(names, scale, profile, repeat):
    settings = SCALES[scale]
    timings = {}
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        inputs = synthetic_cases.Inputs(
            tmp / "inputs", sizes=settings["sizes"], **settings["inputs"]
        )
        for name in names:
            case = synthetic_cases.CASES[name]
            best, n_pointings = None, 0
            for _ in range(repeat):
                profiler = cProfile.Profile() if profile else None
                start = time.perf_counter()
                if profiler:
                    profiler.enable()
                try:
                    table = case(inputs, tmp)
                    n_pointings = len(table)
                except Exception as error:  # noqa: BLE001
                    print(f"{name:26s} FAILED: {type(error).__name__}: {error}")
                    best = None
                    break
                finally:
                    if profiler:
                        profiler.disable()
                elapsed = time.perf_counter() - start
                best = elapsed if best is None else min(best, elapsed)
            if best is None:
                continue
            timings[name] = {"seconds": best, "pointings": n_pointings}
            print(f"{name:26s} {best:8.2f} s   {n_pointings:3d} pointings", flush=True)
            if profiler:
                stats = pstats.Stats(profiler).sort_stats("cumulative")
                stats.print_stats(profile)
    return timings


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--scale", choices=list(SCALES), default="medium")
    parser.add_argument("--only", nargs="+", choices=list(synthetic_cases.CASES))
    parser.add_argument("--repeat", type=int, default=1, help="keep the best of N runs")
    parser.add_argument(
        "--profile", type=int, metavar="N", help="print the N slowest calls"
    )
    parser.add_argument("--json", type=Path, help="write the timings to this file")
    parser.add_argument("--compare", type=Path, help="timings of an earlier run")
    args = parser.parse_args()

    warnings.simplefilter("ignore")
    logging.disable(logging.CRITICAL)

    names = args.only or list(synthetic_cases.CASES)
    timings = run(names, args.scale, args.profile, args.repeat)
    total = sum(t["seconds"] for t in timings.values())
    print(f"{'total':26s} {total:8.2f} s")

    if args.json:
        args.json.write_text(json.dumps(timings, indent=1) + "\n")

    if args.compare:
        before = json.loads(args.compare.read_text())
        print(f"\n{'case':26s} {'before':>9s} {'after':>9s} {'speed-up':>9s}")
        for name, after in timings.items():
            if name not in before:
                continue
            b, a = before[name]["seconds"], after["seconds"]
            flag = "" if before[name]["pointings"] == after["pointings"] else "  (!)"
            print(f"{name:26s} {b:8.2f}s {a:8.2f}s {b / a:8.1f}x{flag}")
        common = [n for n in timings if n in before]
        b = sum(before[n]["seconds"] for n in common)
        a = sum(timings[n]["seconds"] for n in common)
        if common:
            print(f"{'total':26s} {b:8.2f}s {a:8.2f}s {b / a:8.1f}x")


if __name__ == "__main__":
    main()
