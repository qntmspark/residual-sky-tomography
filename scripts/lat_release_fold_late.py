
"""Fold the publication's extra calibrated foregrounds on disjoint late LAT data."""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from lat_cycle4_fold import fold
from lat_cycle4_schedule import observations
from lat_final_profile import IC, LEVELS


def run(cache, workers):
    observation, selection = observations(cache)["late"]
    output = cache / "final" / "fold_late"
    jobs = {IC: cache / "cycle2" / "physical" / f"{IC}.xml"}
    for member in ("base", "radial"):
        for level in LEVELS:
            tag = f"calibrated_{member}_{level}"
            jobs[f"co_{tag}"] = cache / "final" / "co_bank" / tag / f"h2_{tag}.xml"
    with ThreadPoolExecutor(max_workers=workers) as pool:
        pending = {name: pool.submit(fold, observation, output, xml, name, selection)
                   for name, xml in jobs.items()}
        for name, process in pending.items():
            print(name, process.result(), flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    run(args.cache.resolve(), args.workers)
