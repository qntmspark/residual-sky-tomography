"""Forward fold same-grid constant-CO alternatives into the observed LAT samples."""

import argparse
import time
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from pathlib import Path

from lat_cycle4_fold import fold
from lat_cycle4_schedule import CASES, observations


def queue(cache, workers, timeout):
    final = cache / "final"
    lat = observations(cache)
    jobs = {}
    for sample in ("SOURCE", "early"):
        obs, selection = lat[sample]
        for case in CASES:
            for level in (512, 1024):
                tag = f"{case}_{level}"
                directory = final / "co_bank" / tag
                xml = directory / f"h2_{tag}.xml"
                name = f"co_{tag}"
                jobs[sample, tag] = (
                    directory / "hadronic_h2_emission.json",
                    (obs, final / f"fold_{sample}", xml, name, selection),
                )
    limit = time.monotonic() + timeout
    pending = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while jobs or pending:
            for key, (ready, args) in list(jobs.items()):
                if len(pending) >= workers:
                    break
                if ready.is_file():
                    pending[pool.submit(fold, *args)] = key
                    del jobs[key]
            if pending:
                done, _ = wait(pending, timeout=5, return_when=FIRST_COMPLETED)
                for result in done:
                    print(pending.pop(result), result.result(), flush=True)
            elif jobs:
                if time.monotonic() > limit:
                    raise TimeoutError(f"Missing HERMES outputs for {list(jobs)}")
                time.sleep(5)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--timeout", type=float, default=10800)
    args = parser.parse_args()
    queue(args.cache, args.workers, args.timeout)
