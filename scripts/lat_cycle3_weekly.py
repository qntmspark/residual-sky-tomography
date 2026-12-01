"""Process completed archival downloads without waiting for the full LAT acquisition."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import time

from fermi_cycle2_data import prepare_week, run, valid_fits


def raw_ready(raw, week):
    for kind, revision in (("photon", "305"), ("spacecraft", "310")):
        candidate = raw/f"lat_{kind}_weekly_w{week:03d}_p{revision}_v001.fits"
        if not candidate.is_file():
            return False
    return True


def prepare_available(raw, weekly, first, last, workers, max_wait):
    """Published archive clients atomically rename the completed raw FITS files."""
    waiting = {w for w in range(first,last+1)
               if not (valid_fits(weekly/f"week_{w:03d}/good.fits","EVENTS") and
                       valid_fits(weekly/f"week_{w:03d}/livetime.fits","EXPOSURE"))}
    deadline = time.monotonic()+max_wait
    jobs = {}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while waiting or jobs:
            for week in sorted(waiting):
                if len(jobs)>=workers:
                    break
                if raw_ready(raw,week):
                    jobs[week]=pool.submit(prepare_week,week,raw,weekly)
                    waiting.remove(week)
            for week,job in list(jobs.items()):
                if job.done():
                    job.result()
                    del jobs[week]
                    print(f"prepared {week:03d}",flush=True)
            if not jobs and waiting and time.monotonic()>deadline:
                raise TimeoutError(f"Unacquired weeks: {sorted(waiting)}")
            if waiting or jobs:
                time.sleep(2)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("raw","weekly","out"):
        p.add_argument(f"--{name}",type=lambda v:Path(v).resolve(),required=True)
    p.add_argument("--first",type=int,default=10)
    p.add_argument("--last",type=int,default=269)
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--wait-seconds",type=float,default=5400.)
    p.add_argument("--prepare-only",action="store_true")
    a=p.parse_args()
    if a.last<a.first or a.workers<1:
        p.error("Expected an ordered range and at least one worker")
    prepare_available(a.raw,a.weekly,a.first,a.last,a.workers,a.wait_seconds)
    if not a.prepare_only:
        run(a.raw,a.weekly,a.out,a.first,a.last,a.workers)


if __name__=="__main__":
    main()
