"""Acquire version-pinned Fermi LAT weekly data with a resumable SHA-256 ledger."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

from acquire import fetch

ARCHIVE = "https://heasarc.gsfc.nasa.gov/FTP/fermi/data/lat/weekly"


def objects(first, last):
    for week in range(first, last + 1):
        yield week, "photon", f"lat_photon_weekly_w{week:03d}_p305_v001.fits"
        yield week, "spacecraft", f"lat_spacecraft_weekly_w{week:03d}_p310_v001.fits"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--first", type=int, required=True)
    parser.add_argument("--last", type=int, required=True)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()
    if not 9 <= args.first <= args.last or args.workers < 1:
        parser.error("Expected ordered science weeks and at least one worker")
    args.cache.mkdir(parents=True, exist_ok=True)
    ledger = args.cache / f"lat_weeks_{args.first:03d}_{args.last:03d}.json"
    previous = {r["file"]:r for r in json.loads(ledger.read_text())} if ledger.exists() else {}
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        jobs = []
        for week, kind, filename in objects(args.first, args.last):
            prior = previous.get(filename, {})
            future = executor.submit(fetch, f"{ARCHIVE}/{kind}/{filename}", args.cache/filename,
                                     prior.get("sha256"), "sha256", prior.get("bytes"))
            jobs.append((week, kind, future))
        records = []
        for week, kind, future in jobs:
            records.append({"week": week, "kind": kind, **future.result()})
            checkpoint = {**previous, **{entry["file"]: entry for entry in records}}
            temp = ledger.with_suffix(".tmp")
            temp.write_text(json.dumps(list(checkpoint.values()), indent=2) + "\n", encoding="utf-8")
            temp.replace(ledger)


if __name__ == "__main__":
    main()
