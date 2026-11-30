"""Extract the H and He numerical measurements from Cummings et al. (2016)."""
import argparse
import csv
import hashlib
from pathlib import Path

import pymupdf


def extract(pdf, target):
    with pdf.open("rb") as source:
        digest = hashlib.file_digest(source, "md5").hexdigest()
    if digest != "2660019c2698a4b7e1f4edaa6f39cbee":
        raise ValueError("Unexpected Voyager PDF edition. Use CaltechAUTHORS record x1p9k-0bq51.")
    with pymupdf.open(pdf) as source:
        page = source[11].get_text()
    target.mkdir(parents=True, exist_ok=True)
    for table, name, count in ((7, "proton", 15), (8, "helium", 16)):
        body = page.split(f"Table {table}\n", 1)[1].split("Note.", 1)[0]
        lines = body.translate(str.maketrans({"−": "-"})).splitlines()
        start = next(i for i, line in enumerate(lines) if line.strip() == "3.0")
        numbers = [float(x) for x in lines[start:]]
        if len(numbers) != count * 8:
            raise ValueError(f"Unexpected number of cells in Table {table}")
        with (target / f"voyager_{name}.csv").open("w", newline="") as destination:
            out = csv.writer(destination)
            out.writerow(["T_min_MeV_per_nucleon", "T_max_MeV_per_nucleon", "T_plot_MeV_per_nucleon",
                          "J_per_MeV_m2_s_sr", "J_stat_pointwise", "J_absolute",
                          "counts", "telescope"])
            out.writerows(numbers[i:i+8] for i in range(0, len(numbers), 8))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    extract(args.pdf, args.destination)
