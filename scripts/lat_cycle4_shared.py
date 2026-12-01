"""Compare shared LAT response templates across disjoint and overlapping event selections."""

import argparse
import hashlib
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from lat_cycle4_production import QUARTILES, component_metrics, power
from lat_cycle4_schedule import SHARED, observations


COMPONENTS = (*SHARED, "catalog_extended", "catalog_point")


def open_counts(path):
    value = fits.getdata(path).astype(float)
    if np.any(~np.isfinite(value) | (value < 0)):
        raise ValueError(f"Invalid count array {path}")
    return value


def comparison(reference, other):
    result = component_metrics(other, reference)
    result["reference_counts"] = float(reference.sum())
    result["comparison_counts"] = float(other.sum())
    result["spectral_angular_power_reference"] = [power(band) for band in reference.reshape(4, 4, *reference.shape[1:]).sum(axis=1)]
    result["spectral_angular_power_comparison"] = [power(band) for band in other.reshape(4, 4, *other.shape[1:]).sum(axis=1)]
    return result


def run(args):
    production = args.cache / "cycle4"
    archive = args.cache / "cycle3" / "fold_lat262"
    obs = observations(args.cache)
    selected = {key: open_counts(obs[key][0] / "counts.fits")
                for key in ("SOURCE", *QUARTILES, "CLEAN")}
    total = sum(selected[key] for key in QUARTILES)
    if not np.array_equal(total, selected["SOURCE"]):
        raise ValueError("The four observed SOURCE PSF count cubes do not partition FRONT+BACK")
    out = {"source_event_count": int(total.sum()),
           "clean_event_count": int(selected["CLEAN"].sum()), "observed_psf_partition_exact": True,
           "templates": {},
           "scope": "Comparisons of separately folded count predictions with fixed physical inputs. "
                    "CLEAN and SOURCE have different selections. Count predictions can therefore differ."}
    for tag in COMPONENTS:
        path = archive / tag / "prediction.fits"
        reference = open_counts(path)
        quartiles = [open_counts(production / f"fold_{name}" / tag / "prediction.fits") for name in QUARTILES]
        clean = open_counts(production / "fold_CLEAN" / tag / "prediction.fits")
        records = {"source_prediction_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                   "sum_of_quartiles_vs_front_back": comparison(reference, sum(quartiles)),
                   "clean_vs_source": comparison(reference, clean)}
        updated = production / "fold_SOURCE" / tag / "prediction.fits"
        if updated.is_file():
            records["independent_source_refold_vs_archived"] = comparison(reference, open_counts(updated))
        out["templates"][tag] = records
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    run(parser.parse_args())
