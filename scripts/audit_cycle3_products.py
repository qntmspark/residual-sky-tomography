"""Verify Cycle 3 atlas arithmetic and write the checksummed deliverable ledger."""

import argparse
import hashlib
import json
from pathlib import Path

from astropy.io import fits
import numpy as np

from audit_cycle2_products import digest


PERIODS = {
    "lat104": 390096, "lat104_original": 390096, "lat104_xco": 390096,
    "lat158_late": 556607, "lat262": 946703, "lat262_calibrated": 946703,
}


def inspect_atlas(path, view, photons):
    with fits.open(path) as h:
        h.verify("exception")
        for layer in h:
            if layer.verify_checksum() != 1 or layer.verify_datasum() != 1:
                raise ValueError(f"Invalid extension checksum in {path} {layer.name}")
        counts = h[0].data
        expectation = h["PREDICTION"].data.astype(float)
        keep = h["SOURCE_KEEP"].data.astype(bool)
        fit = h["FIT_KEEP"].data.astype(bool)
        if (counts.shape != (16, 24, 180) or counts.sum() != photons
                or not np.all(np.isfinite(expectation) & (expectation > 0))
                or h[0].header["FITVIEW"] != view
                or keep.all() or not keep.any()):
            raise ValueError(f"Invalid detector counts or mask in {path}")
        np.testing.assert_array_equal(fit, keep if view == "masked" else np.ones_like(keep))
        design = h["DESIGN"].data.astype(float)
        scale = h["PARAMETERS"].data["SCALE"]
        np.testing.assert_allclose(np.einsum("k,k...->...", scale, design),
                                   expectation, rtol=3e-6, atol=2e-6)
        components = np.stack([h[n].data for n in h["PARAMETERS"].data["COMPONENT"]]).astype(float)
        np.testing.assert_allclose(components, design * scale[:, None, None, None], rtol=3e-6, atol=2e-6)
        residual = counts - expectation
        np.testing.assert_allclose(h["SIGNED_COUNT"].data, residual, rtol=3e-5, atol=.002)
        np.testing.assert_allclose(h["PEARSON"].data, residual/np.sqrt(expectation),
                                   rtol=1e-4, atol=2e-4)
        if not np.all(np.isfinite(h["DEVIANCE"].data)):
            raise ValueError(f"Nonfinite deviance residual in {path}")
        return counts.copy(), keep


def git_text_digest(path):
    if path.suffix.lower() in {".json", ".md", ".csv", ".log", ".tex", ".txt"}:
        return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    return digest(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--native-emission", type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    products = root / "results/cycle3"
    counts = {}
    all_mask = fits.getdata(products / "lat104/base_min_full.fits", "SOURCE_KEEP").astype(bool)
    checked = {"atlas_files": 0, "emission_run_recipes": 0, "native_emission_fits": 0}
    for name, photons in PERIODS.items():
        path = products / name
        report = json.loads((path / "lat_fits.json").read_text())
        assert sum(report["observation"]["counts_by_energy"]) == photons
        for family, views in report["models"].items():
            for view in ("full", "masked"):
                n, mask = inspect_atlas(path / f"{family}_{view}.fits", view, photons)
                np.testing.assert_array_equal(mask, all_mask)
                np.testing.assert_array_equal(n, counts.setdefault(name, n))
                checked["atlas_files"] += 1
            to_dev = "poisson_deviance_in_selected_voxels"
            assert views["masked"]["retained"][to_dev] <= views["full"]["retained"][to_dev] + 1e-5
    np.testing.assert_array_equal(counts["lat104"] + counts["lat158_late"], counts["lat262"])
    np.testing.assert_array_equal(counts["lat262"], counts["lat262_calibrated"])
    checked["exact_epoch_pixel_addition"] = True
    prior = json.loads((root / "data/manifests/cycle2-derived-products.json").read_text())
    for row in prior["products"]:
        if git_text_digest(root / row["file"]) != row["sha256"]:
            raise ValueError(f"Cycle 2 product changed: {row['file']}")
    checked["verified_cycle2_products"] = len(prior["products"])
    for summary in sorted((products / "emission").glob("*/emission_summary.json")):
        checked["emission_run_recipes"] += 1
        recipe = json.loads(summary.read_text())
        if args.native_emission:
            for channel in recipe["channels"].values():
                path = args.native_emission / summary.parent.name / channel["file"]
                if digest(path) != channel["sha256"]:
                    raise ValueError(f"Native radiation product mismatch: {path}")
                checked["native_emission_fits"] += 1
    files = sorted([
        *[path for path in products.rglob("*") if path.is_file()],
        root / "data/manifests/lat_weeks_114_269.json",
        root / "data/manifests/lat_weeks_270_271.json",
        root / "manuscript/cycle3.pdf",
    ])
    rows = []
    for path in files:
        raw_size = path.stat().st_size
        if path.suffix.lower() in {".json", ".md", ".csv", ".log", ".tex", ".txt"}:
            raw_size = len(path.read_bytes().replace(b"\r\n", b"\n"))
        rows.append({"file": path.relative_to(root).as_posix(),
                     "bytes": raw_size, "sha256": git_text_digest(path)})
    target = root / "data/manifests/cycle3-derived-products.json"
    target.write_text(json.dumps({"verification": checked, "products": rows}, indent=2) + "\n")
    print({**checked, "checksummed_products": len(rows)})


if __name__ == "__main__":
    main()
