"""Fit and export full-region and source-masked LAT predictions independently."""
import argparse
import json
from pathlib import Path

from astropy.io import fits
import numpy as np
from scipy.ndimage import binary_dilation

from fermi_cycle2_fit import fit_view, figures, open_inputs, summarize, write_atlas


def source_selection(design, names):
    """Freeze one mask from nominal source fractions in the reference design."""
    numerator = design[:12, :, :, [names.index("catalog_point"), names.index("catalog_extended")]]
    total = design[:12].sum(axis=(0, 3))
    fraction = np.divide(numerator.sum(axis=(0, 3)), total, out=np.zeros_like(total), where=total > 0)
    return ~binary_dilation(fraction > .60)


def independent_views(counts, design, spatial):
    if counts.shape != design.shape[:-1] or spatial.shape != counts.shape[1:]:
        raise ValueError("Fitting mask and count-template grids differ")
    retained = np.broadcast_to(spatial, counts.shape)
    whole = np.ones(counts.shape, dtype=bool)
    if not retained.any() or retained.all():
        raise ValueError("Expected nonempty retained and excluded source regions")
    fitted = {}
    for tag, keep in (("full", whole), ("masked", retained)):
        fit, prediction = fit_view(counts, design, keep)
        if np.any(prediction <= 0):
            raise ValueError(f"Nonpositive {tag} model prediction")
        fitted[tag] = (fit, prediction, keep)
    return fitted


def export_atlas(path, data, family, source_mask, tag, result):
    counts, design, names, header, bounds, gti, exposure = data
    fit, prediction, keep = result
    write_atlas(path, counts, design, prediction, names, header, bounds, gti, exposure,
                np.broadcast_to(source_mask, counts.shape), fit, family)
    with fits.open(path, mode="update", checksum=True) as h:
        h[0].header["FITVIEW"] = (tag, "Region whose counts optimized the fitted scales")
        h[0].header["RESIDOUT"] = (True, "Residuals outside FIT_KEEP are predictions only")
        h.append(fits.ImageHDU(keep[0].astype(np.uint8), name="FIT_KEEP"))
        axes = np.moveaxis(design, -1, 0).astype(np.float32)
        raw = fits.ImageHDU(axes, name="DESIGN")
        raw.header["BUNIT"] = "count"
        raw.header["COMMENT"] = "Nominal d(prediction)/d(scale). Order matches PARAMETERS."
        h.append(raw)
        for item in h:
            item.add_checksum()


def run(observation, folded, out, families, source_mask_atlas=None):
    out.mkdir(exist_ok=True, parents=True)
    report = {"evidence_type": "Paired likelihood fits to the same archival LAT observations",
              "observation": json.loads((observation / "observation.json").read_text()),
              "source_mask_reference": families[0] if source_mask_atlas is None else source_mask_atlas.name,
              "models": {}}
    source = None
    if source_mask_atlas is not None:
        source = fits.getdata(source_mask_atlas, "SOURCE_KEEP").astype(bool)
    for family in families:
        data = open_inputs(observation, folded, family)
        n, a, names, _, bounds, _, exposure = data
        if source is None:
            source = source_selection(a, names)
        views = independent_views(n, a, source)
        table = {}
        for tag, result in views.items():
            fit, prediction, fit_mask = result
            export_atlas(out / f"{family}_{tag}.fits", data, family, source, tag, result)
            masks = {"full": np.ones_like(fit_mask), "retained": np.broadcast_to(source, n.shape),
                     "excluded": np.broadcast_to(~source, n.shape)}
            table[tag] = {"fit_mask_voxels": int(fit_mask.sum())}
            for region, selection in masks.items():
                row = summarize(fit, names, n, prediction, selection)
                row.pop("nominal_component_counts_in_mask")
                table[tag][region] = row
        report["models"][family] = table
        if family == families[0]:
            best, mu, _ = views["full"]
            figures(out, n, mu, exposure, a, best.scale, names, bounds)
        d0 = table["full"]["retained"]["poisson_deviance_in_selected_voxels"]
        d1 = table["masked"]["retained"]["poisson_deviance_in_selected_voxels"]
        if d1 > d0 + 1e-5:
            raise RuntimeError("Masked fit failed to improve its own likelihood objective")
        print(family, f"retained deviance {d0:.4f} -> {d1:.4f}", flush=True)
    report["source_mask_retained_fraction"] = float(source.mean())
    (out / "lat_fits.json").write_text(json.dumps(report, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("observation", "folded", "out"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--families", nargs="+", required=True)
    parser.add_argument("--source-mask-atlas", type=Path)
    args = parser.parse_args()
    run(args.observation, args.folded, args.out, args.families, args.source_mask_atlas)


if __name__ == "__main__":
    main()
