"""Compare the fitted LAT benchmark and export signed benchmark residuals."""

import argparse
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import numpy as np
from astropy.io import fits

from residual_sky.residuals import poisson_residuals


ANCHORS = ("4FGL J1229.0+0202", "4FGL J1256.1-0547", "gll_iem_v07", "iso_P8R3_SOURCE_V2_v1")
RELATIVE_PARAMETER_TOLERANCE = 0.03


def fitted_values(path):
    tree = ET.parse(path)
    return {src.get("name"): {p.get("name"): float(p.get("value"))*float(p.get("scale"))
                             for p in src.findall("spectrum/parameter") if p.get("free") == "1"}
            for src in tree.findall("source") if src.get("name") in ANCHORS}


def fit_log(path):
    log = path.read_text(encoding="utf-8", errors="replace")
    convergence = re.findall(r"(?im)^.*(?:converg|fitter returned|fit status).*$", log)
    likelihood = re.findall(r"(?m)^-log\(Likelihood\):\s*([0-9.eE+-]+)", log)
    if not convergence or len(likelihood) != 1:
        raise ValueError("Run log must contain a fit diagnostic and one final likelihood")
    return {"fit_diagnostics": convergence, "negative_log_likelihood": float(likelihood[0]),
            "energy_ranges_with_fit_warnings_MeV": re.findall(r"Fit may be bad in range \[([^\]]+)\]", log)}


def residual_maps(data, model, destination):
    with fits.open(data) as observed, fits.open(model) as predicted:
        n, mu = observed[0].data, predicted[0].data
        if n.ndim != 3 or n.shape != mu.shape:
            raise ValueError("Benchmark count and model cubes must share the same three-dimensional grid")
        for axis in (1, 2):
            for keyword in ("CTYPE", "CRVAL", "CRPIX", "CDELT"):
                key = f"{keyword}{axis}"
                if observed[0].header[key] != predicted[0].header[key]:
                    raise ValueError(f"Inconsistent benchmark map geometry at {key}")
        products = poisson_residuals(n, mu)
        header = fits.Header({key: predicted[0].header[key] for key in predicted[0].header
                              if key.startswith(("CTYPE", "CRPIX", "CRVAL", "CDELT", "CUNIT", "CROT"))})
        header["BUNIT"] = "count"
        header["COMMENT"] = "Fermi 3C 279 point-source benchmark count residual, 100 MeV to 500 GeV."
        output = [fits.PrimaryHDU(products["difference"].astype(np.float32), header),
                  fits.ImageHDU(n.astype(np.int32), header, name="COUNTS"),
                  fits.ImageHDU(mu.astype(np.float32), header, name="PREDICTION")]
        header["BUNIT"] = "1"
        for name in ("pearson", "deviance", "valid"):
            output.append(fits.ImageHDU(products[name].astype(np.uint8 if name == "valid" else np.float32),
                                        header, name=name.upper()))
        output.append(observed["EBOUNDS"].copy())
        fits.HDUList(output).writeto(destination, overwrite=True, checksum=True)
        return {"shape": list(n.shape), "observed_counts": int(n.sum()),
                "predicted_counts": float(mu.sum(dtype=np.float64)),
                "valid_bins": int(products["valid"].sum())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    reference = fitted_values(args.archive/"3C279_binned_output.xml")
    values = fitted_values(args.run/"benchmark_refitted.xml")
    nominal = fit_log(args.run/"gtlike.log")
    perturbed = fit_log(args.run/"perturbed_gtlike.log")
    perturbed_values = fitted_values(args.run/"benchmark_perturbed_result.xml")
    differences = [abs((perturbed_values[s][p] - value) / value)
                   for s, params in values.items() for p, value in params.items() if value]
    comparisons, outside_tolerance = {}, []
    for source, params in values.items():
        comparisons[source] = {}
        for name, value in params.items():
            archived = reference[source][name]
            delta = value - archived
            fraction = delta / archived if archived else None
            comparisons[source][name] = {"fit": value, "archived_fit": archived,
                                         "delta": delta, "fractional_delta": fraction}
            if fraction is not None and abs(fraction) > RELATIVE_PARAMETER_TOLERANCE:
                outside_tolerance.append(f"{source} {name}")
    measures = residual_maps(args.archive/"3C279_binned_ccube.fits",
                             args.run/"benchmark_prediction.fits", args.out/"fermi_3c279_residual.fits")
    fitted_keys = {(source, p) for source, params in values.items() for p in params}
    reference_keys = {(source, p) for source, params in reference.items() for p in params}
    result = {"evidence_type": "FSSC point-source binned fit benchmark",
              "fit_configuration": "Fermitools 2.5.1; CALDB with archived response selection; no energy dispersion; initialized at downloadable fitted XML",
              **nominal,
              "perturbed_start": {**perturbed, "maximum_relative_anchor_change": max(differences),
                                  "delta_negative_log_likelihood": (
                                      perturbed["negative_log_likelihood"] - nominal["negative_log_likelihood"])},
              "parameters": comparisons, "residual_map": measures,
              "anchor_relative_tolerance": RELATIVE_PARAMETER_TOLERANCE,
              "anchors_outside_tolerance": outside_tolerance,
              "archived_anchor_parameters_within_tolerance": bool(
                  fitted_keys and fitted_keys == reference_keys and not outside_tolerance)}
    (args.out/"fermi_fit_benchmark.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
