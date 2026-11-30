"""Compare the fitted LAT benchmark and export signed benchmark residuals."""

import argparse
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import re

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


def residual_maps(data, model, destination):
    with fits.open(data) as observed, fits.open(model) as predicted:
        n, mu = observed[0].data, predicted[0].data
        if n.ndim==3 and mu.ndim==2:
            n = n.sum(axis=0)
        assert n.shape == mu.shape
        for axis in (1,2):
            for keyword in ("CTYPE", "CRVAL", "CRPIX", "CDELT"):
                key = f"{keyword}{axis}"
                assert observed[0].header[key] == predicted[0].header[key]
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
            output.append(fits.ImageHDU(products[name].astype(np.uint8 if name=="valid" else np.float32),
                                        header, name=name.upper()))
        if mu.ndim == 3:
            output.append(observed["EBOUNDS"].copy())
        fits.HDUList(output).writeto(destination, overwrite=True, checksum=True)
        return {"shape": list(n.shape), "observed_counts": int(n.sum()), "predicted_counts": float(mu.sum()),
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
    log = (args.run/"gtlike.log").read_text(encoding="utf-8", errors="replace")
    convergence = re.findall(r"(?im)^.*(?:converg|fitter returned|fit status).*$", log)
    comparisons = {}
    for source, params in values.items():
        comparisons[source] = {name: {"fit": value, "archived_fit": reference[source][name],
                                      "delta": value-reference[source][name]}
                               for name, value in params.items()}
    measures = residual_maps(args.archive/"3C279_binned_ccube.fits",
                             args.run/"benchmark_prediction.fits", args.out/"fermi_3c279_residual.fits")
    fitted_keys = {(source, p) for source, params in values.items() for p in params}
    reference_keys = {(source, p) for source, params in reference.items() for p in params}
    relative_differences = [abs(row["delta"] / row["archived_fit"]) for params in comparisons.values()
                            for row in params.values() if row["archived_fit"] != 0]
    result = {"evidence_type": "FSSC point-source binned fit benchmark",
              "fit_diagnostics": convergence, "parameters": comparisons, "residual_map": measures,
              "anchor_relative_tolerance": RELATIVE_PARAMETER_TOLERANCE,
              "archived_anchor_parameters_within_tolerance": bool(
                  fitted_keys == reference_keys and relative_differences
                  and max(relative_differences)<=RELATIVE_PARAMETER_TOLERANCE)}
    (args.out/"fermi_fit_benchmark.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
