"""Read LHAASO KM2A supplemental tables and fit measurement-level spectra."""
import argparse
import csv
import html
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter
import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares

from acquire import fetch


URL = "https://arxiv.org/html/2305.05372v2"
WCDA_URL = "https://arxiv.org/html/2411.16021v2"
REGIONS = {"inner": "Sx1.T2.2", "outer": "Sx1.T3.2"}
PIVOT_TEV = 30.0
UNIT = "TeV^-1 cm^-2 s^-1 sr^-1"


def flux_rows(document, table_id, mode):
    expression = rf'<table id="{re.escape(table_id)}"[^>]*>(.*?)</table>'
    body = re.search(expression, document, flags=re.S)
    if body is None:
        raise ValueError(f"Missing arXiv table {table_id}")
    rows = []
    for row in re.findall(r"<tr [^>]*>(.*?)</tr>", body[1], flags=re.S):
        cells = re.findall(r"<t[dh] [^>]*>(.*?)</t[dh]>", row, flags=re.S)
        if len(cells) != (3 if mode == "km2a" else 2):
            continue
        if mode == "km2a":
            loge = re.fullmatch(r"([\d.]+)\s*[-–]\s*([\d.]+)", cells[0].strip())
            if loge is None:
                continue
            energy = (*map(float, loge.groups()), float(cells[1]))
        else:
            if re.fullmatch(r"[\d.]+", cells[0].strip()) is None:
                continue
            energy = (np.nan, np.nan, float(cells[0]))
        math = re.search(r'alttext="([^"]+)"', cells[-1])
        value = html.unescape(math[1]).replace(" ", "")
        fields = re.fullmatch(r"\(([\d.]+)(?:\\pm([\d.]+)|\^\{\+([\d.]+)\}_\{\-([\d.]+)\})"
                              r"\\pm([\d.]+)\)\\times10\^\{?(-?\d+)\}?", value)
        if fields is None:
            raise ValueError(f"Unhandled flux row {value}")
        flux, symmetric, upper, lower, sys, exponent = fields.groups()
        scaling = 10**float(exponent)
        stat_lower = float(symmetric or lower)
        stat_upper = float(symmetric or upper)
        rows.append((*energy, scaling*float(flux),
                     scaling*stat_lower, scaling*stat_upper, scaling*float(sys)))
    expected_rows = dict(zip(REGIONS.values(), (10, 5) if mode == "km2a" else (14, 12)))
    if len(rows) != expected_rows[table_id]:
        raise ValueError(f"Unexpected number of rows in {table_id}")
    data = np.array(rows)
    return data if mode == "km2a" else data[data[:, 2] < 25]


def profile(rows, correlation, pivot):
    log_ratio = np.log(rows[:, 2] / pivot)
    measured, stat_lower, stat_upper, sys = rows[:, 3:].T * 1e14
    stat = (stat_lower + stat_upper)/2
    covariance = np.diag(stat**2 + (1-correlation)*sys**2) + correlation*np.outer(sys, sys)
    factor = cholesky(covariance, lower=True)

    def residual(params):
        fitted = np.exp(params[0]-params[1]*log_ratio)
        return solve_triangular(factor, measured-fitted, lower=True)

    solution = least_squares(residual, [np.log(5), 3], bounds=([-30, 1], [30, 5]),
                             ftol=1e-12, xtol=1e-12, gtol=1e-12)
    if not solution.success:
        raise RuntimeError(solution.message)
    param_cov = np.linalg.inv(solution.jac.T @ solution.jac)
    return {
        "index": solution.x[1], "index_curvature_error": np.sqrt(param_cov[1, 1]),
        "differential_flux_at_pivot": np.exp(solution.x[0])*1e-14,
        "relative_flux_curvature_error": np.sqrt(param_cov[0, 0]),
        "chi2": 2*solution.cost, "nominal_dof": len(rows)-2,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--mode", choices=("km2a", "wcda"), default="km2a")
    args = parser.parse_args()
    is_km2a = args.mode == "km2a"
    pivot = PIVOT_TEV if is_km2a else 5.0
    prefix = f"lhaaso_{args.mode}_spectrum"
    path = args.cache / "lhaaso" / f"{args.mode}-v2.html"
    source = fetch(URL if is_km2a else WCDA_URL, path)
    doc = path.read_text(encoding="utf-8")
    args.out.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.6), sharey=True, layout="constrained")
    results = {"evidence_type": "observational published-measurement fit",
               "source": source, "source_doi": f"10.1103/PhysRevLett.{ '131.151001' if is_km2a else '134.081002'}",
               "differential_flux_unit": UNIT, "pivot_TeV": pivot, "regions": {}}
    with (args.out / f"{prefix}.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(["region", "log10_rec_energy_min_TeV", "log10_rec_energy_max_TeV",
                        "mean_energy_TeV", "flux", "stat_error_lower",
                        "stat_error_upper", "systematic_error"])
        for ax, (region, table_id) in zip(axes, REGIONS.items()):
            rows = flux_rows(doc, table_id, args.mode)
            # The release gives marginal uncertainties; these are sensitivity assumptions.
            fits = {str(r): profile(rows, r, pivot) for r in (0.0, 0.5, 1.0)}
            results["regions"][region] = {"points": len(rows), "fits_by_systematic_correlation": fits}
            writer.writerows([region, *[None if np.isnan(value) else value for value in row]] for row in rows)
            e, f, slow, sup, systematic = rows[:, 2:].T
            scale = e**2.7
            ax.fill_between(e, (f-systematic)*scale, (f+systematic)*scale,
                            color="#2b7a78", alpha=0.22, label="Published systematic")
            ax.errorbar(e, f*scale, yerr=[slow*scale, sup*scale], fmt="o", color="#164d64", ms=3,
                        capsize=2, label="Published statistical")
            energy = np.geomspace(e.min(), e.max(), 150)
            model = fits["0.0"]
            prediction = model["differential_flux_at_pivot"] * (energy/pivot)**(-model["index"])
            ax.plot(energy, prediction*energy**2.7, color="#ad502b", label="Power law")
            ax.set(xscale="log", yscale="log", xlabel="Tabulated mean energy (TeV)",
                   title=f"{region.capitalize()} Galactic plane")
            ticks = [10, 30, 100, 300, 1000] if is_km2a else [1, 2, 5, 10, 20]
            ax.set_xlim((10, 1000) if is_km2a else (1, 25))
            ax.xaxis.set_major_locator(FixedLocator(ticks))
            ax.xaxis.set_major_formatter(ScalarFormatter())
            ax.xaxis.set_minor_formatter(NullFormatter())
    axes[0].set_ylabel(r"$E^{2.7}d\Phi/dE$ (TeV$^{1.7}$ cm$^{-2}$ s$^{-1}$ sr$^{-1}$)")
    axes[0].legend(frameon=False, fontsize=8)
    fig.savefig(args.out / f"{prefix}.pdf")
    (args.out / f"{prefix}.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
