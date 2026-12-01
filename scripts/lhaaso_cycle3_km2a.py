"""Project HERMES hadronic spectra through the published KM2A source mask."""

import argparse
import hashlib
import json
from pathlib import Path
import tarfile

from astropy import units as u
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid

from hermes_lhaaso import fit_scale, sky_weights


MASK_URL = "https://arxiv.org/src/2305.05372v2"
MASK_SHA256 = "9dbb374e16f14a6c925f4402a149cd2d30e3694a7650cad7ad591b3127366ce1"
CASES = {
    "base_public_input": ("Conventional", "#127672"),
    "radial_published_parameters": ("Radial", "#a65327"),
}


def log_interp(energy, axis, flux):
    return np.exp(np.interp(np.log(energy), np.log(axis), np.log(flux)))


def bin_average(lower, upper, axis, flux):
    """Average intensity over a top-hat in linear energy."""
    if not axis[0] <= lower < upper <= axis[-1]:
        raise ValueError("The full bin must be inside the predicted energy range")
    samples = np.geomspace(lower, upper, 257)
    return trapezoid(log_interp(samples, axis, flux), samples) / (upper - lower)


def read_map(path):
    with fits.open(path, checksum=True) as hdus:
        axis = (np.array([layer.header["ENERGY"] for layer in hdus[1:]]) * u.J).to_value(u.TeV)
        nside = hdus[1].header["NSIDE"]
        for layer in hdus[1:]:
            if (layer.header["ORDERING"], layer.header["COORDSYS"], layer.header["TUNIT1"]) != (
                "RING", "G", "GeV^-1 m^-2 s^-1 sr^-1"
            ) or layer.header["NSIDE"] != nside:
                raise ValueError("Expected Galactic RING maps in HERMES units")
        maps = np.stack([layer.data.field(0) for layer in hdus[1:]]).astype(float)
    if not np.all(np.diff(axis) > 0) or not np.all(np.isfinite(maps) & (maps >= 0)):
        raise ValueError("Invalid HERMES spectrum")
    return axis, maps, nside


def run(physical, table_path, archive_path, out):
    if hashlib.sha256(archive_path.read_bytes()).hexdigest() != MASK_SHA256:
        raise ValueError("KM2A arXiv source archive checksum differs from the verified release")
    with tarfile.open(archive_path, "r:gz") as archive:
        mask_body = archive.extractfile("anc/mask.txt").read()
    mask = np.loadtxt(mask_body.splitlines())
    table = pd.read_csv(table_path)
    report = {
        "source": MASK_URL,
        "publication": "https://doi.org/10.1103/PhysRevLett.131.151001",
        "source_archive_sha256": MASK_SHA256,
        "mask_sha256": hashlib.sha256(mask_body).hexdigest(),
        "published_spectrum_sha256": hashlib.sha256(table_path.read_bytes()).hexdigest(),
        "mask_circles": len(mask),
        "sampling_nside": 512,
        "models": {},
        "scope": (
            "Equal-solid-angle projection through the reported regions and resolved-source mask. "
            "The reconstructed bin edges define a geometric top-hat sensitivity only. "
            "The native HERMES spectra constrain which bins are evaluated. "
            "KM2A exposure, migration, survey covariance and additional emission components are absent."
        ),
    }
    out.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(8.9, 3.65), layout="constrained")
    rows = []
    weights_by_nside = {}
    for model, (label, color) in CASES.items():
        path = physical / f"{model}_high_gamma.fits"
        axis, maps, nside = read_map(path)
        if nside not in weights_by_nside:
            weights_by_nside[nside] = sky_weights(mask, nside, 512)
        weights, coverage = weights_by_nside[nside]
        run_record = {
            "source_map_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "model_energy_TeV": axis.tolist(),
            "native_nside": nside,
            "mask_coverage": coverage,
            "regions": {},
        }
        report["models"][model] = run_record
        for ax, (region, observed) in zip(axes, table.groupby("region", sort=False)):
            true_spectrum = (maps @ weights[region]) * 0.1
            if np.any(true_spectrum <= 0):
                raise ValueError("Regional intensity must be positive")
            effective = observed.mean_energy_TeV.to_numpy()
            supported = observed.mean_energy_TeV.between(axis[0], axis[-1])
            lo = np.power(10, observed.log10_rec_energy_min_TeV)
            hi = np.power(10, observed.log10_rec_energy_max_TeV)
            integrated = lo.ge(axis[0]) & hi.le(axis[-1])
            prediction = log_interp(effective[supported], axis, true_spectrum)
            averaged = np.array([
                bin_average(a, b, axis, true_spectrum)
                for a, b in zip(lo[integrated], hi[integrated])
            ])
            fits_effective = {
                str(rho): fit_scale(observed[supported], prediction, rho)
                for rho in (0., .5, 1.)
            }
            record = {
                "effective_energy_bins": int(supported.sum()),
                "complete_geometric_bins": int(integrated.sum()),
                "effective_energy_fit": fits_effective,
                "top_hat_fit": {
                    str(rho): fit_scale(observed[integrated], averaged, rho)
                    for rho in (0., .5, 1.)
                },
                "largest_fractional_bin_averaging_change": float(np.max(np.abs(
                    averaged / log_interp(effective[integrated], axis, true_spectrum) - 1
                ))),
            }
            run_record["regions"][region] = record
            predicted_rows = observed.assign(model=model, predicted_at_effective_energy=np.nan,
                                             predicted_top_hat_mean=np.nan)
            predicted_rows.loc[supported, "predicted_at_effective_energy"] = prediction
            predicted_rows.loc[integrated, "predicted_top_hat_mean"] = averaged
            rows.append(predicted_rows)
            energy_plot = np.geomspace(max(10, axis[0]), axis[-1], 150)
            ax.plot(energy_plot, energy_plot**2 * log_interp(energy_plot, axis, true_spectrum),
                    color=color, label=label)
            ax.plot(effective[supported], effective[supported]**2 * prediction *
                    fits_effective["0.5"]["normalization"], color=color, linestyle="--")
    for ax, (region, observed) in zip(axes, table.groupby("region", sort=False)):
        effective = observed.mean_energy_TeV.to_numpy()
        errors = np.array([
            np.hypot(observed[k], observed.systematic_error) * effective**2
            for k in ("stat_error_lower", "stat_error_upper")
        ])
        ax.errorbar(effective, observed.flux * effective**2, yerr=errors, fmt=".",
                    color="#212832", label="KM2A", capsize=2, zorder=5)
        ax.set(xscale="log", yscale="log", xlabel="Energy [TeV]",
               title=f"{region.title()} Galactic plane")
        ax.set_xlim(9, 970)
    axes[0].set_ylabel(r"$E^2 I$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    axes[0].legend(frameon=False, fontsize=8)
    fig.savefig(out / "km2a_geometry.pdf")
    pd.concat(rows).to_csv(out / "km2a_geometry.csv", index=False)
    (out / "km2a_geometry.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("physical", "table", "archive", "out"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args()
    run(args.physical, args.table, args.archive, args.out)
