"""Plot the executed WCDA foreground comparison without rebuilding spectra."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, NullFormatter, ScalarFormatter
import pandas as pd
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, required=True)
    args = parser.parse_args()
    src = args.results
    data = pd.read_csv(src/"lhaaso_wcda_spectrum.csv")
    models = pd.read_csv(src/"lhaaso_hermes_comparison.csv")
    fits = json.loads((src/"lhaaso_hermes_comparison.json").read_text(encoding="utf-8"))["models"]
    fig, axes = plt.subplots(2, 2, figsize=(8.7, 6.0), sharex=True, layout="constrained")
    for j, region in enumerate(("inner", "outer")):
        observed = data[data.region == region]
        ax, lower = axes[:, j]
        x = observed.mean_energy_TeV.to_numpy()
        scale = x**2.7
        yy = observed.flux.to_numpy()
        stat = observed[["stat_error_lower", "stat_error_upper"]].to_numpy().T
        systematic = observed.systematic_error.to_numpy()
        ax.errorbar(x, yy*scale, yerr=stat*scale, color="#182a39", marker="o", linewidth=0,
                    elinewidth=1.2, ms=3.5, capsize=2, label="WCDA statistical")
        ax.fill_between(x, (yy-systematic)*scale, (yy+systematic)*scale,
                        color="#9dc3ce", alpha=0.35)
        for model, color, label in (("base_min", "#b85d2e", "Base Min"),
                                    ("gamma_optimized_min", "#186f68", "Gamma-optimized Min")):
            prediction = models[(models.region == region) & (models.model == model)]
            assert np.array_equal(prediction.energy_TeV.to_numpy(), x)
            nominal = prediction.total.to_numpy()
            fitted = nominal * fits[model]["regions"][region]["0.0"]["normalization"]
            ax.plot(x, nominal*scale, color=color, linewidth=1.4, label=label)
            lower.plot(x, (yy-fitted)/np.hypot(stat.mean(axis=0), systematic), "o-",
                       markersize=3, color=color, linewidth=1.15)
        ax.set(xscale="log", yscale="log", title=f"{region.capitalize()} Galactic plane")
        lower.axhline(0, color="#74848a", linestyle=":", linewidth=1)
        lower.set(xscale="log", xlim=(1, 25), xlabel="Tabulated mean energy (TeV)")
        lower.xaxis.set_major_locator(FixedLocator([1, 2, 5, 10, 20]))
        lower.xaxis.set_major_formatter(ScalarFormatter())
        lower.xaxis.set_minor_formatter(NullFormatter())
    axes[0, 0].set_ylabel(r"$E^{2.7}d\Phi/dE$ (TeV$^{1.7}$ cm$^{-2}$ s$^{-1}$ sr$^{-1}$)")
    axes[1, 0].set_ylabel("Scaled-model residual (σ)")
    axes[0, 0].legend(frameon=False, fontsize=8)
    fig.savefig(src/"lhaaso_hermes_comparison.pdf")


if __name__ == "__main__":
    main()
