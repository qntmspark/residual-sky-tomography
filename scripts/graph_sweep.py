"""Stress-test graph and matched score power over signal strength and angular response."""

import argparse
import itertools
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from graph_pilot import run


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--sweep", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    base = json.loads(args.base.read_text(encoding="utf-8"))
    options = json.loads(args.sweep.read_text(encoding="utf-8"))
    scenarios = ("source", "transport", "halo")
    fig, axes = plt.subplots(2, 3, figsize=(9.3, 5.2), sharex=True, sharey=True, layout="constrained")
    axes = np.atleast_2d(axes)
    results = []
    settings = itertools.product(options["psf_degrees"], options["signal_fractions"])
    for i, (psf, fraction) in enumerate(settings):
        config = {**base, **{name: options[name] for name in
                             ("training_trials", "calibration_trials", "test_trials_per_scenario")},
                  "psf_degrees": psf, "signal_fraction_of_baseline": fraction,
                  "simulation_seed": options["simulation_seed"]+i}
        results.append(run(config))
        print(f"PSF sigma={psf} deg, injected fraction={fraction}", flush=True)
    for i, psf in enumerate(options["psf_degrees"]):
        same = [item for item in results if item["config"]["psf_degrees"] == psf]
        for j, scenario in enumerate(scenarios):
            ax = axes[i, j]
            for k, (color, label) in enumerate(zip(("#608298", "#166c61", "#b4582c"),
                                                    ("Angular graph", "Physical graphs", "Matched scores"))):
                x = np.asarray(options["signal_fractions"])*100
                y = np.array([item["held_out"][scenario]["fraction_rejected"][k] for item in same])
                interval = np.array([item["held_out"][scenario]["wilson_interval_95pct"][k] for item in same])
                ax.errorbar(x, y, yerr=[y-interval[:, 0], interval[:, 1]-y], fmt="o-", ms=3,
                            linewidth=1.1, capsize=2, label=label, color=color)
            ax.axhline(0.05, color="#7a8586", linestyle=":", linewidth=1)
            ax.set(ylim=(0,1.04))
            if i == 0:
                ax.set_title(scenario.capitalize())
            if j == 0:
                ax.set_ylabel(f"Rejection fraction\nPSF $\\sigma$ = {psf:g}°")
            if i == 1:
                ax.set_xlabel("Injected counts relative to baseline (%)")
    axes[0, 0].legend(frameon=False, fontsize=7)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out/"graph_sweep.json").write_text(json.dumps(results, indent=2)+"\n", encoding="utf-8")
    fig.savefig(args.out/"graph_sweep.pdf")


if __name__ == "__main__":
    main()
