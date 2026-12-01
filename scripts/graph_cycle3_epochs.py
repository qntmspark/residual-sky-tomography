"""Measure cross-epoch coherence after independent source-retained Poisson fits."""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from graph_cycle3_refit import atlas, graph_bank, grouping, spectra
from residual_sky.cycle3_stats import PoissonDesign
from residual_sky.graph_methods import bilinear


FAMILIES = ("base_min", "gamma_optimized_min")
OPERATORS = ("angular", "joint_gas")


def epoch_fit(path):
    counts, design, keep, names = atlas(path)
    design, _ = spectra(counts, design, names, "hadronic_bands")
    x = design[:, keep]
    y = counts[:, keep]
    solver = PoissonDesign(x.reshape(-1, x.shape[-1]))
    fit = solver.fit(y.ravel())
    expected = x @ fit.scale
    reference = np.sqrt(grouping(expected))
    return solver, fit.scale, y, expected, reference, keep, x


def cross_values(residuals, ops):
    first, second = residuals
    mean = np.mean(first * second, axis=1)
    cross = np.array([bilinear(first, operator, second) for operator in ops])
    return np.vstack((mean, cross))


def run(early, late, graphs, out, draws, families=FAMILIES):
    rng = np.random.default_rng(290621)
    out.mkdir(parents=True, exist_ok=True)
    result = {"draws": draws, "seed": 290621, "observables": ["pixel_product", *OPERATORS], "models": {},
              "scope": "The early and late photons are disjoint. Positive cross-power indicates repeatable "
                       "residual structure. Each simulation independently Poisson refits each period and "
                       "both gas spectra vary in four bands. Results are descriptive and conditioned on "
                       "two fixed physical families and one common source mask."}
    fig, axes = plt.subplots(1, 2, figsize=(8.7, 3.55), layout="constrained")
    for ax, family in zip(axes, families):
        epochs = [epoch_fit(path / f"{family}_full.fits") for path in (early, late)]
        np.testing.assert_array_equal(epochs[0][-2], epochs[1][-2])
        names, bank = graph_bank(graphs, {"retained": epochs[0][-2]})
        ops = [bank["retained"][names.index(key)] for key in OPERATORS]
        observed = cross_values([grouping(y - expected)/root
                                 for _, _, y, expected, root, _, _ in epochs], ops)
        null = []
        for _ in range(draws):
            residuals = []
            for solver, start, _, mean, root, _, design in epochs:
                y = rng.poisson(mean)
                result_fit = solver.fit(y.ravel(), start)
                predicted = design @ result_fit.scale
                residuals.append(grouping(y - predicted) / root)
            null.append(cross_values(residuals, ops))
        null = np.array(null)
        stats = {"observed_cross_power": observed.tolist(),
                 "conditional_null_mean": null.mean(axis=0).tolist(),
                 "conditional_null_p025_p975": np.quantile(null, [.025, .975], axis=0).tolist(),
                 "conditional_reference_sd_units": ((observed-null.mean(axis=0))/null.std(axis=0)).tolist()}
        result["models"][family] = stats
        use = np.asarray(stats["conditional_reference_sd_units"])
        for label, values, color in zip(result["observables"], use, ("#4b515a", "#427a8a", "#ad603e")):
            ax.plot(np.arange(4), values, ".-", label=label.replace("_", " "), color=color)
        ax.axhline(0., color="black", linewidth=.5)
        ax.set(title=family.replace("_", " "), xticks=np.arange(4),
               xticklabels=["3.16–10", "10–31.6", "31.6–100", "100–316"],
               xlabel="Reconstructed energy [GeV]")
    axes[0].set_ylabel("Cross-power in reference SD units")
    axes[0].legend(frameon=False, fontsize=8)
    fig.savefig(out / "cross_epoch_graphs.pdf")
    (out / "cross_epoch_graphs.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("early", "late", "graphs", "out"):
        parser.add_argument(f"--{name}", type=Path, required=True)
    parser.add_argument("--draws", type=int, default=192)
    parser.add_argument("--families", nargs=2, default=FAMILIES)
    args = parser.parse_args()
    run(args.early, args.late, args.graphs, args.out, args.draws, args.families)
