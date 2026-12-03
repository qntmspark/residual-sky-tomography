"""Render the supplemental numerical refinement and nuclear-validation diagnostics."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from plot_final_figures import BLUE, DARK, ENERGY_NAMES, RED, map_panel, panel, read


def nuclear(a):
    data = read(a.current / "nuclei/nuclear_ensemble.json")
    knee = read(a.current / "nuclei/nuclear_knee_shape.json")
    fig, axes = plt.subplots(3, 2, figsize=(7.25, 7.15), layout="constrained")
    baseline = data["baseline"]
    alternatives = data["repropagated_ensemble"]
    colors = {"calet": DARK, "dampe": "#71639c", "cream3": "#70773d", "lhaaso": RED}
    markers = {"calet": "o", "dampe": "s", "cream3": "v", "lhaaso": "D"}
    for q, species in enumerate(("proton", "helium")):
        top, ratio = axes[0, q], axes[1, q]
        for key, row in baseline["conventional"]["comparisons"].items():
            if not key.endswith("/" + species):
                continue
            source = key.split("_")[0].split("/")[0]
            c = colors[source]
            energy = np.asarray(row["energy_GeV"])
            measured = np.asarray(row["measured"])
            error = np.asarray(row["reported_uncertainty"])
            top.errorbar(
                energy,
                energy**2.7 * measured,
                yerr=energy**2.7 * error,
                color=c,
                fmt=markers[source],
                ms=3,
                lw=0.6,
                label=source.upper(),
            )
            if source == "dampe":
                train = np.asarray(
                    data["source_plans"]["conventional"][species]["training_mask"],
                    dtype=bool,
                )
                if len(train) == len(energy):
                    top.scatter(
                        energy[~train],
                        (energy**2.7 * measured)[~train],
                        facecolor="white",
                        edgecolor=c,
                        s=10,
                        zorder=5,
                    )
            for label, model, color in (
                ("conventional", "conventional", BLUE),
                ("radial", "radial", RED),
            ):
                current = np.asarray(baseline[model]["comparisons"][key]["model"])
                top.plot(energy, current * energy**2.7, color=color, lw=0.9)
                ratio.plot(
                    energy, current / measured, ".-", color=color, lw=0.8, ms=2.4
                )
                variants = np.array(
                    [
                        v["comparisons"][key]["model"]
                        for name, v in alternatives.items()
                        if name.startswith(model + "_")
                    ]
                )
                ratio.fill_between(
                    energy,
                    variants.min(axis=0) / measured,
                    variants.max(axis=0) / measured,
                    color=color,
                    alpha=0.17,
                    lw=0,
                )
        top.legend(frameon=False, ncols=2, fontsize=6)
        top.set(xscale="log", yscale="log")
        ratio.set(
            xscale="log",
            xlabel="Kinetic energy per particle [GeV]",
            ylabel="Model / measurement",
        )
        ratio.axhline(1.0, color=DARK, ls=":", lw=0.7)
        panel(top, "ab"[q], species.capitalize() + " direct measurements")
        panel(ratio, "cd"[q], species.capitalize() + " spectral validation")
    axes[0, 0].set_ylabel(r"$T^{2.7}J(T)$ [GeV$^{1.7}$ m$^{-2}$ s$^{-1}$ sr$^{-1}$]")
    x = np.asarray(knee["energy_PeV"])
    for model, color in (("conventional", BLUE), ("radial", RED)):
        for name, row in knee["models"].items():
            if name.startswith(model):
                style = "-" if name == model else ":"
                axes[2, 0].plot(
                    x,
                    row["flux_ratio_to_published_shape_at_1_PeV_normalization"],
                    color=color,
                    ls=style,
                    lw=0.9,
                )
                axes[2, 1].plot(x, row["mean_log_mass"], color=color, ls=style, lw=0.9)
    axes[2, 0].axhline(1, color=DARK, ls="--", lw=0.7)
    axes[2, 0].axvline(3.67, color=DARK, ls=":", lw=0.65)
    axes[2, 0].set(
        xscale="log", xlabel="Total kinetic energy [PeV]", ylabel="Model / fitted knee"
    )
    panel(axes[2, 0], "e", "All-nuclei spectrum at common pivot")
    axes[2, 1].axvspan(0.3, 3, color="#a7adb8", alpha=0.16)
    axes[2, 1].set(
        xscale="log", xlabel="Total kinetic energy [PeV]", ylabel=r"Mean $\ln A$"
    )
    panel(axes[2, 1], "f", "Predicted composition")
    return fig


def numerical(a):
    bank = a.current / "production/source_response_bank.npz"
    record = read(a.current / "production/production_likelihood.json")["results"]
    with np.load(bank) as f:
        base = f["calibrated_base_512"][:4, :, :, 1].sum(axis=0).astype(float)
        fine = f["calibrated_base_1024"][:4, :, :, 1].sum(axis=0).astype(float)
        deltas = []
        for case in ("released", "original", "calibrated"):
            for family in ("base", "radial"):
                x, y = (
                    f[f"{case}_{family}_{lev}"].reshape(4, 4, 24, 180, 2).sum(axis=1)
                    for lev in (512, 1024)
                )
                deltas.append(100 * np.abs(y - x).sum(axis=(1, 2)) / y.sum(axis=(1, 2)))
        deltas = np.asarray(deltas)
    fig, axs = plt.subplot_mosaic(
        [["a", "a"], ["b", "c"], ["d", "d"]],
        figsize=(7.25, 5.5),
        layout="constrained",
        height_ratios=(1.0, 1.45, 1.45),
    )
    ax = axs["a"]
    data = 100 * (fine - base) / np.maximum(fine, 1e-20)
    im = map_panel(
        ax, data, (90, -90, -12, 12), cmap="RdBu_r", norm=TwoSlopeNorm(0, -7, 7)
    )
    panel(ax, "a", r"Reconstructed 3.16--10 GeV H$_2$ template change")
    fig.colorbar(im, ax=ax, pad=0.02, label="(Fine − coarse) / fine [%]")
    for i, phase in enumerate(("H I", "H$_2$")):
        ax = axs["bc"[i]]
        for j, row in enumerate(deltas):
            ax.plot(
                np.arange(4),
                row[:, i],
                "o-",
                color=(BLUE, RED)[j % 2],
                ms=2.4,
                lw=0.7,
                alpha=0.52 + 0.18 * (j // 2),
            )
        ax.axhline(2.0, color=DARK, ls=":", lw=0.75)
        ax.set(
            xticks=np.arange(4),
            xticklabels=ENERGY_NAMES,
            ylim=(0, 2.17),
            xlabel="Reconstructed energy [GeV]",
            ylabel="Relative $L^1$ [%]",
        )
        panel(ax, "bc"[i], phase + " bandwise shape differences")
    ax = axs["d"]
    selection = (
        "SOURCE",
        "early",
        "late",
        "PSF0",
        "PSF1",
        "PSF2",
        "PSF3",
        "PSF_joint",
        "CLEAN",
    )
    for j, domain in enumerate(("full", "retained")):
        for i, key in enumerate(selection):
            v = record[key]["contrasts"]["calibrated"][domain]
            x = i + 0.16 * (j - 0.5)
            ax.plot(
                [x, x], [v["nside512"], v["nside1024"]], lw=0.85, color=(BLUE, RED)[j]
            )
            ax.scatter(
                [x],
                [v["nside512"]],
                marker="o",
                s=13,
                facecolor="white",
                edgecolor=(BLUE, RED)[j],
                zorder=4,
            )
            ax.scatter(
                [x], [v["nside1024"]], marker="o", s=13, color=(BLUE, RED)[j], zorder=4
            )
    ax.axhline(0, color=DARK, ls=":", lw=0.75)
    ax.plot([], [], "o-", color=BLUE, label="Full")
    ax.plot([], [], "o-", color=RED, label="Retained")
    ax.set(
        xticks=np.arange(len(selection)),
        xticklabels=[s.replace("_", " ") for s in selection],
        ylabel=r"Calibrated $\Delta D$",
    )
    ax.legend(frameon=False, ncols=2)
    panel(ax, "d", "Likelihood contrasts from separate responses")
    return fig
