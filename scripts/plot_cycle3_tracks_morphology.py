"""Render true-direction, reconstructed and conditional IceTracks contrasts."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from residual_sky.cycle3_tracks import conditional_ra


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--response", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = np.load(args.response)
    labels = ("base_public_input_high_xco", "radial_published_parameters_high_xco")
    observed = data["observed"]
    bg = observed.sum(axis=-1)
    keep = bg > 0
    raw_counts = 250.
    fig, axes = plt.subplots(2, 2, figsize=(8.9, 6.55), layout="constrained",
                             subplot_kw={"projection": "mollweide"})
    panels = []
    for direction, title in (("true_direction", "True direction, area weighted"),
                             ("reconstructed", "Reconstructed direction")):
        first, second = [data[f"{label}_{direction}"] for label in labels]
        shapes = [(row/row.sum()).sum(axis=(0, 2, 3)) for row in (first, second)]
        panels.append((shapes[1]-shapes[0], title, "Probability difference"))
    probabilities = []
    for label in labels:
        model = data[f"{label}_reconstructed"]
        conditioned = np.zeros_like(model)
        conditioned[keep] = bg[keep, None] * (
            conditional_ra(bg[keep], model[keep]/model.sum(), raw_counts) - 1/model.shape[-1]
        )
        probabilities.append(conditioned.sum(axis=(0, 2, 3)))
    panels.extend(((probabilities[1], "Radial signal after RA conditioning", "Redistributed events"),
                   (probabilities[1]-probabilities[0], "Conditional radial minus conventional",
                    "Event difference")))
    nd, nr = panels[0][0].shape
    lon = np.linspace(-np.pi, np.pi, nr+1)
    lat = np.arcsin(np.linspace(-1., 1., nd+1))
    for ax, (values, title, unit) in zip(axes.flat, panels):
        reordered = np.roll(values, nr//2, axis=1)[:, ::-1]
        limit = np.quantile(np.abs(reordered), .995)
        colored = ax.pcolormesh(lon, lat, reordered, cmap="RdBu_r",
                                vmin=-limit, vmax=limit, rasterized=True)
        ax.set_title(title, fontsize=10)
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.grid(color="#4d5157", alpha=.25)
        fig.colorbar(colored, ax=ax, location="right", shrink=.68, pad=.04, label=unit)
    fig.supxlabel("Equatorial coordinates, right ascension increasing to the left")
    args.out.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(args.out)


if __name__ == "__main__":
    main()
