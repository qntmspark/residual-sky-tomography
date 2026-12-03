"""Render the final publication figures and the plotted numerical receipts."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import AutoMinorLocator
import numpy as np

from plot_final_figures import DARK, extent, map_panel, panel, signed
from plot_mnras_tracks import area_grid, capture_track_inputs, digest, track_fields, tracks
from plot_release_diagnostics import graph
from plot_release_figures import DIVERGE, ROOT, atlas, early_fields, save, transport
from plot_validation_figures import photons, ratio, read, response_arrays, worlds


STYLE = {
    "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix", "font.size": 8.2,
    "axes.titlesize": 9, "axes.labelsize": 8.5, "axes.linewidth": .57,
    "axes.unicode_minus": True, "xtick.direction": "in", "ytick.direction": "in",
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.5,
    "xtick.top": True, "ytick.right": True, "xtick.minor.visible": True,
    "ytick.minor.visible": True, "pdf.fonttype": 42, "pdf.compression": 6,
}
BANDS = ("3.16–10", "10–31.6", "31.6–100", "100–316")
ENERGY_COLORS = ("#35758a", "#6e6092", "#c48539", "#a54646")
PSF_STYLES = (("#216f83", "--", "PSF0"), ("#794885", ":", "PSF3"))


def write_record(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def longitude_decomposition(delta):
    """Retain exact ten-degree sectors, summing each four-channel energy band."""
    if delta.shape != (16, 24, 180) or np.any(np.isinf(delta)):
        raise ValueError("Expected the four-band native retained CAR cube")
    edges = np.linspace(90, -90, 19)
    bands = np.nansum(delta.reshape(4, 4, 24, 18, 10), axis=(1, 2, 4))
    total = bands.sum(axis=0)
    np.testing.assert_allclose(total.sum(), np.nansum(delta), atol=1e-10, rtol=0)
    return edges, bands, total


def profile(folder, variant="B", receipt=None):
    data = early_fields(folder)
    lon = 89.5 - np.arange(180)
    lat = np.arange(24) - 11.5
    keep = np.isfinite(data[0]).any(axis=0)
    maps = [np.where(keep, np.nansum(f, axis=0), np.nan) for f in data]
    ratio_rows = [1, 1, 1, 1.08, .68] if variant == "B" else [1, 1, 1, 1.65]
    fig = plt.figure(figsize=(7.05, 5.25), layout="constrained")
    g = fig.add_gridspec(len(ratio_rows), 2, width_ratios=(35, 1), height_ratios=ratio_rows)
    axes = [fig.add_subplot(g[0, 0])]
    for j in range(1, len(ratio_rows)):
        axes.append(fig.add_subplot(g[j, 0], sharex=axes[0]))
    for j, (ax, m, name) in enumerate(zip(axes, maps, ("Tied physical mixture", "Four-band physical mixture",
                                                        "Four-band minus tied"))):
        norm = signed(np.stack(maps[:2]), 98.8) if j < 2 else signed(m, 98.8)
        im = map_panel(ax, m, extent(lon, lat), cmap=DIVERGE, norm=norm, axis=False)
        ax.tick_params(labelleft=True)
        ax.set(yticks=[-8, 0, 8], ylabel=r"$b$ [deg]")
        panel(ax, "abc"[j], name + rf"   $\Delta D = {np.nansum(m):+.2f}$")
        if j == 1:
            fig.colorbar(im, cax=fig.add_subplot(g[:2, 1]), extend="both", label=r"Local $\Delta D$")
        elif j == 2:
            fig.colorbar(im, cax=fig.add_subplot(g[2, 1]), extend="both", label=r"Change in $\Delta D$")
        for midline in (-60, 0, 60):
            ax.axvline(midline, color="#57687b", alpha=.27, ls=":", lw=.55)
    edges, bands, total = longitude_decomposition(data[2])
    ax = axes[3]
    ax.axhline(0, color="#7d8994", lw=.56, zorder=1)
    ax.axvline(0, color="#66748a", lw=.6, ls=":", zorder=1)
    if variant == "A":
        centers = (edges[:-1] + edges[1:]) / 2
        pos, neg = np.zeros_like(total), np.zeros_like(total)
        for values, color, energy in zip(bands, ENERGY_COLORS, BANDS):
            bottom = np.where(values >= 0, pos, neg)
            ax.bar(centers, values, 8.4, bottom=bottom, color=color, linewidth=0, label=energy)
            pos += np.maximum(values, 0)
            neg += np.minimum(values, 0)
    elif variant == "C":
        for values, color, energy in zip(bands, ENERGY_COLORS, BANDS):
            ax.stairs(values, edges, color=color, lw=.9, label=energy)
    ax.stairs(total, edges, linewidth=1.3, color=DARK, label="Total", zorder=7)
    ax.set_ylabel(r"$\sum_{i\in {\cal S}} \delta_i$")
    if variant != "B":
        ax.legend(frameon=False, ncols=5, loc="lower right", fontsize=7., title="Reconstructed energy [GeV]")
    else:
        strip = axes[4]
        limit = np.max(abs(bands))
        im = strip.pcolormesh(edges, np.arange(5), bands, cmap=DIVERGE,
                             norm=TwoSlopeNorm(0, -limit, limit), shading="flat",
                             linewidth=0, rasterized=True)
        strip.set(yticks=np.arange(4) + .5, yticklabels=BANDS)
        strip.tick_params(axis="y", which="both", labelsize=6.6, length=0, pad=2)
        strip.yaxis.set_minor_locator(plt.NullLocator())
        strip.set_ylabel("GeV", fontsize=7.2)
        cb = fig.colorbar(im, cax=fig.add_subplot(g[4,1]), label=r"Band sum")
        cb.ax.tick_params(labelsize=6.6, length=2.2)
        ax.text(.99, .94, "All energies", transform=ax.transAxes,
                ha="right", va="top", fontsize=7.1, color=DARK)
    panel(ax, "d", "Additive longitude sectors")
    for ax in axes[:-1]:
        ax.tick_params(labelbottom=False)
    axes[-1].set(xlim=(90, -90), xticks=np.arange(-80, 81, 20), xlabel="Galactic longitude [deg]")
    if receipt:
        write_record(receipt, {"descending_longitude_edges_deg": edges.tolist(), "energy_bands_GeV": BANDS,
                               "band_sums": bands.tolist(), "all_band_sums": total.tolist(),
                               "global_difference": float(total.sum()), "finite_cells": int(np.isfinite(data[2]).sum())})
    return fig


def aperture_profiles(cubes):
    """Convert aligned true intensity to aperture flux and sum detector counts."""
    if cubes.shape != (3, 2, 24, 180) or np.any(~np.isfinite(cubes)) or np.any(cubes < 0):
        raise ValueError("Expected true intensity and two pairs of aligned count maps")
    lon = np.arange(-89.5, 90.)
    lat = np.arange(-11.5, 12.)
    weights = np.diff(np.sin(np.deg2rad(np.arange(-12., 13.))))[:, None]
    summed = [cubes[0] * weights, cubes[1], cubes[2]]
    longitude = np.stack([ratio(*cube[:, abs(lat) < 2].sum(axis=1)) for cube in summed])
    latitude = np.stack([ratio(*cube[:, :, abs(lon) < 30].sum(axis=2)) for cube in summed])
    return lon, lat, longitude, latitude


def response(cubes, receipt=None):
    lon, lat, longitude, latitude = aperture_profiles(cubes)
    names = ("True hadronic intensity", "PSF0 expected counts", "PSF3 expected counts")
    fig = plt.figure(figsize=(7.05, 5.25), layout="constrained")
    g = fig.add_gridspec(5, 3, width_ratios=(1, 1, .05), height_ratios=(1,1,1,.78,.80))
    sky = [fig.add_subplot(g[i, :2]) for i in range(3)]
    maps = [ratio(*pair) for pair in cubes]
    scale = np.ceil(np.max(np.abs(maps)) * 10) / 10
    for i, ax in enumerate(sky):
        im = map_panel(ax, maps[i], (-90, 90, -12, 12), cmap=DIVERGE,
                       norm=TwoSlopeNorm(0, -scale, scale), axis=False)
        ax.set(xticks=[-60,-30,0,30,60], yticks=[-8,0,8], ylabel=r"$b$ [deg]")
        ax.tick_params(labelleft=True, labelbottom=i==2)
        panel(ax, "abc"[i], names[i])
    sky[-1].set_xlabel("Galactic longitude [deg]")
    fig.colorbar(im, cax=fig.add_subplot(g[:3, 2]), label=r"$C=(r-c)/(r+c)$")
    drift_limit = 1000 * max(np.max(abs(longitude[1:] - longitude[0])),
                                np.max(abs(latitude[1:] - latitude[0])))
    for col, (coord, curves, title, axis_label) in enumerate((
            (lon, longitude, r"Longitude, $|b|<2^\circ$", "Galactic longitude [deg]"),
            (lat, latitude, r"Latitude, $|l|<30^\circ$", "Galactic latitude [deg]"))):
        main = fig.add_subplot(g[3, col])
        residual = fig.add_subplot(g[4, col], sharex=main)
        main.plot(coord, curves[0], color=DARK, lw=1.02)
        main.axhline(0, color="#788692", lw=.5, zorder=0)
        panel(main, "de"[col], title)
        main.set_ylabel(r"True $C$")
        main.tick_params(labelbottom=False)
        main.yaxis.set_minor_locator(AutoMinorLocator(2))
        residual.axhline(0, color="#788692", lw=.52, zorder=0)
        for diff, (color, style, name) in zip(curves[1:] - curves[0], PSF_STYLES):
            residual.plot(coord, 1000 * diff, label=name, color=color, ls=style, lw=1.25,
                          dash_capstyle="round")
        residual.set(xlim=(90,-90) if col==0 else (-12,12),
                     ylim=(-1.10*drift_limit, 1.10*drift_limit),
                     ylabel=r"$\Delta C$ [$10^{-3}$]", xlabel=axis_label)
        if col == 1:
            residual.legend(ncols=2, loc="upper right", frameon=False, fontsize=7., handlelength=1.9)
    if receipt:
        write_record(receipt, {"longitude_deg": lon.tolist(), "latitude_deg": lat.tolist(),
                               "labels": names, "longitude_C": longitude.tolist(), "latitude_C": latitude.tolist(),
                               "longitude_psf_minus_true": (longitude[1:] - longitude[0]).tolist(),
                               "latitude_psf_minus_true": (latitude[1:] - latitude[0]).tolist()})
    return fig


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path)
    p.add_argument("--wcda", type=Path)
    p.add_argument("--area", type=Path)
    p.add_argument("--early", type=Path, default=ROOT/"results/final/profiles/early")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--data", type=Path, default=ROOT/"results/revision")
    p.add_argument("--only", type=int, nargs="+", choices=range(1,13), default=list(range(1,13)))
    p.add_argument("--alternatives", type=Path)
    p.add_argument("--capture-native", action="store_true")
    a = p.parse_args()
    a.root, a.current, a.graphs = ROOT, ROOT/"results/cycle4", ROOT/"results/cycle2/graphs"
    a.validation = ROOT/"results/validation"
    if a.cache:
        a.new, a.previous, a.old = (a.cache/f"cycle{k}" for k in (4,3,2))
        if a.area is None:
            a.area = a.previous/"public_tracks/dr2/irfs/IC86_effectiveArea.csv"
    if a.area is None:
        a.area = a.data/"IC86_effectiveArea.csv"
    a.data.mkdir(parents=True, exist_ok=True)
    arrays = a.data/"fig04_components.npz"
    earth_inputs = a.data/"fig07_earth.npz"
    track_receipt = a.data/"fig07_verification.json"
    source = a.current/"tracks/response_82034/flavored_response.npz"
    if a.capture_native:
        if 4 in a.only:
            np.savez_compressed(arrays, components=np.array([x for _, x in response_arrays(a)]))
        if 7 in a.only:
            capture_track_inputs(source, a.area, a.new/"emission_muon_radial", track_receipt, earth_inputs)
    with plt.rc_context(STYLE):
        for number in a.only:
            if number == 3:
                if a.alternatives:
                    for v in ("A","B","C"):
                        save(profile(a.early, v), a.alternatives, f"figure3_layout_{v}")
                save(profile(a.early, receipt=a.data/"fig03_decomposition.json"), a.out, "fig03_profile")
            elif number == 4:
                with np.load(arrays) as f:
                    save(response(f["components"], a.data/"fig04_apertures.json"), a.out, "fig04_response")
            elif number == 7:
                record = read(track_receipt)
                assert digest(a.area) == record["effective_area"]["sha256"]
                assert digest(source) == record["tracks"]["response_sha256"]
                with np.load(earth_inputs) as f:
                    earth = float(f["energy_tev"]), f["intensity"]
                area = area_grid(np.loadtxt(a.area))
                field = track_fields(source, read(source.with_suffix(".json"))[
                    "expected_unit_amplitude_track_counts_by_stratum"])
                if a.alternatives:
                    for v in ("A","B","C"):
                        save(tracks(earth, area, field, v), a.alternatives, f"figure7_layout_{v}")
                    save(tracks(earth, area, field, projection="linear"), a.alternatives, "figure7_linear")
                save(tracks(earth, area, field), a.out, "fig07_tracks")
            else:
                from plot_final_diagnostics import holdout_figure
                from plot_final_supplement import nuclear, numerical
                recipes = {1:(atlas,"fig01_atlas"), 2:(transport,"fig02_transport"), 5:(graph,"fig05_graphs"),
                           6:(photons,"fig06_photons"), 8:(worlds,"fig08_worlds"),
                           9:(lambda x: atlas(x, full=True),"s02_lat_atlas"),
                           10:(nuclear,"fig10_nuclei"), 11:(numerical,"fig11_refinement"),
                           12:(holdout_figure,"s01_holdout")}
                plot, name = recipes[number]
                save(plot(a), a.out, name)


if __name__ == "__main__":
    main()
