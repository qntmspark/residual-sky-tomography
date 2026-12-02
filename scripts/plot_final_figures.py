"""Render manuscript figures from the archived and native scientific products."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from fermi_cycle2_fit import grid
from matplotlib.colors import LogNorm, TwoSlopeNorm

BLUE, RED, DARK = "#216b82", "#ae5030", "#253440"
ENERGY_NAMES = ("3.16–10", "10–31.6", "31.6–100", "100–316")
FAMILIES = ("released", "original", "calibrated")
COLORS = (BLUE, "#70649a", RED)

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 9,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.linewidth": 0.55,
        "pdf.fonttype": 42,
        "savefig.facecolor": "white",
        "axes.titlelocation": "left",
        "axes.spines.top": True,
        "axes.spines.right": True,
        "xtick.top": True,
        "ytick.right": True,
    }
)


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def grouped(cube):
    return np.asarray(cube).reshape(4, 4, *cube.shape[1:]).sum(axis=1)


def bounds(hdu):
    position = grid(hdu).galactic
    x = (position.l.deg[0] + 180) % 360 - 180
    y = position.b.deg[:, 0]
    return extent(x, y)


def extent(x, y):
    dx, dy = x[1] - x[0], y[1] - y[0]
    return (x[0] - dx / 2, x[-1] + dx / 2, y[0] - dy / 2, y[-1] + dy / 2)


def map_panel(ax, values, limits, *, cmap, norm=None, axis=True, reverse=True):
    im = ax.imshow(
        values,
        origin="lower",
        extent=limits,
        cmap=cmap,
        norm=norm,
        aspect="auto",
        interpolation="nearest",
        rasterized=True,
    )
    if reverse:
        ax.set_xlim(max(limits[:2]), min(limits[:2]))
    if axis:
        ax.set_ylabel("latitude [deg]")
        ax.set_xlabel("longitude [deg]")
    else:
        ax.tick_params(labelbottom=False, labelleft=False)
    return im


def panel(ax, letter, title):
    ax.set_title(f"({letter})  {title}", pad=5)


def signed(values, percentile=98):
    bound = float(np.nanpercentile(np.abs(values), percentile))
    return TwoSlopeNorm(vcenter=0.0, vmin=-bound, vmax=bound)


def sky_cube(new, case):
    folder = new / "bank" / f"{case}_1024"
    return sum(fits.getdata(folder / f"{key}_{case}_1024.fits") for key in ("hi", "h2"))


def car_strip(cube, longitude, latitude):
    # This CAR cube has descending longitude, centered on the Galactic Centre.
    i = np.floor(((180.0 - longitude) % 360) / 0.25).astype(int)
    j = np.floor((latitude + 90.0) / 0.25).astype(int)
    return cube[..., j[:, None], i[None, :]]


def atlas(a):
    file = a.new / "results/production/calibrated_base_full.fits"
    with fits.open(file) as h:
        n, mean = grouped(h[0].data), grouped(h["PREDICTION"].data)
        keep = h["SOURCE_KEEP"].data
        limits = bounds(h[0])
    fig, axes = plt.subplots(4, 3, figsize=(7.25, 6.25), layout="constrained")
    from scipy.special import xlogy

    resid = np.sign(n - mean) * np.sqrt(
        np.maximum(0.0, 2 * (xlogy(n, n / mean) - n + mean))
    )
    for i, label in enumerate(ENERGY_NAMES):
        scale = LogNorm(
            1, max(2, np.percentile(np.r_[n[i].ravel(), mean[i].ravel()], 99.4))
        )
        for j, (v, name) in enumerate(
            zip(
                (n[i], mean[i], resid[i]),
                ("Counts", "Fitted counts", "Signed deviance"),
            )
        ):
            ax = axes[i, j]
            im = map_panel(
                ax,
                v,
                limits,
                cmap="cividis" if j < 2 else "RdBu_r",
                norm=scale if j < 2 else TwoSlopeNorm(0, -5, 5),
                axis=False,
            )
            ax.contour(
                keep,
                [0.5],
                origin="lower",
                extent=limits,
                colors="white",
                linewidths=0.35,
                alpha=0.78,
            )
            ax.text(
                0.025,
                0.87,
                f"({chr(97 + 3 * i + j)})",
                transform=ax.transAxes,
                color="white" if j < 2 else DARK,
                fontsize=6.6,
                va="top",
            )
            ax.set_xticks((-60, 0, 60))
            ax.set_yticks((-8, 0, 8))
            if i == 0:
                ax.set_title(name)
            if j == 0:
                ax.tick_params(labelleft=True)
                ax.set_ylabel(f"{label} GeV\n$b$ [deg]")
            if i == 3:
                ax.tick_params(labelbottom=True)
                ax.set_xlabel("$l$ [deg]")
            if j != 0:
                fig.colorbar(im, ax=ax, pad=0.018, shrink=0.86)
    return fig


def proton_field(path):
    with fits.open(path) as h:
        header = h[0].header
        proton = next(
            hdu.data
            for hdu in h[1:]
            if all(
                hdu.header.get(k, 0) == v
                for k, v in {
                    "Z_": 1,
                    "A": 1,
                    "SEC": 0,
                    "DM": 0,
                    "EXTRA": 0,
                    "TPP": 0,
                }.items()
            )
        )
        radius = np.linspace(header["RMIN"], header["RMAX"], header["DIMR"])
        height = np.linspace(header["ZMIN"], header["ZMAX"], header["DIMZ"])
        kinetic = header["EKMIN"] * header["EKIN_FAC"] ** np.arange(header["DIME"])
        return radius, height, kinetic, proton.astype(float)


def true_sky(a):
    lon = np.linspace(-89.875, 89.875, 720)
    lat = np.linspace(-11.875, 11.875, 96)
    values = [
        car_strip(sky_cube(a.new, "calibrated_" + case)[4], lon, lat)
        for case in ("base", "radial")
    ]
    return lon, lat, values


def propagation(a):
    fig, axs = plt.subplot_mosaic(
        [["a", "b"], ["c", "c"], ["d", "d"]],
        figsize=(7.25, 5.4),
        height_ratios=(2.0, 1.15, 1.15),
        layout="constrained",
    )
    grids = [
        proton_field(a.previous / "propagation_refined" / m / "output/model.fits.gz")
        for m in ("conventional", "radial")
    ]
    r, z, energies, _ = grids[0]
    i = int(np.argmin(np.abs(np.log(energies / 100))))
    j = np.argmin(np.abs(z))
    raw = [v[..., i] for _, _, _, v in grids]
    # DRAGON2 stores beta-corrected differential flux. Ratios at fixed energy
    # are unchanged by the common conversion to differential density.
    reference = np.interp(8.3, r, raw[0][j])
    colors = LogNorm(0.012, 4.5)
    for name, field, title in zip(
        ("a", "b"), raw, ("Conventional transport", "Radially dependent transport")
    ):
        ax = axs[name]
        im = ax.pcolormesh(
            r,
            z,
            np.maximum(field / reference, 1e-8),
            norm=colors,
            cmap="magma",
            shading="nearest",
            rasterized=True,
        )
        ax.plot(8.3, 0, "w+", ms=7)
        ax.set(xlabel="$R$ [kpc]", ylabel="$z$ [kpc]", xlim=(0, 12), ylim=(z[0], z[-1]))
        panel(ax, name, title)
    fig.colorbar(
        im,
        ax=[axs["a"], axs["b"]],
        label=rf"$n_p/n_{{p,\odot,c}}$ at {energies[i]:.0f} GeV",
    )
    ax = axs["c"]
    ax.plot(r, np.full_like(r, 0.37), color=BLUE, label="Conventional")
    ax.plot(r, 0.17 + 0.04 * np.minimum(r, 11), color=RED, label="Radial")
    ax.axvline(8.3, ls=":", color=DARK, lw=0.7)
    ax.set(xlim=(0, 12), ylabel="$\u03b4(R)$", xlabel="$R$ [kpc]")
    ax.legend(frameon=False, ncols=2)
    panel(ax, "c", "Implemented radial diffusion exponent")
    lon, lat, values = true_sky(a)
    ax = axs["d"]
    im = map_panel(
        ax,
        np.log10(values[1] / values[0]),
        extent(lon, lat),
        cmap="RdBu_r",
        norm=TwoSlopeNorm(0, -0.48, 0.48),
    )
    panel(ax, "d", "True 10 GeV HERMES hadronic morphology")
    fig.colorbar(im, ax=ax, label=r"$\log_{10}(I_{\rm r}/I_{\rm c})$")
    return fig


def contrasts(a):
    fig = plt.figure(figsize=(7.25, 7.6), layout="constrained")
    gs = fig.add_gridspec(5, 2, height_ratios=(0.68, 0.68, 0.68, 1.53, 1.27))
    with fits.open(a.new / "results/production/calibrated_base_full.fits") as h:
        limits = bounds(h[0])
        keep = h["SOURCE_KEEP"].data
    data = read(a.profiles / "SOURCE/profile.json")
    early = read(a.profiles / "early/profile.json")
    final = (
        "gas_and_spectral" if "gas_and_spectral" in data["profiles"] else "ic_and_bands"
    )
    mixture = (
        "physical_mixture" if "physical_mixture" in data["profiles"] else "ic_only"
    )
    keys = ("nominal", mixture, final)
    names = (
        "Nominal",
        "Physical mixture" if mixture == "physical_mixture" else "Alternate IC",
        "Mixture + four bands" if final == "gas_and_spectral" else "IC + four bands",
    )
    with np.load(a.profiles / "SOURCE/local_deviance.npz") as maps:
        pairs = [
            tuple(
                np.nansum(maps[f"calibrated_{domain}_{key}"], axis=0)
                for domain in ("full", "retained")
            )
            for key in keys
        ]
    scale = signed(np.array(pairs), 99.25)
    axlist = []
    for i, (full, retained) in enumerate(pairs):
        for j, v in enumerate((full, retained)):
            ax = fig.add_subplot(gs[i, j])
            axlist.append(ax)
            v = v if j == 0 else np.ma.masked_where(keep == 0, v)
            im = map_panel(ax, v, limits, cmap="RdBu_r", norm=scale, axis=False)
            panel(
                ax,
                chr(97 + 2 * i + j),
                f"{names[i]} | {'full' if j == 0 else 'retained'}",
            )
            ax.set_xticks((-60, 0, 60))
            if i == 2:
                ax.tick_params(labelbottom=True)
                ax.set_xlabel("$l$ [deg]")
            if j == 0:
                ax.tick_params(labelleft=True)
                ax.set_ylabel("$b$ [deg]")
    fig.colorbar(
        im,
        ax=axlist,
        label="Radial − conventional deviance per sky pixel",
        shrink=0.78,
        pad=0.025,
    )
    for j, (label, experiment) in enumerate(
        (("Five-year SOURCE", data), ("First 104 weeks", early))
    ):
        ax = fig.add_subplot(gs[3, j])
        x = np.arange(len(keys))
        for family, color in zip(FAMILIES, COLORS):
            for domain, style in (("full", "-"), ("retained", ":")):
                measured = experiment["results"][family][domain]["levels"]["1024"][
                    "profiles"
                ]
                ax.plot(
                    x,
                    [measured[k]["delta_deviance"] for k in keys],
                    "o" + style,
                    lw=0.85,
                    ms=3,
                    color=color,
                    label=family if domain == "full" else None,
                )
        ax.axhline(0, color=DARK, lw=0.55)
        ax.set(
            yscale="symlog",
            ylim=(-6700, 6700),
            xticks=x,
            xticklabels=("Nominal", "Mixture", "4 bands"),
        )
        panel(ax, "gh"[j], label + " (solid: full)")
        if j == 0:
            ax.set_ylabel(r"Integrated $\Delta D$")
            ax.legend(ncols=3, frameon=False, loc="lower right")
    for j, (domain, experiment) in enumerate((("full", data), ("retained", data))):
        ax = fig.add_subplot(gs[4, j])
        values = experiment["results"]["calibrated"][domain]["levels"]["1024"][
            "paired_changes"
        ]
        shifts = values[f"{final}_minus_nominal"]
        array = np.array(
            [
                [shifts[f"{r}_band{i}"]["value"] for i in range(1, 5)]
                for r in ("west", "inner", "east")
            ]
        )
        image = ax.imshow(array, cmap="RdBu_r", norm=signed(array, 100), aspect="auto")
        for y, row in enumerate(array):
            for x, v in enumerate(row):
                ax.text(
                    x,
                    y,
                    f"{v:+.0f}",
                    ha="center",
                    va="center",
                    color="white" if abs(v) > 0.61 * np.max(abs(array)) else DARK,
                )
        ax.set(
            yticks=np.arange(3),
            yticklabels=("West", "Centre", "East"),
            xticks=np.arange(4),
            xticklabels=ENERGY_NAMES,
            xlabel="Reconstructed energy [GeV]",
        )
        panel(ax, "ij"[j], f"Five-year calibrated shift | {domain}")
        fig.colorbar(image, ax=ax, pad=0.022, shrink=0.85)
    return fig


def geometry(a):
    from scipy.interpolate import RegularGridInterpolator

    fig, axs = plt.subplot_mosaic(
        [["a", "b"], ["c", "c"], ["d", "d"], ["e", "e"]],
        figsize=(7.25, 6.15),
        height_ratios=(2.6, 1.0, 1.0, 1.0),
        layout="constrained",
    )
    radius, z, energies, rho = proton_field(
        a.previous / "propagation_refined/radial/output/model.fits.gz"
    )
    i = np.argmin(np.abs(np.log(energies / 100)))
    field = rho[..., i]
    x = np.linspace(-12, 12, 325)
    xx, yy = np.meshgrid(x, x)
    solar = np.interp(8.3, radius, field[len(z) // 2])
    interpolated = (
        np.interp(np.hypot(xx, yy), radius, field[len(z) // 2], right=np.nan) / solar
    )
    ax = axs["a"]
    ax.imshow(
        interpolated,
        extent=(-12, 12, -12, 12),
        origin="lower",
        cmap="magma",
        norm=LogNorm(0.045, 4),
        rasterized=True,
    )
    ax.plot(8.3, 0.0, marker="*", color="white", mec=DARK, ms=11)
    for longitude in (0, 25, 55):
        rad = np.deg2rad(longitude)
        t = np.linspace(0, 20, 300)
        x_l, y_l = 8.3 - t * np.cos(rad), t * np.sin(rad)
        kept = np.hypot(x_l, y_l) < 11.5
        ax.plot(x_l[kept], y_l[kept], "--", lw=0.8, color="#62e0e1")
        j = np.flatnonzero(kept)[-1] - 9
        ax.text(x_l[j], y_l[j] + 0.42, f"{longitude}°", color="white", ha="center")
    ax.set(xlabel="$x$ [kpc]", ylabel="$y$ [kpc]", xlim=(-12, 12), ylim=(-12, 12))
    panel(ax, "a", "Radial-model proton disc")
    interp = RegularGridInterpolator(
        (z, radius), field, bounds_error=False, fill_value=np.nan
    )
    path = np.linspace(0, 22, 280)
    ax = axs["b"]
    for longitude, color in zip((0, 25, 55), COLORS):
        longitude = np.deg2rad(longitude)
        for latitude, style in ((0, "-"), (8, ":")):
            s = path * np.cos(np.deg2rad(latitude))
            r = np.hypot(8.3 - s * np.cos(longitude), s * np.sin(longitude))
            y = (
                interp(np.column_stack((path * np.sin(np.deg2rad(latitude)), r)))
                / solar
            )
            ax.plot(
                path,
                y,
                style,
                lw=1.0,
                color=color,
                label=f"{np.rad2deg(longitude):.0f}°" if latitude == 0 else None,
            )
    ax.legend(title=r"$l$ (dotted $b=8^\circ$)", frameon=False, ncols=3)
    ax.set(
        xlabel="Distance from observer [kpc]",
        ylabel=r"$n_p/n_{p,\odot,r}$",
        xlim=(0, 22),
    )
    panel(ax, "b", "Proton density along the rays")
    lon, lat, values = true_sky(a)
    im = map_panel(
        axs["c"],
        (values[1] - values[0]) / (values[1] + values[0]),
        extent(lon, lat),
        cmap="RdBu_r",
        norm=TwoSlopeNorm(0, -0.52, 0.52),
        axis=False,
    )
    panel(axs["c"], "c", "Intrinsic hadronic difference at 10 GeV")
    for letter, selection in (("d", "PSF0"), ("e", "PSF3")):
        folder = a.new / f"fold_{selection}"
        data = [
            sum(
                fits.getdata(folder / f"{gas}_calibrated_{m}_1024/prediction.fits")[
                    4:8
                ].sum(axis=0)
                for gas in ("hi", "h2")
            )
            for m in ("base", "radial")
        ]
        with fits.open(a.new / "selections" / selection / "counts.fits") as h:
            limits = bounds(h[0])
        im = map_panel(
            axs[letter],
            (data[1] - data[0]) / (data[1] + data[0]),
            limits,
            cmap="RdBu_r",
            norm=TwoSlopeNorm(0, -0.52, 0.52),
            axis=(letter == "e"),
        )
        panel(
            axs[letter],
            letter,
            f"{selection} folded hadronic difference, 10–31.6 GeV reconstructed",
        )
    fig.colorbar(
        im,
        ax=[axs[k] for k in ("c", "d", "e")],
        label=r"$(I_{\rm r}-I_{\rm c})/(I_{\rm r}+I_{\rm c})$ or count analogue",
    )
    return fig


def args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--profiles", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--wcda", type=Path)
    parser.add_argument("--only", type=int, nargs="+", default=range(1, 10))
    a = parser.parse_args()
    a.root = Path(__file__).resolve().parent.parent
    a.current = a.root / "results/cycle4"
    a.new = a.cache / "cycle4"
    a.previous = a.cache / "cycle3"
    a.old = a.cache / "cycle2"
    a.graphs = a.root / "results/cycle2/graphs"
    a.out.mkdir(parents=True, exist_ok=True)
    return a


def main():
    a = args()
    from plot_final_diagnostics import diagnostics
    from plot_final_supplement import nuclear, numerical

    recipes = [
        (atlas, "atlas"),
        (propagation, "transport"),
        (contrasts, "profile"),
        (geometry, "response"),
        *diagnostics(),
        (nuclear, "nuclei"),
        (numerical, "refinement"),
    ]
    for i in a.only:
        function, label = recipes[i - 1]
        figure = function(a)
        stem = a.out / f"fig{i:02d}_{label}"
        figure.savefig(
            stem.with_suffix(".pdf"), metadata={"CreationDate": None, "ModDate": None}
        )
        figure.savefig(stem.with_suffix(".png"), dpi=320)
        plt.close(figure)
        print(stem.name, flush=True)


if __name__ == "__main__":
    main()
