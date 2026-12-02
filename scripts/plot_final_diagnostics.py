"""Scientific diagnostics for topology, model holdouts and complementary observations."""

import tarfile
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy_healpix import HEALPix
from graph_cycle3_epochs import epoch_fit
from graph_cycle3_refit import graph_bank, grouping
from graph_cycle4_generalization import assemble
from lat_cycle4_discrepancy import SCENARIOS, alternate_world
from matplotlib.collections import LineCollection
from matplotlib.colors import LogNorm, TwoSlopeNorm
from plot_final_figures import (
    BLUE,
    DARK,
    ENERGY_NAMES,
    RED,
    bounds,
    car_strip,
    extent,
    map_panel,
    panel,
    read,
    signed,
    sky_cube,
)
from scipy.sparse import load_npz, triu

from residual_sky.graph_methods import spectral_filters
from residual_sky.identifiability import perpendicular


def graph_figure(a):
    with np.load(a.graphs / "graph_covariates.npz") as f:
        cov = dict(f)
    lon, lat = cov["lon"], cov["lat"]
    coordinates = np.column_stack((lon, lat))
    limits = extent(lon.reshape(24, 180)[0], lat.reshape(24, 180)[:, 0])
    fig, axs = plt.subplot_mosaic(
        [
            ["hi", "co", "angular", "gas"],
            ["early", "early", "late", "late"],
            ["cross", "cross", "filtered", "filtered"],
            ["series", "series", "series", "series"],
        ],
        figsize=(7.25, 6.5),
        height_ratios=(1.27, 0.8, 0.8, 1.35),
        layout="constrained",
    )
    for letter, name, k in (("a", "H I tracer", "hi"), ("b", "CO tracer", "co")):
        ax = axs[k]
        raw = cov[k].reshape(24, 180)
        field = np.log10(raw) if k == "hi" else np.arcsinh(raw / 2.0)
        im = map_panel(ax, field, limits, cmap="cividis", axis=False)
        panel(ax, letter, name)
        ax.set_xlim(27, 14)
        ax.set_ylim(-3, 6)
        ax.tick_params(labelbottom=True, labelleft=True)
        fig.colorbar(
            im,
            ax=ax,
            pad=0.025,
            shrink=0.65,
            label=r"$\log_{10}(N_{\rm HI}/\mathrm{cm}^{-2})$"
            if k == "hi"
            else r"$\mathrm{asinh}(W_{\rm CO}/2)$",
        )
    region = (lon > 14) & (lon < 27) & (lat > -3) & (lat < 6)
    for letter, name, title in (
        ("c", "angular", "Angular edges"),
        ("d", "gas", "Gas edges"),
    ):
        op = load_npz(a.graphs / f"graph_{'joint_gas' if name == 'gas' else name}.npz")
        edges = triu(op, k=1, format="coo")
        take = region[edges.row] & region[edges.col]
        weights = -edges.data[take]
        nodes = np.column_stack((edges.row[take], edges.col[take]))
        keep = weights >= np.quantile(weights, 0.42)
        lc = LineCollection(
            coordinates[nodes[keep]],
            cmap="viridis",
            linewidths=0.35 + 1.3 * weights[keep] / weights[keep].max(),
        )
        lc.set_array(weights[keep])
        ax = axs[name]
        ax.add_collection(lc)
        ax.scatter(lon[region], lat[region], c="#424951", s=2.0)
        ax.set(xlim=(27, 14), ylim=(-3, 6), xticks=(15, 20, 25), yticks=(-2, 2, 5))
        panel(ax, letter, title)
    fig.text(0.008, 0.83, "$b$ [deg]", rotation=90, va="center")
    epochs = [
        epoch_fit(a.new / f"results/production/{e}/calibrated_base_full.fits")
        for e in ("early", "late")
    ]
    keep = epochs[0][-2]
    np.testing.assert_array_equal(keep, epochs[1][-2])
    residuals = [grouping(y - mu) / root for _, _, y, mu, root, _, _ in epochs]
    names, bank = graph_bank(a.graphs, {"retained": keep})
    joint = bank["retained"][names.index("joint_gas")]
    x, y = [r[0] for r in residuals]
    product = 0.5 * (x * (joint @ y) + y * (joint @ x))
    k = read(a.current / "fine_cross_epoch/cross_epoch_graphs.json")["models"][
        "calibrated_base"
    ]
    np.testing.assert_allclose(
        product.sum(), k["observed_cross_power"][2][0], atol=1e-8
    )
    _, filtered = spectral_filters(joint, (x + y) / 2)
    for letter, name, value, title, val_norm in (
        ("e", "early", x, "Early residual", TwoSlopeNorm(0.0, -4.5, 4.5)),
        ("f", "late", y, "Late residual", TwoSlopeNorm(0.0, -4.5, 4.5)),
        ("g", "cross", product, "Local gas-graph cross-power", signed(product, 98.5)),
        (
            "h",
            "filtered",
            filtered,
            "Intermediate-scale residual",
            signed(filtered, 98.5),
        ),
    ):
        z = np.full(4320, np.nan)
        z[keep] = value
        ax = axs[name]
        im = map_panel(
            ax, z.reshape(24, 180), limits, cmap="RdBu_r", norm=val_norm, axis=False
        )
        panel(ax, letter, title)
        ax.set_xticks((-60, 0, 60))
        ax.tick_params(
            labelbottom=name in ("cross", "filtered"),
            labelleft=name in ("early", "cross"),
        )
        if name in ("early", "cross"):
            ax.set_ylabel("$b$ [deg]")
        if name != "early":
            fig.colorbar(im, ax=ax, pad=0.025, shrink=0.82)
    ax = axs["series"]
    x = np.arange(4)
    for name, color, j in (("Angular", DARK, 1), ("Joint gas", BLUE, 2)):
        central = np.array(k["observed_cross_power"][j])
        low, high = np.array(k["conditional_null_p025_p975"])[:, j]
        ax.plot(x, central, "o-", color=color, lw=1.2, ms=3, label=name + " observed")
        ax.fill_between(x, low, high, color=color, alpha=0.17)
    ax.set(
        xticks=x,
        xticklabels=ENERGY_NAMES,
        xlabel="Reconstructed energy [GeV]",
        ylabel="Bilinear cross-power",
    )
    ax.legend(ncols=2, frameon=False)
    panel(
        ax, "i", "Independently refitted epochs, with conditional central 95% intervals"
    )
    return fig


def holdout_figure(a):
    args = SimpleNamespace(
        atlas=a.previous / "results/lat104/base_min_full.fits",
        unknown_atlas=a.previous / "results/lat104_xco/trial_radial_xco_full.fits",
        new_fold=a.previous / "foreground_fold104",
        old_fold=a.old / "fold104_physics_graph",
    )
    base, root, basis, bank, unknown, _ = assemble(args)
    group_list, labels, vectors = [], [], []
    for group, models in bank.items():
        group_list.extend([group] * len(models))
        labels.extend(
            f"{group[:3]}{j // 2 + 1}{'c' if j % 2 == 0 else 'r'}"
            for j in range(len(models))
        )
        vectors.extend((models.sum(axis=1) - base).reshape(len(models), -1) / root)
    projected = perpendicular(np.asarray(vectors), basis)
    target = perpendicular((unknown - base).reshape(1, -1) / root, basis)
    centered = projected - projected.mean(axis=0)
    _, singular, right = np.linalg.svd(centered, full_matrices=False)
    pcs = centered @ right[:2].T
    outside = (target - projected.mean(axis=0)) @ right[:2].T
    correlation = np.corrcoef(projected)
    observed = read(a.current / "graph_holdout/holdout_geometry.json")["results"]
    h = observed["graph"]
    fig, axes = plt.subplots(2, 2, figsize=(7.25, 5.55), layout="constrained")
    ax = axes[0, 0]
    colors = ("#257483", "#a65637", "#775f98", "#658c39")
    for g, color in zip(bank, colors):
        j = np.flatnonzero(np.array(group_list) == g)
        for sub in j[::2]:
            ax.plot(pcs[sub : sub + 2, 0], pcs[sub : sub + 2, 1], color=color, lw=0.8)
        for m, marker in ((0, "o"), (1, "^")):
            ax.scatter(
                *pcs[j[m::2]].T,
                color=color,
                marker=marker,
                s=23,
                label=g if m == 0 else None,
            )
    ax.scatter(*outside.ravel(), marker="X", color=DARK, s=30, label="alternate")
    variance = 100 * singular[:2] ** 2 / (singular @ singular)
    ax.set(xlabel=f"PC 1 ({variance[0]:.1f}%)", ylabel=f"PC 2 ({variance[1]:.1f}%)")
    ax.legend(fontsize=6, ncols=2, frameon=False)
    panel(ax, "a", "Projected models (circle: conventional)")
    ax = axes[0, 1]
    image = ax.imshow(correlation, cmap="RdBu_r", norm=TwoSlopeNorm(0, -1, 1))
    ax.set(
        xticks=np.arange(len(labels)),
        yticks=np.arange(len(labels)),
        xticklabels=labels,
        yticklabels=labels,
    )
    ax.tick_params(axis="x", labelrotation=75)
    panel(ax, "b", "Model feature correlation")
    fig.colorbar(image, ax=ax, shrink=0.76)
    ax = axes[1, 0]
    x = np.arange(len(h))
    for name, color, marker, offset in (
        ("matched", "#333838", "o", -0.17),
        ("graph", BLUE, "s", 0.0),
        ("unit_matched", RED, "^", 0.17),
    ):
        rows = [observed[name][k] for k in h]
        v = np.array([r["balanced_accuracy"] for r in rows])
        lo, hi = np.array([r["balanced_accuracy_repeat_poisson_95"] for r in rows]).T
        ax.errorbar(
            x + offset,
            v,
            yerr=np.maximum(0, np.stack((v - lo, hi - v))),
            color=color,
            fmt=marker,
            ms=3,
            lw=0.65,
            capsize=2,
            label=name.replace("_", " "),
        )
    ax.axhline(0.5, color=DARK, lw=0.6, ls=":")
    ax.set(
        xticks=x,
        xticklabels=[k[:9] for k in h],
        ylim=(0.42, 1.05),
        ylabel="Balanced accuracy",
    )
    ax.legend(ncols=2, fontsize=6, frameon=False, loc="upper left")
    panel(ax, "c", "Test entire withheld provenance groups")
    ax.text(
        0.98,
        0.035,
        "Known-class combined gain: +8.63 pp",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        color=BLUE,
        fontsize=6,
    )
    ax = axes[1, 1]
    for group, c in zip(h, colors):
        row = h[group]
        s = row["in_family_distance_sensitivity"]
        x2 = [row["coverage"], s["coverage"]]
        y2 = [row["unknown_false_acceptance"], s["unknown_false_acceptance"]]
        ax.plot(x2, y2, "o-", color=c, lw=0.85, ms=3, label=group)
        ax.scatter(x2[1], y2[1], facecolor="white", edgecolor=c, s=16, zorder=5)
    ax.set(
        xlim=(0, 1.04),
        ylim=(-0.055, 1.03),
        xlabel="Known held-out coverage",
        ylabel="Alternate acceptance",
    )
    panel(ax, "d", "Tightened graph cut (open points)")
    return fig


def masks(path, member):
    with tarfile.open(path) as archive, archive.extractfile(member) as data:
        circles = np.loadtxt(data)
    centres = SkyCoord(
        circles[:, 0] * u.deg, circles[:, 1] * u.deg, frame="icrs"
    ).galactic
    return centres, circles[:, 2]


def matched_figure(a):
    matched = read(a.current / "matched/matched_photons.json")[
        "geometric_coverage_and_profiles"
    ]
    tev = read(a.current / "tev_ensemble/tev_nuclear_scenarios.json")
    populations = read(
        a.root / "results/cycle3/populations/population_consistency.json"
    )
    archives = {
        "WCDA": (a.wcda, "anc/Mask.txt"),
        "KM2A": (a.previous / "lhaaso/km2a-source-v2.tar.gz", "anc/mask.txt"),
    }
    fig, axs = plt.subplot_mosaic(
        [["m", "m"], ["iw", "ow"], ["ik", "ok"], ["ia", "oa"]],
        figsize=(7.25, 8.0),
        layout="constrained",
        height_ratios=(1.15, 1.65, 1.65, 1.1),
    )
    ax = axs["m"]
    lon = np.arange(12.125, 238, 0.25)
    lat = np.arange(-6.875, 7, 0.25)
    field = car_strip(sky_cube(a.new, "calibrated_radial")[4], lon, lat)
    positive = field[field > 0]
    im = map_panel(
        ax,
        field,
        extent(lon, lat),
        cmap="cividis",
        norm=LogNorm(*np.percentile(positive, [1, 99.7])),
        axis=True,
        reverse=False,
    )
    angles = np.arange(361) * u.deg
    for instrument, color, ls in (("WCDA", "#8ef1de", "-"), ("KM2A", "#ffd886", "--")):
        location, radii = masks(*archives[instrument])
        for centre, r in zip(location, radii):
            if centre.l.deg < 7 or centre.l.deg > 243:
                continue
            edge = centre.directional_offset_by(angles, r * u.deg)
            ax.plot(edge.l.deg, edge.b.deg, ls, lw=0.50, color=color, alpha=0.9)
        ax.plot([], [], ls, color=color, lw=1.1, label=instrument + " exclusions")
    for l in (15, 125, 235):
        ax.vlines(l, -5, 5, linewidth=0.7, color="white")
    ax.hlines((-5, 5), 15, 235, linewidth=0.7, color="white")
    ax.text(50, 5.8, "Inner", color="white")
    ax.text(174, 5.8, "Outer", color="white")
    ax.legend(
        ncols=2,
        loc="lower center",
        facecolor="#2f414a",
        labelcolor="white",
        framealpha=0.96,
    )
    ax.set(xlim=(12, 238), ylim=(-7, 7), yticks=(-5, 0, 5))
    panel(ax, "a", "Matched LAT windows and published LHAASO source circles")
    fig.colorbar(
        im,
        ax=ax,
        pad=0.02,
        label=r"10 GeV intensity [ph cm$^{-2}$ s$^{-1}$ sr$^{-1}$ MeV$^{-1}$]",
    )
    for j, (region, short) in enumerate((("inner", "i"), ("outer", "o"))):
        for k, (inst, key) in enumerate((("WCDA", "w"), ("KM2A", "k"))):
            ax = axs[short + key]
            points = tev["observed"][inst][region]
            e = np.array(points["mean_energy_TeV"])
            errors = np.array([points["stat_error_lower"], points["stat_error_upper"]])
            y = np.array(points["flux"]) * e**2
            ax.errorbar(
                e,
                y,
                yerr=e**2 * np.hypot(errors, points["systematic_error"]),
                fmt="none",
                color="#90969b",
                linewidth=0.8,
            )
            ax.errorbar(
                e,
                y,
                yerr=e**2 * errors,
                fmt="o",
                color=DARK,
                ms=2.7,
                lw=0.9,
                label=inst,
            )
            for family, model, color in (
                ("conventional", "base", BLUE),
                ("radial", "radial", RED),
            ):
                m = matched[region][inst]["0.8"]["models"]["calibrated_" + model]
                v = m["GeV_intensity_at_unit_scale"]
                ex = np.array(v["energy_TeV"])
                pan = m["LAT"]["normalization"]
                ax.plot(
                    ex,
                    np.array(v["total_hadronic_per_TeV_cm2_s_sr"]) * ex**2 * pan,
                    color=color,
                    lw=1.2,
                    label=family if j == k == 0 else None,
                )
                r = tev["models"][family]["survey"][inst]["regions"][region]
                et = np.array(r["energy_TeV"])
                model_intensity = np.array(r["hadronic_intensity_per_TeV_cm2_s_sr"])
                scenario = np.array(
                    [
                        v["survey"][inst]["regions"][region][
                            "hadronic_intensity_per_TeV_cm2_s_sr"
                        ]
                        for name, v in tev["models"].items()
                        if name.startswith(family + "_soft_")
                    ]
                )
                ax.fill_between(
                    et,
                    et**2 * scenario.min(axis=0) * pan,
                    et**2 * scenario.max(axis=0) * pan,
                    color=color,
                    alpha=0.2,
                    linewidth=0,
                )
                ax.plot(et, et**2 * model_intensity, color=color, ls=":", lw=1.1)
                ax.plot(et, et**2 * model_intensity * pan, color=color, ls="--", lw=1.1)
                if j == k == 0 and model == "base":
                    np.testing.assert_allclose(populations["wcda_energy_TeV"], et)
                    # The sum of population-wise medians is a representative scenario.
                    additional = sum(
                        np.asarray(v[1])
                        for v in populations[
                            "wcda_inner_differential_intensity_quantiles"
                        ].values()
                    )
                    ax.plot(
                        et,
                        et**2 * (model_intensity * pan + additional),
                        color="#547144",
                        ls="-.",
                        lw=1.1,
                        label="+ unresolved example",
                    )
            ax.set(
                xscale="log", yscale="log", xlim=(0.002, 1000), xlabel="Energy [TeV]"
            )
            if j == 0:
                ax.set_ylabel(r"$E^2 I$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]")
            if j == k == 0:
                ax.legend(ncols=2, frameon=False)
            panel(ax, "bcde"[2 * k + j], f"{region.title()} | {inst} geometry")
        ax = axs[short + "a"]
        for k, inst in enumerate(("WCDA", "KM2A")):
            for z, (model, color) in enumerate((("base", BLUE), ("radial", RED))):
                m = matched[region][inst]["0.8"]["models"]["calibrated_" + model]
                lat = m["LAT"]
                tab = m["TeV"]["hadronic_scale"]["0.0"]["0.5"]
                low, high = lat["conditional_3p84_range"]
                x = np.array([2 * k, 2 * k + 1]) + (0.15 * z - 0.075)
                yy = [lat["normalization"], tab["normalization"]]
                ss = tab["conditional_normalization_sd"]
                ax.errorbar(
                    x,
                    yy,
                    yerr=[[yy[0] - low, ss], [high - yy[0], ss]],
                    fmt="o",
                    color=color,
                    ms=3,
                    lw=0.7,
                    capsize=2,
                )
        ax.axhline(1, color=DARK, lw=0.6, ls=":")
        ax.set(
            xticks=range(4),
            xticklabels=("LAT", "WCDA", "LAT", "KM2A"),
            ylabel="Hadronic multiplier",
            ylim=(0, 3.8),
        )
        panel(ax, "fg"[j], f"{region.title()} fitted multipliers")
    return fig


def tracks_figure(a):
    fig, axes = plt.subplots(3, 2, figsize=(7.25, 7.25), layout="constrained")
    a_hp = HEALPix(nside=32, order="ring", frame="galactic")
    lon = np.linspace(-180, 180, 410)
    lat = np.linspace(-90, 90, 192)
    gl, gb = np.meshgrid(lon, lat)
    hp_index = a_hp.lonlat_to_healpix((gl % 360) * u.deg, gb * u.deg)
    spectral = [[], []]
    maps = []
    for j, member in enumerate(("conventional", "radial")):
        folder = a.new / f"emission_muon_{member}"
        with (
            fits.open(folder / "neutrino_hi_energy_cube.fits") as hi,
            fits.open(folder / "neutrino_h2_energy_cube.fits") as h2,
        ):
            values = np.stack(
                [x.data.field(0) + y.data.field(0) for x, y in zip(hi[1:], h2[1:])]
            )
            en = np.array([row.header["ENERGY"] for row in hi[1:]]) * u.J
            energy = en.to_value(u.TeV)
            spectral[j] = values.mean(axis=1) * 0.1 * energy**2
            j10 = np.argmin(abs(energy - 10))
            maps.append(values[j10][hp_index] * 0.1 * energy[j10] ** 2)
    ax = axes[0, 0]
    norm = LogNorm(*np.percentile(maps[1][maps[1] > 0], [2, 99.7]))
    im = map_panel(ax, maps[1], (-180, 180, -90, 90), cmap="magma", norm=norm)
    panel(ax, "a", r"Earth $\nu_\mu+\bar{\nu}_\mu$ intensity, 10 TeV")
    fig.colorbar(
        im, ax=ax, shrink=0.8, label=r"$E^2 I$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]"
    )
    ax = axes[0, 1]
    for label, spec, c in zip(("Conventional", "Radial"), spectral, (BLUE, RED)):
        ax.loglog(energy, spec, color=c, lw=1.1, label=label)
    ax.legend(frameon=False)
    ax.set(
        xlabel="True energy [TeV]",
        ylabel=r"Mean $E^2 I$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]",
    )
    panel(ax, "b", "Solid-angle averaged true spectra")
    with np.load(a.current / "tracks/response_82034/flavored_response.npz") as data:
        response = [
            (data[f"{m}_hi"] + data[f"{m}_h2"]).sum(axis=(0, 1, 3, 4))
            for m in ("conventional", "radial")
        ]
    dec = np.rad2deg(np.arcsin(np.linspace(-1, 1, 25)))
    ra = np.linspace(0, 360, 73)
    ax = axes[1, 0]
    im = ax.pcolormesh(
        ra,
        dec,
        response[1],
        cmap="cividis",
        norm=LogNorm(*np.percentile(response[1][response[1] > 0], [2, 99.8])),
        rasterized=True,
    )
    panel(ax, "c", "Expected reconstructed radial events")
    fig.colorbar(im, ax=ax, shrink=0.8, label="Unit-normalization tracks per cell")
    ax = axes[1, 1]
    normalized = [q / q.sum() for q in response]
    total = normalized[1] - normalized[0]
    change = total - total.mean(axis=1, keepdims=True)
    np.testing.assert_allclose(change.sum(axis=1), 0, atol=1e-17)
    im = ax.pcolormesh(
        ra, dec, change, cmap="RdBu_r", norm=signed(change, 99.2), rasterized=True
    )
    fig.colorbar(im, ax=ax, shrink=0.8, label="Probability difference per cell")
    panel(ax, "d", "RA-conditioned angular difference")
    for ax in axes[1]:
        ax.set(
            xlabel="Reconstructed RA [deg]",
            ylabel="Declination [deg]",
            xticks=(0, 90, 180, 270, 360),
            yticks=(-60, -30, 0, 30, 60),
        )
    ax = axes[2, 0]
    response_path = a.previous / "public_tracks/dr2/irfs/IC86_effectiveArea.csv"
    elo, ehi, dlo, dhi, area = np.loadtxt(response_path).T
    for log_energy, color in ((4.0, BLUE), (5.0, RED), (6.0, DARK)):
        use = (elo <= log_energy) & (log_energy < ehi)
        order = np.argsort(dlo[use])
        yy = np.r_[dlo[use][order], dhi[use][order][-1]]
        ax.stairs(
            np.where(area[use][order] > 0, area[use][order], np.nan),
            yy,
            color=color,
            lw=0.9,
            label=f"{10 ** (log_energy - 3):g} TeV",
        )
    ax.set(
        yscale="log",
        xlabel="True declination [deg]",
        ylabel=r"IC86 effective area [cm$^2$]",
    )
    ax.legend(frameon=False, ncols=3)
    panel(ax, "e", "Public acceptance by true direction")
    ax = axes[2, 1]
    d = read(a.current / "tracks/conditional_validation.json")["pooling"]
    keys = ("fine", "primary", "coarse")
    x = np.arange(len(keys))
    for i, (name, key, color) in enumerate(
        (
            ("First integration", "asimov_distance_250", BLUE),
            (
                "Independent integration",
                "independent_integration_asimov_distance_250",
                RED,
            ),
        )
    ):
        ax.plot(
            x + (0.065 if i else -0.065),
            [d[q][key] for q in keys],
            "o-",
            color=color,
            lw=0.8,
            ms=4,
            label=name,
        )
    ax.set(
        xticks=x,
        xticklabels=("Fine", "Primary", "Coarse"),
        ylim=(0, None),
        ylabel="Conditional Asimov distance",
        xlabel="Response pooling",
    )
    ax.legend(frameon=False, fontsize=6)
    panel(ax, "f", "Reference public shapes at 250 events")
    return fig


def discrepancy_figure(a):
    file = a.previous / "results/lat104_calibrated/calibrated_radial_full.fits"
    if not file.is_file():
        file = a.new / "results/production/early/calibrated_radial_full.fits"
    with fits.open(file) as h:
        nominal = h["DESIGN"].data
        coeff = h["PARAMETERS"].data
        scale = next(
            coeff[key]
            for key in coeff.names
            if key.upper() == "AMPLITUDE" or key.upper() == "SCALE"
        )
        parts = nominal * scale[:, None, None, None]
        limits = bounds(h[0])
    folder = a.previous / "foreground_fold104"
    co = fits.getdata(folder / "original_radial_h2_const/prediction.fits").astype(float)
    ic = fits.getdata(
        a.previous / "results/lat104/gamma_optimized_min_full.fits", "DESIGN"
    )[2].astype(float)
    sources = [
        fits.getdata(
            a.previous / f"bright_fold104/source_{j:02d}/prediction.fits"
        ).astype(float)
        for j in range(8)
    ]
    labels = ("CO and gas", "IC and sources", "Response", "Combined")
    rng = np.random.default_rng(20261201)
    first = parts.sum(axis=0)[:4].sum(axis=0)
    alterations = []
    for key in SCENARIOS:
        output = alternate_world(
            rng, parts, co, ic, sources, (key,) if key != "combined" else SCENARIOS[:-1]
        )
        alterations.append(100 * (output[:4].sum(axis=0) - first) / first)
    response_rng = np.random.default_rng(20261202)
    response_examples = []
    for _ in range(31):
        candidate = alternate_world(response_rng, parts, co, ic, sources, ("response",))
        response_examples.append(100 * (candidate[:4].sum(axis=0) - first) / first)
    standard_deviation = np.std(response_examples, axis=(1, 2))
    response = response_examples[np.argsort(standard_deviation)[15]]
    response_offset = float(np.median(response))
    alterations[2] = response - response_offset
    fig, axs = plt.subplot_mosaic(
        [["a", "b"], ["c", "d"], ["e", "e"]],
        figsize=(7.25, 5.55),
        layout="constrained",
        height_ratios=(0.88, 0.88, 2.3),
    )
    norm = signed(np.stack(alterations), 98.5)
    shared_im = None
    for letter, name, field in zip("abcd", labels, alterations):
        ax = axs[letter]
        im = map_panel(
            ax,
            field,
            limits,
            cmap="RdBu_r",
            norm=signed(field, 99.0) if letter == "c" else norm,
            axis=False,
        )
        if letter == "c":
            fig.colorbar(im, ax=ax, shrink=0.8, pad=0.018, label="From median [pp]")
            name = f"Response (median {response_offset:+.2f}%)"
        else:
            shared_im = im
        panel(ax, letter, name)
        ax.tick_params(labelbottom=letter in "cd", labelleft=letter in "ac")
        if letter in "cd":
            ax.set_xlabel("$l$ [deg]")
        if letter in "ac":
            ax.set_ylabel("$b$ [deg]")
    fig.colorbar(
        shared_im,
        ax=[axs[c] for c in "abd"],
        shrink=0.75,
        label="Other count changes [%]",
    )
    ax = axs["e"]
    record = read(a.current / "discrepancy/foreground_worlds.json")
    rng = np.random.default_rng(42)
    with np.load(a.current / "discrepancy/foreground_worlds.npz") as arcs:
        for i, name in enumerate(SCENARIOS):
            for j, (m, c) in enumerate(
                (("released_radial", BLUE), ("calibrated_radial", RED))
            ):
                values = arcs[f"{m}_{name}"][:, -1]
                row = i + (j - 0.5) * 0.34
                ax.scatter(
                    values,
                    row + rng.uniform(-0.105, 0.105, len(values)),
                    s=4,
                    color=c,
                    alpha=0.25,
                )
                lo, mid, hi = np.quantile(values, [0.025, 0.50, 0.975])
                ax.errorbar(
                    mid,
                    row,
                    xerr=[[mid - lo], [hi - mid]],
                    fmt="o",
                    color=c,
                    capsize=3,
                    ms=3,
                    lw=1.2,
                    label=m.split("_")[0].title() if i == 0 else None,
                )
    ax.axvline(record["observed_calibration_shift"], ls="--", color=DARK, lw=1.0)
    ax.text(
        record["observed_calibration_shift"], -0.9, "observed", ha="left", color=DARK
    )
    ax.set(
        yticks=np.arange(4),
        yticklabels=labels,
        ylim=(3.52, -1.04),
        xlabel=r"$\Delta D_{\rm calibrated}-\Delta D_{\rm original}$",
    )
    ax.legend(frameon=False, ncols=2, loc="lower right")
    panel(ax, "e", "Refitted count worlds by generating bank")
    return fig


def diagnostics():
    return [
        (graph_figure, "graphs"),
        (holdout_figure, "holdout"),
        (matched_figure, "photons"),
        (tracks_figure, "tracks"),
        (discrepancy_figure, "worlds"),
    ]
