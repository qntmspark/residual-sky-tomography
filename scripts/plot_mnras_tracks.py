"""Native angular fields and publication layouts for the IceTracks comparison."""

import json
from hashlib import sha256

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, LogNorm, Normalize, SymLogNorm
from matplotlib.ticker import LogLocator, NullFormatter
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy_healpix import HEALPix
import numpy as np

from plot_final_figures import panel


TRACK_CMAP = LinearSegmentedColormap.from_list(
    "track_difference", ["#153361", "#366f9e", "#9fc4d3", "#f0efec",
                         "#f6b461", "#c74725", "#691b2e"])
TENSOR_SHAPE = (3, 14, 24, 3, 3, 72)
RA_CENTER, TRANSITION = 270., .0001


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def native_earth(folder):
    paths = [folder / f"neutrino_{gas}_energy_cube.fits" for gas in ("hi", "h2")]
    with fits.open(paths[0]) as hi, fits.open(paths[1]) as h2:
        energies = (np.array([ext.header["ENERGY"] for ext in hi[1:]]) * u.J).to_value(u.TeV)
        index = np.argmin(abs(energies - 10)) + 1
        energy = energies[index - 1]
        arrays = []
        for file in (hi, h2):
            sky = file[index]
            assert (sky.header["NSIDE"], sky.header["ORDERING"], sky.header["COORDSYS"]) == (32, "RING", "G")
            assert sky.header["ENERGY"] == hi[index].header["ENERGY"]
            unit = u.Unit(sky.columns[0].unit)
            intensity = np.asarray(sky.data.field(0), dtype=float)
            arrays.append((intensity * unit).to_value(u.TeV**-1 * u.cm**-2 * u.s**-1 * u.sr**-1))
    return energy, sum(arrays) * energy**2, {p.name: digest(p) for p in paths}


def area_grid(data):
    elo, ehi, dlo, dhi, area = np.asarray(data).T
    e = np.unique(np.r_[elo, ehi])
    d = np.unique(np.r_[dlo, dhi])
    ii, jj = np.searchsorted(e, elo), np.searchsorted(d, dlo)
    if (np.any(e[ii + 1] != ehi) or np.any(d[jj + 1] != dhi)
            or len(set(zip(ii, jj))) != len(area) or np.any(~np.isfinite(area)) or np.any(area < 0)):
        raise ValueError("Invalid or overlapping effective-area cells")
    grid = np.full((len(e) - 1, len(d) - 1), np.nan)
    grid[ii, jj] = area
    return 10 ** (e - 3), d, grid


def track_fields(source, expected):
    """Collapse true energy, season, reconstructed energy and angular error."""
    fields, component_counts = [], {}
    with np.load(source) as tensors:
        for model in ("conventional", "radial"):
            terms = []
            for gas in ("hi", "h2"):
                name = f"{model}_{gas}"
                tensor = tensors[name]
                if tensor.shape != TENSOR_SHAPE or np.any(~np.isfinite(tensor)) or np.any(tensor < 0):
                    raise ValueError(f"Invalid track tensor {name}")
                per_energy = tensor.sum(axis=(1, 2, 3, 4, 5))
                np.testing.assert_allclose(per_energy, expected[name], rtol=1e-13, atol=0)
                component_counts[name] = per_energy.tolist()
                terms.append(tensor.sum(axis=(0, 1, 3, 4)))
            fields.append(sum(terms))
    counts = np.asarray(fields)
    normalized = counts / counts.sum(axis=(1, 2), keepdims=True)
    np.testing.assert_allclose(normalized.sum(axis=(1, 2)), 1, rtol=0, atol=3e-16)
    difference = normalized[1] - normalized[0]
    conditioned = difference - difference.mean(axis=1, keepdims=True)
    np.testing.assert_allclose(conditioned.sum(axis=1), 0, atol=1e-17)
    return counts, conditioned, component_counts


def native_mollweide(field, center):
    """Permute whole equal-solid-angle native cells into astronomical RA order."""
    ndec, nra = field.shape
    step = 360 / nra
    if not np.isclose(center / step, round(center / step), rtol=0, atol=1e-12):
        raise ValueError("Choose a center whose seam falls on a native cell edge")
    x = np.linspace(-180., 180., nra + 1)
    native_column = np.floor((center - (x[:-1] + x[1:]) / 2) % 360 / step).astype(int)
    assert len(np.unique(native_column)) == nra
    y = np.arcsin(np.linspace(-1., 1., ndec + 1))
    mapped = field[:, native_column]
    np.testing.assert_allclose(mapped.sum(), field.sum(), rtol=2e-15, atol=1e-17)
    return np.deg2rad(x), y, mapped


def native_render_mesh(x, y, values, subdivision=10):
    """Tessellate curved projection edges while retaining constant native-cell color."""
    render_x = np.linspace(x[0], x[-1], (len(x)-1)*subdivision + 1)
    render_y = np.arcsin(np.linspace(-1., 1., (len(y)-1)*subdivision + 1))
    rendered = np.repeat(np.repeat(values, subdivision, axis=0), subdivision, axis=1)
    omega = np.diff(np.sin(render_y))[:, None] * np.diff(render_x)[None, :]
    native_area = (x[-1] - x[0]) * 2 / values.size
    np.testing.assert_allclose((rendered * omega).sum() / native_area, values.sum(),
                               atol=2e-14, rtol=2e-14)
    return render_x, render_y, rendered


def setup_sky(ax, center, galactic=False):
    ax.set_longitude_grid(60)
    ax.set_latitude_grid(30)
    ax.grid(color="#607181", ls=(0, (1, 3)), lw=.55, alpha=.62)
    ax.tick_params(axis="both", labelbottom=False, labelleft=False)
    for offset in (-120, 0, 120):
        label = (center - offset) % 360
        if galactic:
            label = (label + 180) % 360 - 180
        # Positions are relative to the projection box and outside the data.
        title = rf"$ {label:g}^\circ$"
        if offset == 0:
            label_code = "l" if galactic else r"\alpha"
            title = rf"$ {label_code}={label:g}^\circ$"
        ax.text(.5 + offset / 360, -.035, title, transform=ax.transAxes,
                ha="center", va="top", fontsize=6.35)
    for lat in (-60, 0, 60):
        y = ax.transAxes.inverted().transform(ax.transData.transform((0, np.deg2rad(lat))))[1]
        label = rf"$ {lat:+g}^\circ$"
        if lat == 0:
            label_code = "b" if galactic else r"\delta"
            label = rf"$ {label_code}=0^\circ$"
        ax.text(-.015, y, label,
                transform=ax.transAxes, va="center", ha="right", fontsize=6.0)
    ax.spines["geo"].set_linewidth(.56)


def plane_trace(ax, center):
    g = SkyCoord(l=np.arange(361.) * u.deg, b=np.zeros(361) * u.deg, frame="galactic").icrs
    x = (center - g.ra.deg + 180) % 360 - 180
    cuts = np.flatnonzero(abs(np.diff(x)) > 180) + 1
    for off, lat in zip(np.split(x, cuts), np.split(g.dec.rad, cuts)):
        ax.plot(np.deg2rad(off), lat, color="#292d37", lw=.52, ls=(0, (2, 2)), alpha=.76)


def tracks(earth, area, response, layout="B", projection="symlog"):
    energy, true_field = earth
    en, dec, aeff = area
    counts, difference, _ = response
    fig = plt.figure(figsize=(7.05, {"A": 4.15, "B": 4.62, "C": 5.15}[layout]))
    if layout == "A":
        locations = {"a": (.08,.56,.22,.29), "c": (.39,.56,.22,.29), "d": (.70,.56,.22,.29),
                     "b": (.325,.11,.35,.31)}
    elif layout == "B":
        locations = {"a": (.10,.65,.34,.25), "b": (.615,.615,.27,.285),
                     "c": (.078,.17,.38,.345), "d": (.568,.17,.38,.345)}
    else:
        locations = {"a": (.095,.55,.36,.34), "b": (.112,.13,.31,.30),
                     "c": (.57,.55,.38,.34), "d": (.57,.13,.38,.34)}

    def add_map(letter, x, y, native, norm, cmap, center, title, quantity,
                *, galactic=False, ticks=None, labels=None):
        l, bottom, width, height = locations[letter]
        ax = fig.add_axes((l, bottom, width, height), projection="mollweide")
        if not galactic:
            x, y, native = native_render_mesh(x, y, native)
        im = ax.pcolormesh(x, y, native, norm=norm, cmap=cmap, rasterized=True, shading="flat")
        setup_sky(ax, center, galactic=galactic)
        if not galactic:
            plane_trace(ax, center)
        panel(ax, letter, title)
        y0 = ax.get_position().y0
        cax = fig.add_axes((l + .065 * width, y0 - .062, width * .87, .013))
        cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=ticks)
        cb.ax.tick_params(length=2.3, pad=1.7, labelsize=6.3)
        if labels is not None:
            cb.set_ticks(ticks, labels=labels)
        cb.set_label(quantity, fontsize=7.1, labelpad=1.1)

    hp = HEALPix(nside=32, order="ring", frame="galactic")
    lon, lat = np.linspace(-180, 180, 361), np.linspace(-90, 90, 181)
    pixels = hp.lonlat_to_healpix((-(lon[:-1] + lon[1:]) / 2 % 360)[None, :] * u.deg,
                                 ((lat[:-1] + lat[1:]) / 2)[:, None] * u.deg)
    positive = true_field[true_field > 0]
    add_map("a", np.deg2rad(lon), np.deg2rad(lat), true_field[pixels],
            LogNorm(positive.min(), positive.max()), "magma", 0, rf"Earth $\nu_\mu+\bar\nu_\mu$, {energy:.0f} TeV",
            r"$E^2 I_\nu$ [TeV cm$^{-2}$ s$^{-1}$ sr$^{-1}$]", galactic=True)

    l, bottom, width, height = locations["b"]
    ax = fig.add_axes((l, bottom, width, height))
    positive = aeff[aeff > 0]
    state = np.ma.masked_where(~np.isfinite(aeff) | (aeff != 0), np.zeros_like(aeff))
    ax.pcolormesh(dec, en, state, cmap=ListedColormap(["#d9dce0"]), shading="flat", rasterized=True)
    im = ax.pcolormesh(dec, en, np.ma.masked_invalid(np.where(aeff > 0, aeff, np.nan)),
                      cmap="viridis", norm=LogNorm(positive.min(), positive.max()), rasterized=True)
    ax.set(yscale="log", xlim=(-90, 90), xticks=[-60, 0, 60],
           xlabel=r"True declination $\delta$ [deg]", ylabel="True energy [TeV]")
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=6))
    ax.yaxis.set_minor_formatter(NullFormatter())
    panel(ax, "b", "IceTracks IC86 effective area")
    cax = fig.add_axes((l + width + .009, bottom, .010, height))
    cb = fig.colorbar(im, cax=cax, ticks=[1, 1e2, 1e4, 1e6, 1e8])
    cb.set_label(r"$A_{\rm eff}$ [cm$^2$]", labelpad=2)
    cb.ax.tick_params(labelsize=6.2, length=2.2, pad=1.5)
    ax.text(.035, .035, "Gray: zero", transform=ax.transAxes, fontsize=6.4, va="bottom")

    radial = counts[1]
    x, y, on_sky = native_mollweide(radial, RA_CENTER)
    add_map("c", x, y, on_sky, LogNorm(radial[radial > 0].min(), radial.max()), "plasma", RA_CENTER,
            "Radial expected tracks", "Unit-amplitude tracks per native cell", ticks=[1e-5, 1e-3, 1e-1, 10])
    x, y, on_sky = native_mollweide(difference, RA_CENTER)
    vmax = np.max(abs(difference))
    norm = (SymLogNorm(TRANSITION, linscale=.55, vmin=-vmax, vmax=vmax)
            if projection == "symlog" else Normalize(-vmax, vmax))
    ticks = [-.02, -.001, -TRANSITION, 0, TRANSITION, .001, .02]
    labels = [r"$-.02$", r"$-10^{-3}$", r"$-10^{-4}$", "$0$", r"$10^{-4}$", r"$10^{-3}$", r"$.02$"]
    if projection == "linear":
        ticks, labels = [-.02, -.01, 0., .01, .02], None
    add_map("d", x, y, on_sky, norm, TRACK_CMAP, RA_CENTER,
            "RA-conditioned transport difference", r"$\Delta p$ per native cell", ticks=ticks, labels=labels)
    return fig


def capture_track_inputs(source, area_path, earth_dir, out, paper_inputs):
    energy, earth_field, files = native_earth(earth_dir)
    area = area_grid(np.loadtxt(area_path))
    metadata = json.loads(source.with_suffix(".json").read_text(encoding="utf-8"))
    response = track_fields(source, metadata["expected_unit_amplitude_track_counts_by_stratum"])
    counts, difference, components = response
    for row in (*counts, difference):
        native_render_mesh(*native_mollweide(row, RA_CENTER))
    np.savez_compressed(paper_inputs, energy_tev=energy, intensity=earth_field)
    record = {
        "earth": {"energy_TeV": float(energy), "NSIDE": 32, "ordering": "RING", "frame": "Galactic",
                  "unit": "TeV cm^-2 s^-1 sr^-1", "source_sha256": files},
        "effective_area": {"sha256": digest(area_path), "shape": list(area[2].shape),
                           "valid_zero_cells": int(np.sum(area[2] == 0)),
                           "missing_cells": int(np.sum(~np.isfinite(area[2]))),
                           "energy_TeV": [float(area[0][0]), float(area[0][-1])],
                           "declination_deg": [float(area[1][0]), float(area[1][-1])]},
        "tracks": {"response_sha256": digest(source), "native_tensor_shape": list(TENSOR_SHAPE),
                   "native_tensor_axes": ["true_energy_stratum", "season", "sin_dec",
                                          "reconstructed_energy", "angular_error", "ra"],
                   "components_by_true_energy": components, "unit_amplitude_totals": counts.sum(axis=(1,2)).tolist(),
                   "native_cell_sr": 4 * np.pi / (24 * 72), "Mollweide_center_RA_deg": RA_CENTER,
                   "RA_conditioned_max_row_sum": float(np.max(abs(difference.sum(axis=1)))),
                   "native_difference_bounds": [float(difference.min()), float(difference.max())],
                   "signed_color_limits": [-float(np.max(abs(difference))), float(np.max(abs(difference)))],
                   "signed_color_scale": "symmetric logarithmic", "transition": TRANSITION,
                   "clipped_cells": 0, "angular_interpolation": "none for reconstructed fields",
                   "native_rendering": "Boundary tessellation repeats each native value and preserves the solid-angle integral."},
    }
    out.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
