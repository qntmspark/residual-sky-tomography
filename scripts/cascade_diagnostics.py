"""Inventory IceCube 2023 and produce released-response and sky diagnostics."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import Galactic, SkyCoord
from astropy.io import fits
from astropy_healpix import HEALPix

from acquire import digests


MODELS = ("pi0", "kra5", "kra50")
LABELS = (r"$\pi^0$", r"KRA$_\gamma^5$", r"KRA$_\gamma^{50}$")
COLORS = ("#134b70", "#34847b", "#b25b34")


def numeric_csv(path):
    return np.loadtxt(path, delimiter=",")


def inventory(release, output):
    with (output / "icecube2023_inventory.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["file", "bytes", "sha256", "rows", "columns_or_code_cells", "header_or_imports"])
        for path in sorted(release.rglob("*")):
            if not path.is_file():
                continue
            rows = columns = header = ""
            if path.suffix == ".csv":
                with path.open(encoding="utf-8-sig", newline="") as table:
                    reader = csv.reader(table)
                    first = next(reader)
                    rows, columns = 1, len(first)
                    header = " | ".join(c.strip() for c in first) if any(c and c[0].isalpha() for c in first) else ""
                    for row in reader:
                        if row:
                            columns = max(columns, len(row))
                            rows += 1
            if path.suffix == ".ipynb":
                notebook = json.loads(path.read_text(encoding="utf-8"))
                code = [cell for cell in notebook["cells"] if cell["cell_type"] == "code"]
                rows, columns = len(notebook["cells"]), len(code)
                header = " | ".join(line.strip() for cell in code for line in cell["source"]
                                    if line.startswith(("import ", "from ")))
            hashes = digests(path)
            writer.writerow([path.relative_to(release).as_posix(), hashes["bytes"], hashes["sha256"],
                             rows, columns, header])


def response(release, output):
    result = {}
    fig, axes = plt.subplots(1, 3, figsize=(11.6, 3.65), layout="constrained")
    area_ax, angle_ax, coverage_ax = axes
    for name, label, color in zip(("this_work", "cascades", "tracks"),
                                  ("2023 cascades", "Earlier cascades", "Earlier tracks"), COLORS):
        edges = numeric_csv(release / "Fig2" / f"effa_{name}_bins.csv")
        area = numeric_csv(release / "Fig2" / f"effa_{name}_values.csv")
        event_edges = numeric_csv(release / "Fig2" / f"nevents_{name}_bins.csv")
        events = numeric_csv(release / "Fig2" / f"nevents_{name}_values.csv")
        assert len(edges) == len(area) + 1 and len(event_edges) == len(events) + 1
        assert np.all(np.diff(edges) > 0) and np.all(area >= 0)
        idx = np.searchsorted(edges, 1e5, side="right") - 1
        result[name] = {
            "area_bins": len(area),
            "effective_area_m2_bin_containing_100_TeV": area[idx],
            "that_bin_edges_GeV": edges[idx:idx+2].tolist(),
            "sum_expected_annual_events_over_released_bins": events.sum(),
        }
        area_ax.stairs(area, edges / 1000, label=label, color=color, linewidth=1.7)
    area_ax.set(xscale="log", yscale="log", xlim=(0.7, 1000), ylim=(1e-5, 200),
                xlabel="True neutrino energy (TeV)", ylabel=r"Southern effective area (m$^2$)")
    area_ax.legend(frameon=False, fontsize=8)

    directory = release / "ReconstructionResolution"
    opening = pd.read_csv(directory / "angular_resolution.csv")
    for prefix, label, color in zip(("this_work", "this_work_contained", "prev_work"),
                                    ("2023 all", "2023 contained", "Earlier cascades"), COLORS):
        values = opening[[f"{prefix}_{p}p" for p in (20, 50, 80)]].to_numpy()
        assert np.all(np.diff(values, axis=1) >= 0)
        angle_ax.plot(opening.energy / 1000, values[:, 1], color=color, label=label)
        result.setdefault(prefix, {})["opening_angle_quantiles_at_tabulated_energy_nearest_100_TeV_deg"] = (
            values[np.abs(np.log(opening.energy / 1e5)).argmin()].tolist())
    angle_ax.set(xscale="log", xlabel="True neutrino energy (TeV)", ylabel="Median opening angle (deg)")
    angle_ax.legend(frameon=False, fontsize=8)
    coverage = pd.read_csv(directory / "coverage.csv")
    coverage_ax.plot([0, 1], [0, 1], color="#77838a", linewidth=1, linestyle=":")
    for e, color in zip((1, 10, 500), COLORS):
        cov = coverage[f"cov_base_{e}TeV"]
        systematic = coverage[f"cov_sys_{e}TeV"]
        coverage_ax.plot(coverage.quantiles, cov, color=color, label=f"{e} TeV")
        coverage_ax.plot(coverage.quantiles, systematic, color=color, linestyle="--", linewidth=1)
        result[f"coverage_{e}_TeV"] = {
            "largest_absolute_baseline_deviation": np.max(np.abs(cov - coverage.quantiles)),
            "largest_absolute_varied_systematic_deviation": np.max(np.abs(systematic - coverage.quantiles)),
        }
    coverage_ax.set(xlabel="Estimated containment fraction", ylabel="True containment fraction",
                    xlim=(0, 1), ylim=(0, 1))
    coverage_ax.legend(frameon=False, fontsize=8)
    fig.savefig(output / "icecube2023_response.pdf")
    plt.close(fig)

    for name in ("EnergyResS6a", "EnergyResS6b"):
        histogram = numeric_csv(directory / f"{name}_hist.csv")
        nx = len(numeric_csv(directory / f"{name}_x_edges.csv")) - 1
        ny = len(numeric_csv(directory / f"{name}_y_edges.csv")) - 1
        assert histogram.shape == (nx, ny)
        totals = histogram.sum(axis=1)
        result[name] = {"shape": [nx, ny], "nonempty_true_energy_bins": int(np.sum(totals > 0)),
                        "max_nonempty_normalization_error": np.max(np.abs(totals[totals > 0] - 1))}
    return result


def contribution_map(release, output, fits_result):
    tab = pd.read_csv(release / "Fig3" / "contribution_map.csv")
    grid = HEALPix(nside=64, order="ring", frame="icrs")
    native = grid.healpix_to_skycoord(np.arange(grid.npix))
    assert np.array_equal(tab.ipix, np.arange(grid.npix))
    error = native.separation(SkyCoord(ra=tab.ra.to_numpy()*u.rad, dec=tab.dec.to_numpy()*u.rad))
    assert np.max(error.to_value(u.arcsec)) < 1e-5
    omega = grid.pixel_area.to_value(u.sr)
    fig, axes = plt.subplots(2, 3, figsize=(12, 5.35), layout="constrained")
    longitude = np.linspace(65, -65, 300)
    latitude = np.linspace(-25, 25, 116)
    ll, bb = np.meshgrid(longitude, latitude)
    pixel = grid.skycoord_to_healpix(SkyCoord(l=ll*u.deg, b=bb*u.deg, frame=Galactic()))
    output_info = {"nside": 64, "ordering": "RING", "solid_angle_sr": omega,
                   "max_coordinate_separation_arcsec": np.max(error.to_value(u.arcsec)), "fields": {}}
    extensions = []
    for j, (model, label) in enumerate(zip(MODELS, LABELS)):
        for i, key in enumerate((model, f"bkg_trial_{model}")):
            values = tab[key].to_numpy()
            total = np.sum(values) * omega
            output_info["fields"][key] = {
                "integral_ts": total,
                "min_ts_per_sr": values.min(), "max_ts_per_sr": values.max(),
            }
            if i == 0:
                output_info["fields"][key]["difference_from_fit_ts"] = total - fits_result["fits"][model]["ts"]
            extensions.append(fits.Column(name=key.upper(), format="D", unit="sr-1", array=values))
            ax = axes[i, j]
            image = ax.pcolormesh(longitude, latitude, values[pixel], cmap="RdBu_r",
                                  vmin=-300, vmax=300, shading="auto", rasterized=True)
            ax.set(xlim=(65, -65), ylim=(-25, 25))
            if i == 0:
                ax.set_title(label)
            if i == 1:
                ax.set_xlabel("Galactic longitude (deg)")
            if j == 0:
                ax.set_ylabel(("Observed" if i == 0 else "Released scramble") + "\nGalactic latitude (deg)")
    fig.colorbar(image, ax=axes, label=r"Template-conditioned TS contribution (sr$^{-1}$)", extend="both")
    fig.savefig(output / "icecube2023_ts_contributions.pdf")
    plt.close(fig)
    sky = fits.BinTableHDU.from_columns(extensions, name="TS_CONTRIBUTIONS")
    sky.header.update({"PIXTYPE": "HEALPIX", "ORDERING": "RING", "NSIDE": 64,
                       "COORDSYS": "C", "INDXSCHM": "IMPLICIT", "FIRSTPIX": 0,
                       "LASTPIX": grid.npix-1, "OBJECT": "FULLSKY"})
    sky.header["COMMENT"] = "Fixed-template test-statistic contributions and one RA scramble."
    sky.header["COMMENT"] = "Units of test statistic per steradian. Public release 10.21234/8v5d-rn16."
    sky.writeto(output / "icecube2023_ts_contributions.fits", overwrite=True, checksum=True)
    return output_info


def supplemental_products(release):
    hotspot = pd.read_csv(release/"Fig4"/"ss_results.csv", index_col=0)
    nside = int(round(np.sqrt(len(hotspot)/12)))
    grid = HEALPix(nside=nside, order="ring", frame="icrs")
    if not np.array_equal(hotspot.index.to_numpy(), np.arange(grid.npix)):
        raise ValueError("Unexpected hotspot pixel serialization")
    centers = grid.healpix_to_skycoord(np.arange(grid.npix))
    tabulated = SkyCoord(ra=hotspot["RA(radians)"].to_numpy()*u.rad,
                         dec=hotspot["dec(radians)"].to_numpy()*u.rad)
    error = float(np.max(centers.separation(tabulated).arcsec))
    assert error < 1e-5
    source_scan = {"nside_inferred_and_verified": nside, "pixels": int(grid.npix),
                   "max_coordinate_separation_arcsec": error,
                   "finite_pretrial_sigma_pixels": int(hotspot["N_Sigma"].notna().sum()),
                   "max_pretrial_sigma": float(hotspot["N_Sigma"].max())}

    effective = pd.read_csv(release/"FigS9"/"templates.csv")
    template_nside = int(round(np.sqrt(len(effective)/12)))
    assert 12*template_nside**2 == len(effective) and (effective >= 0).all().all()
    template_integrals = (effective.sum()* (4*np.pi/len(effective))).to_dict()
    expected_events = {}
    for case in ("astro", "atmo"):
        histograms = {
            name: numeric_csv(release/"FigS1"/f"{case}_{name}_values.csv")
            for name in ("nue", "numu", "nutau", "tot")
        }
        expected_events[case] = {"sum_over_energy_bins": {k: float(v.sum()) for k,v in histograms.items()},
                                 "largest_component_sum_difference": float(np.max(np.abs(
                                     histograms["nue"]+histograms["numu"]+histograms["nutau"]-histograms["tot"])))}
    data_mc = {}
    for name in ("angerr_plot", "sindec_plot"):
        folder = release/"FigS2"/name
        data, simulation = (numeric_csv(folder/f"{key}_values.csv") for key in ("data", "sim_tot"))
        assert data.shape == simulation.shape
        data_mc[name] = {"bins": len(data), "data_total": float(data.sum()),
                         "displayed_simulation_total": float(simulation.sum())}
    sens = {}
    root = release/"FigS12"
    for spectrum in ("E2", "E3"):
        for label, filename, axis in (
            ("sensitivity", f"Sensitvity_{spectrum}.csv", f"{spectrum}_sindec.csv"),
            ("discovery_potential", f"DP_4sigma_{spectrum}.csv", f"{spectrum}_sindec_dp.csv"),
        ):
            flux, sin_dec = numeric_csv(root/filename), numeric_csv(root/axis)
            assert flux.shape == sin_dec.shape and np.all(np.abs(sin_dec)<=1)
            sens[f"{spectrum}_{label}"] = {"points": len(flux), "min": float(np.min(flux)),
                                          "max": float(np.max(flux))}
    sens["source_limits"] = len(pd.read_csv(root/"source_list_ULS.csv"))
    return {"Fig4_hotspot_scan": source_scan, "FigS9_acceptance_weighted_template_nside": template_nside,
            "FigS9_template_integrals": template_integrals, "FigS1_expected_events": expected_events,
            "FigS2_data_mc_histograms": data_mc, "FigS12_flux_diagnostics": sens}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    inventory(args.release, args.out)
    fitted = json.loads((args.out / "icecube2023_fits.json").read_text(encoding="utf-8"))
    results = {"response": response(args.release, args.out),
               "contribution_map": contribution_map(args.release, args.out, fitted),
               "supplemental_products": supplemental_products(args.release)}
    (args.out / "icecube2023_diagnostics.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
