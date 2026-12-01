"""Compare calibrated hadronic spectra across photons and conditional tracks."""

import argparse
import json
from pathlib import Path
import tarfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import xlogy

from hermes_lhaaso import fit_scale, sky_weights
from lhaaso_cycle3_km2a import log_interp, read_map
from residual_sky.cycle3_tracks import conditional_ra


FAMILIES = {"calibrated_base": "conventional", "calibrated_radial": "radial"}


def photons(archive, expected, weights, energy, instrument, earlier):
    observed = archive[archive.mean_energy_TeV.between(energy[0], energy[-1])].copy()
    eval_energy = observed.mean_energy_TeV.to_numpy()
    flux = log_interp(eval_energy, energy, expected @ weights * .1)
    output = {"energy_TeV": eval_energy.tolist(), "hadronic_intensity_per_TeV_cm2_s_sr": flux.tolist(),
              "geometric_mask_only": True, "hadronic_scale": {}}
    for factor in (0., .5, 1., 2.) if instrument == "WCDA" else (0.,):
        adjusted = observed.copy()
        if factor > 0:
            matched = earlier[earlier.region == observed.region.iloc[0]].sort_values("energy_TeV")
            lepton = matched.inverse_compton + matched.bremsstrahlung
            adjusted["flux"] -= factor * log_interp(eval_energy, matched.energy_TeV, lepton)
        output["hadronic_scale"][str(factor)] = {
            str(rho): fit_scale(adjusted, flux, rho) for rho in (0., .5, 1.)
        }
    return output


def calculate(a):
    catalogs = {
        "WCDA": ("anc/Mask.txt", a.wcda_mask, "lhaaso_wcda_spectrum.csv"),
        "KM2A": ("anc/mask.txt", a.km2a_mask, "lhaaso_km2a_spectrum.csv"),
    }
    geometry = {}
    for key, (member, path, table) in catalogs.items():
        with tarfile.open(path) as source:
            mask = np.loadtxt(source.extractfile(member))
        geometry[key] = (sky_weights(mask, 32, 512), pd.read_csv(a.archival / table))
    leptons = pd.read_csv(a.archival / "lhaaso_hermes_comparison.csv").query("model == 'base_min'")
    profile = json.loads(a.lat.read_text())["photon_profile"]
    tracks = np.load(a.tracks)
    event_grid = tracks["observed"].reshape(-1, tracks["observed"].shape[-1])
    total = event_grid.sum(axis=1)
    modeled = {}
    probabilities = {}
    for tag, kind in FAMILIES.items():
        path = a.emission / f"refined_high_{kind}"
        energy, hi, nside = read_map(path / "hadronic_hi_energy_cube.fits")
        other_energy, h2, other_nside = read_map(path / "hadronic_h2_energy_cube.fits")
        np.testing.assert_array_equal(energy, other_energy)
        assert nside == other_nside == 32
        response = tracks[f"{tag}_reconstructed"].reshape(event_grid.shape)
        track_per_scale = float(response.sum()/3)
        row = modeled[tag] = {"LAT": profile[tag], "photon_surveys": {}}
        for name, ((region_weights, coverage), tab) in geometry.items():
            row["photon_surveys"][name] = {
                "geometry": coverage,
                "regions": {region: photons(frame, hi+h2, region_weights[region], energy, name, leptons)
                            for region, frame in tab.groupby("region")},
            }
        expectation = profile[tag]["lat_photon_hadronic_multiplier"] * track_per_scale
        row["earth_track_fraction_one_third"] = {
            "expected_10_100_TeV_track_count": expectation,
            "conditional_LAT_delta_deviance_3p84_track_count_range":
                (track_per_scale * np.array(profile[tag]["conditional_delta_deviance_3p84_interval"])).tolist(),
        }
        probabilities[tag] = (response[total>0]/response.sum(), expectation)
    for tag, (shape, amplitude) in probabilities.items():
        other = next(k for k in probabilities if k != tag)
        alt, alternate_amplitude = probabilities[other]
        bg = total[total > 0]
        law = conditional_ra(bg, shape, amplitude)

        def cost(value):
            comparison = conditional_ra(bg, alt, value)
            return float(2 * np.sum(bg * np.sum(xlogy(law, law/comparison), axis=1)))

        fit = minimize_scalar(cost, bounds=(0, 8*max(amplitude, alternate_amplitude)), method="bounded")
        if not fit.success:
            raise RuntimeError("Alternate conditional amplitude profile failed")
        modeled[tag]["earth_track_fraction_one_third"]["conditional_asimov_profiled_distance"] = float(
            np.sqrt(max(0., fit.fun)))
    return {"models": modeled, "scope": (
        "Calibrated proton/helium HERMES intensities with attenuated photons and the corresponding "
        "production neutrino table. Effective-energy, equal-solid-angle photon scenarios do not use "
        "the collaboration migration or covariance. WCDA tests an external Base Min lepton shape. "
        "The LAT scale range transports conditional statistical errors only. Track counts depend on "
        "the one-third Earth-flavor scenario and the unvalidated high-energy CR extrapolation. "
        "The overlapping LHAASO windows are displayed independently."
    )}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("archival", "emission", "lat", "tracks", "wcda-mask", "km2a-mask", "out"):
        parser.add_argument(f"--{field}", type=Path, required=True)
    args = parser.parse_args()
    record = calculate(args)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "calibrated_consistency.json").write_text(json.dumps(record, indent=2)+"\n")
    fig, axes = plt.subplots(1, 2, figsize=(9., 3.85), layout="constrained")
    labels = ["LAT", "WCDA\nhadronic", "WCDA\nplus leptons", "KM2A\nhadronic"]
    for family, (tag, color) in enumerate(zip(FAMILIES, ("#177372", "#a2542d"))):
        row = record["models"][tag]
        lat = row["LAT"]
        surveys = row["photon_surveys"]
        wcda = surveys["WCDA"]["regions"]["inner"]["hadronic_scale"]
        km2a = surveys["KM2A"]["regions"]["inner"]["hadronic_scale"]
        fitted = [wcda["0.0"]["0.5"], wcda["1.0"]["0.5"], km2a["0.0"]["0.5"]]
        color_label = FAMILIES[tag].title()
        center = lat["lat_photon_hadronic_multiplier"]
        lo, hi = lat["conditional_delta_deviance_1_interval"]
        sizes = np.array([x["conditional_normalization_sd"] for x in fitted])
        x = np.arange(4) + (family-.5)*.16
        axes[0].errorbar(x, [center, *[f["normalization"] for f in fitted]], fmt="o",
                         yerr=[[center-lo, *sizes], [hi-center, *sizes]],
                         color=color, label=color_label, capsize=3)
        count = row["earth_track_fraction_one_third"]
        quantity = count["expected_10_100_TeV_track_count"]
        a, b = count["conditional_LAT_delta_deviance_3p84_track_count_range"]
        axes[1].errorbar(family, quantity, yerr=[[quantity-a], [b-quantity]],
                         color=color, fmt="o", capsize=3)
    axes[0].set(ylabel="Hadronic intensity multiplier",xticks=np.arange(4),xticklabels=labels)
    axes[0].legend(frameon=False, fontsize=8)
    axes[1].set(ylabel="Expected 10–100 TeV track events",xticks=[0,1],
                xticklabels=["Conventional", "Radial"],xlim=(-.35,1.35))
    fig.savefig(args.out / "calibrated_consistency.pdf")


if __name__ == "__main__":
    main()
