
"""Check the publication anchors from recorded or independently refitted LAT arrays."""
import argparse
import json
from pathlib import Path

import numpy as np

from lat_cycle4_production import component_metrics, contrast_gate, supported_fit
from lat_final_profile import design, local_contrast, masks
from verify_final_profiles import digest

ROOT = Path(__file__).resolve().parent.parent
PROFILES = ("physical_mixture", "gas_and_spectral")
# Independent BLAS and optimizer builds can stop at slightly different points
# on a nearly collinear active face. This tolerance only applies when refitting
# the cell maps. The archived coefficient and global checks are much tighter.
REFIT_CELL_TOLERANCE = 2e-3
PATHS = {"early": "results/final/profiles/early", "late": "results/release/late"}


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def source_counts_path(root):
    full = root/"results/final/profiles/SOURCE/response_bank.npz"
    return full if full.is_file() else root/"results/validation/source_counts.npz"


def verify(root, refit=False):
    config = load_json(root / "configs/cycle4/production.json")
    original = load_json(root / "results/cycle4/production/production_likelihood.json")["results"]
    dest = {}
    counts = {}
    for sample, directory in PATHS.items():
        folder = root / directory
        bank_file = folder / "response_bank.npz"
        fields_file = folder / "local_deviance.npz"
        profile_file = folder / "profile.json"
        original_sample = original[sample]["contrasts"]["calibrated"]
        result = load_json(profile_file)["results"]["calibrated"]
        proof = {"values": {}, "maximum_closure": 0., "maximum_projected_gradient": 0.,
                 "maximum_nominal_difference_from_cycle4": 0.}
        if refit:
            proof["maximum_independent_global_drift"] = 0.
            proof["maximum_recorded_coefficients_cell_drift"] = 0.
        with np.load(bank_file) as archive, np.load(fields_file) as fields:
            bank = dict(archive)
            counts[sample] = bank["counts"]
            shape = counts[sample].shape
            parts = masks(bank)
            proof["component_drift"] = {}
            for member in ("base", "radial"):
                tag = f"calibrated_{member}"
                x, y = [bank[f"{tag}_{n}_constant_co"].astype(float) for n in (512, 1024)]
                stats = component_metrics(x, y)
                assert stats["relative_l1"] <= .02
                band = (abs((y - x).reshape(4, -1).sum(axis=1)) / y.reshape(4, -1).sum(axis=1))
                assert np.max(band) <= .02
                proof["component_drift"][member] = {"relative_l1": stats["relative_l1"],
                                                   "relative_band_totals": band.tolist()}
            for domain, row in result.items():
                keep = np.broadcast_to(bank[f"region_{domain}"], shape).ravel()
                data = counts[sample].ravel()[keep]
                assert int(data.sum()) == row["counts"]
                assert len(data) == row["bins"]
                linked = proof["values"][domain] = {"photons": int(data.sum()), "profiles": {}}
                for level, value in row["levels"].items():
                    nominal = value["profiles"]["nominal"]["delta_deviance"]
                    parity = abs(nominal-original_sample[domain][f"nside{level}"])
                    assert parity <= 8e-4
                    proof["maximum_nominal_difference_from_cycle4"] = max(
                        proof["maximum_nominal_difference_from_cycle4"], parity)
                    for name, model in value["profiles"].items():
                        delta = model["delta_deviance"]
                        kkt = max(m["kkt"] for m in model["models"].values())
                        assert abs(model["closure"]) <= 1e-7 and kkt <= 2e-6
                        proof["maximum_closure"] = max(proof["maximum_closure"], abs(model["closure"]))
                        proof["maximum_projected_gradient"] = max(proof["maximum_projected_gradient"], kkt)
                        if level != "1024":
                            continue
                        field = fields[f"calibrated_{domain}_{name}"].ravel()
                        np.testing.assert_array_equal(np.isfinite(field), keep)
                        np.testing.assert_allclose(field[keep].sum(), delta, atol=1e-7, rtol=0)
                        for key, region in parts.items():
                            np.testing.assert_allclose(np.nansum(field[region]),
                                model["decomposition"][key]["value"], atol=1e-7, rtol=0)
                for name in PROFILES:
                    gate = contrast_gate(*(row["levels"][str(level)]["profiles"][name]["delta_deviance"]
                                           for level in (512, 1024)), config)
                    assert gate == row["refinement"][name]
                    linked["profiles"][name] = gate
                    if refit:
                        for level in (512, 1024):
                            specifications = [design(bank, f"calibrated_{member}_{level}", name)
                                              for member in ("base", "radial")]
                            assert specifications[0][1] == specifications[1][1]
                            matrices = [x[keep] for x, _ in specifications]
                            fits = [supported_fit(data, x) for x in matrices]
                            means = [x @ f.scale for x, f in zip(matrices, fits)]
                            local, _ = local_contrast(data, *means)
                            ref_models = row["levels"][str(level)]["profiles"][name]["models"]
                            model_rows = [ref_models[key] for key in ("conventional", "radial")]
                            np.testing.assert_allclose(
                                [f.deviance for f in fits], [m["deviance"] for m in model_rows],
                                atol=1e-5, rtol=0)
                            global_drift = float(abs(local.sum() - gate[f"nside{level}"]))
                            assert global_drift <= 1e-6
                            proof["maximum_independent_global_drift"] = max(
                                proof["maximum_independent_global_drift"], global_drift)
                            if level == 1024:
                                archived = fields[f"calibrated_{domain}_{name}"].ravel()[keep]
                                archived_means = [
                                    x @ np.array([m["amplitudes"][key] for key in names])
                                    for x, m, (_, names) in zip(matrices, model_rows, specifications)
                                ]
                                archived_recalculated, _ = local_contrast(data, *archived_means)
                                recorded_drift = float(np.max(np.abs(archived_recalculated - archived)))
                                assert recorded_drift <= 1e-9
                                proof["maximum_recorded_coefficients_cell_drift"] = max(
                                    proof["maximum_recorded_coefficients_cell_drift"], recorded_drift)
                                drift = float(np.max(np.abs(local-archived)))
                                assert drift <= REFIT_CELL_TOLERANCE, (sample, domain, name, drift)
                                linked["profiles"][name] = {
                                    **gate, "maximum_independent_refit_cell_drift": drift
                                }
        proof["SHA256"] = {p.name: digest(p) for p in (bank_file, fields_file, profile_file)}
        dest[sample] = proof
    with np.load(source_counts_path(root)) as source:
        np.testing.assert_array_equal(counts["early"] + counts["late"], source["counts"])
    dest["early_plus_late_counts_equal_five_year_SOURCE_in_each_bin"] = True
    dest["all_tied_and_four_band_profiles_independently_refitted"] = refit
    if refit:
        dest["independent_refit_cell_tolerance"] = REFIT_CELL_TOLERANCE
    return dest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--refit", action="store_true")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    record = json.dumps(verify(args.root, args.refit), indent=2, allow_nan=False) + "\n"
    if args.out:
        args.out.write_text(record, encoding="utf-8")
    else:
        print(record, end="")
