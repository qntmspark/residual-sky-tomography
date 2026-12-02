
"""Fold and independently profile the additional late native angular tier."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time

from astropy.io import fits
import numpy as np
from scipy.special import xlogy

from lat_cycle4_fold import fold
from lat_cycle4_production import component_metrics, contrast_gate, counts_template, supported_fit
from lat_cycle4_schedule import observations
from lat_final_profile import design, local_contrast
from lat_release_attribution import validate_domain
from verify_final_profiles import digest


COMPONENTS = ("hi", "h2", "constant_co")
MEMBERS = ("base", "radial")
PROFILES = ("physical_mixture", "gas_and_spectral")
ROOT = Path(__file__).resolve().parents[1]


def model_name(component, member):
    return f"{component}_calibrated_{member}_2048"


def wait_and_fold(cache, stage, timeout):
    observation, selection = observations(cache)["late"]
    names = [model_name(c, m) for m in MEMBERS for c in COMPONENTS]
    deadline = time.monotonic() + timeout

    def evaluate(name):
        directory = stage / "native" / name
        while not (directory / "radiation.json").is_file():
            if time.monotonic() >= deadline:
                raise TimeoutError(f"Native radiation map pending: {name}")
            time.sleep(5)
        result = fold(observation, stage / "folds", directory / f"{name}.xml", name, selection)
        print(name, "folded", flush=True)
        return result

    # Each component becomes eligible independently as soon as its map is complete.
    with ThreadPoolExecutor(max_workers=len(names)) as pool:
        list(pool.map(evaluate, names))


def capture(cache, stage, baseline, archive, receipt):
    observation, selection = observations(cache)["late"]
    with np.load(baseline / "response_bank.npz") as f:
        counts = f["counts"]
    np.testing.assert_array_equal(fits.getdata(observation / "counts.fits"), counts)
    arrays = {}
    entries = {}
    for member in MEMBERS:
        for component in COMPONENTS:
            name = model_name(component, member)
            folder = stage / "folds" / name
            path = folder / "prediction.fits"
            arrays[name] = counts_template(folder.parent, name, counts.shape).astype("f4")
            model = stage / "native" / name
            details = json.loads((folder / "response_inputs.json").read_text())
            details.pop("observation")
            entries[name] = {"forward_response": details, "prediction_sha256": digest(path),
                             "radiation": json.loads((model / "radiation.json").read_text())}
    np.savez_compressed(archive, **arrays)
    receipt.write_text(json.dumps({"sample": "disjoint late SOURCE", "selection": selection,
                                   "folds": entries}, indent=2) + "\n", encoding="utf-8")


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def verify(baseline, extra, config):
    with np.load(baseline / "response_bank.npz") as f, np.load(extra) as g:
        bank = dict(f)
        additional = dict(g)
    levels = read_json(baseline / "profile.json")["results"]["calibrated"]
    out = {"scope": "Native central-tier check on the same late SOURCE likelihood cells.",
           "baseline_level": 1024, "new_level": 2048,
           "additional_bank_sha256": digest(extra), "components": {}, "domains": {}}
    for member in MEMBERS:
        stem = f"calibrated_{member}"
        added = [additional[model_name(c, member)] for c in COMPONENTS]
        bank[stem+"_2048"] = np.stack(added[:2], axis=-1)
        bank[stem+"_2048_constant_co"] = added[2]
        old = [*np.moveaxis(bank[stem+"_1024"], -1, 0), bank[stem+"_1024_constant_co"]]
        for component, previous, refined in zip(COMPONENTS, old, added):
            result = component_metrics(previous.astype(float), refined.astype(float))
            result["passes_two_percent"] = (result["relative_l1"] <= .02 and
                                             max(abs(x) for x in result["relative_band_totals"]) <= .02)
            out["components"][f"{member}_{component}"] = result
    for domain, row in levels.items():
        keep = validate_domain(bank, domain, row["counts"], row["bins"])
        counts = bank["counts"].ravel()[keep]
        result = out["domains"][domain] = {"photons": int(counts.sum()), "profiles": {}}
        for profile in PROFILES:
            tags = [f"calibrated_{member}_2048" for member in MEMBERS]
            designs = [design(bank, tag, profile) for tag in tags]
            if designs[0][1] != designs[1][1]:
                raise ValueError("Transport members have different nuisance ordering")
            matrices = [x[keep] for x, _ in designs]
            fits_out = [supported_fit(counts, x) for x in matrices]
            means = [matrix @ fit.scale for matrix, fit in zip(matrices, fits_out)]
            delta = fits_out[1].deviance - fits_out[0].deviance
            closure = float(local_contrast(counts, *means)[0].sum() - delta)
            assert abs(closure) <= 1e-7
            previous = row["levels"]["1024"]["profiles"][profile]
            gate = contrast_gate(previous["delta_deviance"], delta, config)
            gate.pop("nside512")
            gate.pop("nside1024")
            gate.update(previous=previous["delta_deviance"], refined=delta)
            profile_out = {"contrast": gate, "closure": closure, "models": {}}
            for key, fit, matrix, mean in zip(("conventional", "radial"), fits_out, matrices, means):
                old = previous["models"][key]["deviance"]
                direct_cost = 2*float(np.sum(mean-counts+xlogy(counts,counts/mean)))
                np.testing.assert_allclose(direct_cost, fit.deviance, atol=1e-7, rtol=0)
                denominators = matrix.sum(axis=0)
                scaled = np.divide(matrix.T@(1-counts/mean), denominators,
                                   out=np.zeros_like(denominators), where=denominators>0)
                direct_kkt = float(np.max(abs(np.where(fit.active,scaled,np.minimum(scaled,0.)))))
                assert direct_kkt <= 2e-6
                profile_out["models"][key] = {
                    "deviance_previous": old, "deviance_refined": fit.deviance,
                    "deviance_shift": fit.deviance-old, "deviance_relative_shift": abs(fit.deviance-old)/abs(fit.deviance),
                    "kkt": fit.kkt_error, "direct_kkt": direct_kkt, "direct_deviance": direct_cost, "active_parameters": int(fit.active.sum()),
                    "amplitudes": dict(zip(designs[0][1], fit.scale.tolist())),
                }
                assert fit.kkt_error <= 2e-6
            result["profiles"][profile] = profile_out
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("fold", "capture", "verify"))
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--stage", type=Path)
    parser.add_argument("--baseline", type=Path, default=ROOT/"results/release/late")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--timeout", type=int, default=7200)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    bank = args.out / "refined_components.npz"
    if args.action == "fold":
        wait_and_fold(args.cache, args.stage, args.timeout)
    elif args.action == "capture":
        capture(args.cache, args.stage, args.baseline, bank, args.out / "native_components.json")
    else:
        config = read_json(ROOT / "configs/cycle4/production.json")
        verified = verify(args.baseline, bank, config)
        (args.out/"late_refinement.json").write_text(json.dumps(verified, indent=2)+"\n", encoding="utf-8")
        for domain, row in verified["domains"].items():
            print(domain, {p: v["contrast"] for p, v in row["profiles"].items()})


if __name__ == "__main__":
    main()
