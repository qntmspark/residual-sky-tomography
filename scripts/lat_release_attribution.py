"""Allocate the calibrated foreground improvement across supported gas freedoms."""

import argparse
import itertools
import json
from concurrent.futures import ThreadPoolExecutor
from math import factorial
from pathlib import Path

import numpy as np
from lat_cycle4_production import supported_fit
from lat_final_profile import design

from residual_sky.identifiability import nuisance_basis, perpendicular

GASES = ("hadronic_hi", "hadronic_h2", "constant_co")


def coalition_design(matrix, names, free):
    """Tie unselected gas bands by summing their disjoint response columns."""
    components, order = [], []
    for gas in GASES:
        positions = [names.index(f"{gas}_band{i}") for i in range(1, 5)]
        if gas in free:
            components.extend(matrix[:, positions].T)
            order.extend(names[i] for i in positions)
        else:
            components.append(matrix[:, positions].sum(axis=1))
            order.append(gas)
    tail = [i for i, k in enumerate(names) if not any(k.startswith(f"{g}_band") for g in GASES)]
    return np.column_stack([*components, matrix[:, tail]]), [*order, *(names[i] for i in tail)]


def molecular_diagnostics(matrix, labels, fit, mean):
    """Compute count-space alignment and active-face Fisher covariance."""
    jac = matrix / np.sqrt(mean[:, None])
    active = fit.active
    indices = np.flatnonzero(active)
    j_active = jac[:, active]
    active_norm = np.linalg.norm(j_active, axis=0)
    normalized = j_active / active_norm
    spectrum = np.linalg.svd(normalized, compute_uv=False)
    covariance = np.linalg.pinv(normalized.T @ normalized, hermitian=True, rcond=1e-12)
    covariance /= np.outer(active_norm, active_norm)
    records = []
    for band in range(1, 5):
        co = labels.index(f"constant_co_band{band}")
        h2 = labels.index(f"hadronic_h2_band{band}")
        pair = [h2, co]
        x = jac[:, pair]
        norm = np.linalg.norm(x, axis=0)
        other = active.copy()
        other[pair] = False
        residual = perpendicular(x.T, nuisance_basis(jac[:, other])).T
        residual_norm = np.linalg.norm(residual, axis=0)
        conditional = None
        if np.all(active[pair]):
            ia, ib = (np.flatnonzero(indices == i)[0] for i in pair)
            conditional = float(covariance[ia, ib] / np.sqrt(covariance[ia, ia] * covariance[ib, ib]))
        records.append({
            "band": band,
            "whitened_cosine": float(np.dot(*x.T) / np.prod(norm)),
            "cosine_after_other_active_nuisances": float(np.dot(*residual.T) / np.prod(residual_norm)),
            "active_face_coefficient_correlation": conditional,
            "fraction_molecular_direction_after_other_nuisances": (residual_norm / norm).tolist(),
            "molecular_columns_active": active[pair].tolist(),
        })
    return {
        "active_face_normalized_jacobian_condition_number": float(spectrum[0] / spectrum[-1]),
        "active_face_normalized_singular_values": spectrum.tolist(),
        "bands": records,
    }


def analyze(bank, member, domain, recorded, workers):
    matrix, labels = design(bank, f"calibrated_{member}_1024", "gas_and_spectral")
    shape = bank["counts"].shape
    keep = np.broadcast_to(bank[f"region_{domain}"], shape).ravel()
    counts, matrix = bank["counts"].ravel()[keep], matrix[keep]
    combinations = [key for n in range(4) for key in itertools.combinations(GASES, n)]

    def model(key):
        x, order = coalition_design(matrix, labels, key)
        fit = supported_fit(counts, x)
        return x, order, fit

    with ThreadPoolExecutor(max_workers=workers) as pool:
        models = dict(zip(combinations, pool.map(model, combinations)))
    deviance = {k: m[2].deviance for k, m in models.items()}
    np.testing.assert_allclose(
        [deviance[()], deviance[GASES]],
        [recorded[k]["deviance"] for k in ("physical_mixture", "gas_and_spectral")],
        atol=2e-5, rtol=0,
    )
    increments = {}
    for gas in GASES:
        terms = []
        for subset, base in deviance.items():
            if gas in subset:
                continue
            child = tuple(g for g in GASES if g in (*subset, gas))
            weight = factorial(len(subset)) * factorial(2-len(subset)) / factorial(3)
            terms.append(weight * (base - deviance[child]))
        increments[gas] = float(sum(terms))
    np.testing.assert_allclose(sum(increments.values()), deviance[()] - deviance[GASES], atol=1e-8, rtol=0)
    x, order, outcome = models[GASES]
    means = x @ outcome.scale
    diagnostics = molecular_diagnostics(x, order, outcome, means)
    by_band = np.broadcast_to(np.arange(16)[:, None, None] // 4, shape).ravel()[keep]
    others = {}
    for i, name in enumerate(order):
        prediction = x[:, i] * outcome.scale[i]
        others[name] = {
            "amplitude": outcome.scale[i],
            "counts_by_band": np.bincount(by_band, weights=prediction, minlength=4).tolist(),
            "active": bool(outcome.active[i]),
        }
    return {
        "deviance_by_coalition": {"+".join(k) if k else "tied": v for k, v in deviance.items()},
        "improvement": deviance[()] - deviance[GASES],
        "shapley_improvement": increments,
        "fitted_components": others,
        "molecular_geometry": diagnostics,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--early", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--workers", type=int, default=4)
    a = p.parse_args()
    with np.load(a.early/"response_bank.npz") as src:
        bank = dict(src)
    profiles = json.loads((a.early/"profile.json").read_text())["results"]["calibrated"]
    output = {"scope": "Finest calibrated early source-retained sample. Each coalition "
              "refits the same counts with alternate IC and both molecular modes present. "
              "Shapley values average conditional improvement over all orders of introducing "
              "gas-band freedom. They are attribution within this design, not causal gas measurements. "
              "Covariance conditions on the fitted active face and omits foreground systematics."}
    models = {}
    for member, report in (("base","conventional"),("radial","radial")):
        rows = {key: value["models"][report] for key, value in profiles["retained"]["levels"]["1024"]["profiles"].items()}
        models[report] = analyze(bank, member, "retained", rows, a.workers)
        print(report, models[report]["improvement"], models[report]["shapley_improvement"], flush=True)
    output["models"] = models
    output["differential_shapley_improvement"] = {
        gas: models["conventional"]["shapley_improvement"][gas] - models["radial"]["shapley_improvement"][gas]
        for gas in GASES
    }
    a.out.parent.mkdir(exist_ok=True, parents=True)
    a.out.write_text(json.dumps(output,indent=2,allow_nan=False)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
