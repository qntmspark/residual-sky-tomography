"""Allocate the calibrated foreground improvement across supported gas freedoms."""

import argparse
import itertools
import json
from concurrent.futures import ThreadPoolExecutor
from math import factorial, fsum
from pathlib import Path

import numpy as np
from lat_cycle4_production import supported_fit
from lat_final_profile import design, refined_templates
from verify_final_profiles import digest

from residual_sky.identifiability import nuisance_basis, perpendicular

GASES = ("hadronic_hi", "hadronic_h2", "constant_co")


ENDPOINT_TOLERANCE = 2e-5
EFFICIENCY_TOLERANCE = 1e-8


def shapley(coalitions, players=GASES):
    """Allocate decreases in deviance over the complete Boolean lattice."""
    players = tuple(players)
    if len(set(players)) != len(players) or not players:
        raise ValueError("Distinct players are required")
    keys = {frozenset(k) for n in range(len(players)+1)
            for k in itertools.combinations(players, n)}
    values = {}
    for labels, value in coalitions:
        key = frozenset(labels)
        if len(key) != len(labels) or key not in keys:
            raise ValueError("Invalid coalition membership")
        if key in values:
            raise ValueError("Duplicate coalition")
        values[key] = value
    if values.keys() != keys:
        raise ValueError("Incomplete coalition lattice")

    size = len(players)
    reduction = fsum if np.ndim(next(iter(values.values()))) == 0 else sum
    return {
        player: reduction(factorial(len(key))*factorial(size-len(key)-1)/factorial(size)
                          * (values[key] - values[key | {player}])
                          for key in sorted(keys, key=lambda v: tuple(sorted(v))) if player not in key)
        for player in players
    }


def validate_domain(bank, domain, expected_count=None, expected_bins=None):
    counts = bank["counts"]
    mask = np.broadcast_to(bank[f"region_{domain}"], counts.shape)
    if mask.dtype != np.bool_:
        raise ValueError("The likelihood mask must be Boolean")
    if domain == "retained" and not np.array_equal(mask, np.broadcast_to(bank["retained"], counts.shape)):
        raise ValueError("Observation and likelihood masks differ")
    if expected_count is not None and counts[mask].sum() != expected_count:
        raise ValueError("The mask selects a different number of photons")
    if expected_bins is not None and mask.sum() != expected_bins:
        raise ValueError("The mask selects a different number of bins")
    return mask.ravel()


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


def analyze(bank, member, keep, recorded, workers, level):
    matrix, labels = design(bank, f"calibrated_{member}_{level}", "gas_and_spectral")
    shape = bank["counts"].shape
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
        atol=ENDPOINT_TOLERANCE, rtol=0,
    )
    increments = shapley(deviance.items())
    np.testing.assert_allclose(fsum(increments.values()), deviance[()] - deviance[GASES],
                               atol=EFFICIENCY_TOLERANCE, rtol=0)
    predictions = {k: fit_matrix @ fit.scale for k, (fit_matrix, _, fit) in models.items()}
    gradients = shapley((k, -2 * np.log(mean)) for k, mean in predictions.items())
    x, order, outcome = models[GASES]
    means = predictions[GASES]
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
        "coalition_optimizer": {
            "+".join(key) if key else "tied": {
                "kkt": fit.kkt_error,
                "active": [name for name, active in zip(names, fit.active) if active],
                "inactive": [name for name, active in zip(names, fit.active) if not active],
            } for key, (_, names, fit) in models.items()
        },
        "molecular_geometry": diagnostics,
    }, gradients, (predictions[()], predictions[GASES])


def fractions(values, covariance):
    """Propagate correlated allocations through division by their common sum."""
    total = fsum(values)
    if total == 0:
        raise ValueError("Fractional allocation requires a nonzero net change")
    shares = np.asarray(values) / total
    jacobian = (np.eye(len(shares)) - shares[:, None]) / total
    propagated = jacobian @ covariance @ jacobian.T
    return {"values": dict(zip(GASES, shares.tolist())),
            "covariance": propagated.tolist(),
            "marginal_sigma": np.sqrt(np.maximum(np.diag(propagated), 0)).tolist()}


def analyze_epoch(folder, epoch, workers=4, level=1024, refined=None, refinement_receipt=None):
    with np.load(folder/"response_bank.npz") as src:
        bank = dict(src)
    profile = json.loads((folder/"profile.json").read_text(encoding="utf-8"))
    domain = profile["results"]["calibrated"]["retained"]
    keep = validate_domain(bank, "retained", domain["counts"], domain["bins"])
    if (refined is None) != (refinement_receipt is None):
        raise ValueError("Supply both the refined detector arrays and their endpoint receipt")
    if refined is None:
        profiles = domain["levels"][str(level)]["profiles"]
    else:
        if epoch != "late" or level != 2048:
            raise ValueError("The additional tier applies to the late sample at level 2048")
        check = json.loads(refinement_receipt.read_text(encoding="utf-8"))
        if digest(refined) != check["additional_bank_sha256"]:
            raise ValueError("Refined array checksum differs from the endpoint receipt")
        retained = check["domains"]["retained"]
        if retained["photons"] != domain["counts"]:
            raise ValueError("The refined endpoint receipt has a different observation")
        with np.load(refined) as extra:
            refined_templates(bank, extra)
        profiles = {
            key: {"delta_deviance": row["contrast"]["refined"],
                  "models": {name: {"deviance": model["deviance_refined"]}
                             for name, model in row["models"].items()}}
            for key, row in retained["profiles"].items()
        }
    output = {
        "epoch": epoch, "domain": "source-retained", "photons": domain["counts"],
        "bins": domain["bins"], "level": level,
        "scope": "Conditional allocation of the fitted objective across reconstructed-energy gas freedoms.",
        "tolerances": {"endpoint_deviance_absolute": ENDPOINT_TOLERANCE,
                       "shapley_efficiency_absolute": EFFICIENCY_TOLERANCE,
                       "scaled_projected_gradient": 2e-6},
    }
    models, gradients, predictions = {}, {}, {}
    for member, report in (("base", "conventional"), ("radial", "radial")):
        rows = {key: value["models"][report] for key, value in profiles.items()}
        models[report], gradients[report], predictions[report] = analyze(
            bank, member, keep, rows, workers, level)
        print(epoch, report, models[report]["improvement"], models[report]["shapley_improvement"], flush=True)
    output["models"] = models
    differential = {g: models["conventional"]["shapley_improvement"][g] -
                    models["radial"]["shapley_improvement"][g] for g in GASES}
    old = profiles["physical_mixture"]["delta_deviance"]
    new = profiles["gas_and_spectral"]["delta_deviance"]
    difference = models["conventional"]["improvement"] - models["radial"]["improvement"]
    np.testing.assert_allclose(fsum(differential.values()), difference, atol=EFFICIENCY_TOLERANCE, rtol=0)
    np.testing.assert_allclose(difference, new - old, atol=4*ENDPOINT_TOLERANCE, rtol=0)
    output["differential_shapley_improvement"] = differential
    output["paired_closure"] = {"archived_tied": old, "archived_four_band": new,
                                 "archived_change": new-old, "refitted_change": difference,
                                 "shapley_sum": fsum(differential.values())}
    # The envelope derivative of a minimized Poisson deviance difference
    # has no derivative of the fitted amplitudes. Joint cell derivatives
    # preserve the correlation from using the same counts in every coalition.
    derivative = np.array([gradients["conventional"][g]-gradients["radial"][g] for g in GASES])
    reference = np.mean([*predictions["conventional"], *predictions["radial"]], axis=0)
    covariance = (derivative * reference) @ derivative.T
    sigma = np.sqrt(np.maximum(np.diag(covariance), 0))
    total_sigma = float(np.sqrt(max(covariance.sum(), 0)))
    output["conditional_poisson"] = {
        "method": "First-order envelope gradient with independent Poisson cells and a fixed midpoint mean. "
                  "Conditional on the response/template family and local optimum. Omits foreground systematics "
                  "and changes of the active boundary under finite resampling.",
        "order": list(GASES), "covariance": covariance.tolist(), "marginal_sigma": sigma.tolist(),
        "total_sigma": total_sigma,
    }
    output["fractional_differential_shapley"] = fractions(list(differential.values()), covariance)
    if refined is not None:
        output["additional_bank_sha256"] = check["additional_bank_sha256"]
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    paths = parser.add_mutually_exclusive_group(required=True)
    paths.add_argument("--early", type=Path, help="Legacy alias for an early-epoch response bank")
    paths.add_argument("--sample", type=Path)
    parser.add_argument("--epoch", choices=("early", "late"), default="early")
    parser.add_argument("--level", type=int, default=1024)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--refined-components", type=Path)
    parser.add_argument("--refinement-receipt", type=Path)
    args = parser.parse_args()
    output = analyze_epoch(args.early or args.sample, args.epoch, args.workers, args.level,
                           args.refined_components, args.refinement_receipt)
    args.out.parent.mkdir(exist_ok=True, parents=True)
    args.out.write_text(json.dumps(output, indent=2, allow_nan=False)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
