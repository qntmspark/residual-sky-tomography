"""Reprofile the common fine LAT bank and decompose paired deviance contrasts."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import numpy as np
from lat_cycle4_production import (
    CORE,
    KINDS,
    contrast_gate,
    counts_template,
    selection_data,
    supported_fit,
)
from lat_cycle4_schedule import CASES

from residual_sky.identifiability import nuisance_basis, perpendicular, poisson_kl

IC = "gamma_optimized_min_inverse_compton"
LEVELS = (512, 1024)
PROFILE_NAMES = (
    "nominal",
    "ic_only",
    "ic_and_bands",
    "physical_mixture",
    "gas_and_spectral",
)
ENERGIES = (3.1622776602, 10.0, 31.622776602, 100.0, 316.22776602)


def capture(cache, sample, out, with_co, kinds=KINDS):
    """Export the needed public-input detector arrays with portable precision."""
    obs, _, bracketed = selection_data(cache, sample)
    shape = obs.counts.shape
    names = (*CORE[:-2], "catalog_point_remainder", "catalog_extended", *bracketed)
    shared = {**obs.shared, **bracketed}
    alternates = cache / "final" / f"fold_{sample}"
    arrays = {
        "counts": obs.counts,
        "retained": obs.keep,
        "names": np.array(names),
        "nuisance": np.stack([shared[key] for key in names[2:]], axis=-1).astype("f4"),
        "alternate_ic": counts_template(alternates, IC, shape).astype("f4"),
        **{f"region_{name}": mask for name, mask in obs.regions.items()},
    }
    for case in (c for c in CASES if c.rsplit('_', 1)[0] in kinds):
        for level in LEVELS:
            tag = f"{case}_{level}"
            arrays[tag] = np.stack(
                [
                    counts_template(obs.response, f"{gas}_{tag}", shape)
                    for gas in ("hi", "h2")
                ],
                axis=-1,
            ).astype("f4")
            if with_co:
                arrays[f"{tag}_constant_co"] = counts_template(
                    alternates,
                    f"co_{tag}",
                    shape,
                ).astype("f4")
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, **arrays)


def refined_templates(bank, additional):
    """Insert the six additional late angular templates without changing the observation."""
    shape = bank["counts"].shape
    for member in ("base", "radial"):
        stem = f"calibrated_{member}_2048"
        hi, h2, co = [additional[f"{key}_{stem}"] for key in ("hi", "h2", "constant_co")]
        if any(x.shape != shape or not np.all(np.isfinite(x)) or np.any(x < 0)
               for x in (hi, h2, co)):
            raise ValueError("Invalid additional detector template")
        bank[stem] = np.stack((hi, h2), axis=-1)
        bank[stem + "_constant_co"] = co


def design(bank, tag, profile):
    shared = bank["nuisance"].reshape(-1, len(bank["names"]) - 2)
    gas = bank[tag].reshape(-1, 2)
    components = [*gas.T]
    names = bank["names"][:2].tolist()
    if profile in ("physical_mixture", "gas_and_spectral"):
        components.append(bank[f"{tag}_constant_co"].ravel())
        names.append("constant_co")
    if profile in ("ic_and_bands", "gas_and_spectral"):
        bands = np.repeat(np.arange(4), gas.shape[0] // 4)
        components = [column * (bands == i) for column in components for i in range(4)]
        names = [f"{name}_band{i + 1}" for name in names for i in range(4)]
    components = np.column_stack([*components, shared])
    names += bank["names"][2:].tolist()
    if profile != "nominal":
        components = np.column_stack([components, bank["alternate_ic"].ravel()])
        names.append("alternate_ic")
    return components.astype(float), names


def local_contrast(counts, base, radial):
    """Return a stable per-bin radial minus conventional Poisson deviance."""
    if np.any(base <= 0) or np.any(radial <= 0):
        raise ValueError("The sky models must supply strictly positive means")
    change = radial - base
    near = np.abs(change) <= 0.5 * base
    log_ratio = np.log(radial) - np.log(base)
    relative = np.divide(change, base, out=np.zeros_like(log_ratio), where=near)
    log_ratio = np.where(near, np.log1p(relative), log_ratio)
    return 2 * (change - counts * log_ratio), -2 * log_ratio


def aggregate(value, sensitivity, reference, groups):
    """Fixed-prediction paired plug-in counting uncertainty on each subset."""
    return {
        name: {
            "value": float(value[mask].sum()),
            "fixed_prediction_sigma": float(
                np.sqrt(np.dot(reference[mask], sensitivity[mask] ** 2))
            ),
        }
        for name, mask in groups.items()
    }


def masks(bank):
    shape = bank["counts"].shape
    bands = np.broadcast_to(np.arange(16)[:, None, None] // 4, shape).ravel()
    regions = {
        name: np.broadcast_to(bank[f"region_{name}"], shape).ravel()
        for name in ("west", "inner", "east", "off_plane", "no_center")
    }
    if not np.all(
        np.sum([regions[name] for name in ("west", "inner", "east")], axis=0) == 1
    ):
        raise ValueError("Longitude cells must form a partition")
    return {
        "total": np.ones(bands.size, dtype=bool),
        **{f"band{i + 1}": bands == i for i in range(4)},
        **regions,
        **{
            f"{name}_band{i + 1}": regions[name] & (bands == i)
            for name in ("west", "inner", "east")
            for i in range(4)
        },
    }


def fit_pair(counts, designs, names, nominal_gas, groups):
    fits = [supported_fit(counts, matrix) for matrix in designs]
    means = [matrix @ fit.scale for matrix, fit in zip(designs, fits)]
    local, sensitivity = local_contrast(counts, *means)
    delta = fits[1].deviance - fits[0].deviance
    closure = float(local.sum() - delta)
    if abs(closure) > 1e-7:
        raise RuntimeError(
            f"Local likelihood decomposition failed with discrepancy {closure:g}"
        )

    reports = []
    for model, (matrix, fit, mean) in enumerate(zip(designs, fits, means)):
        weight = np.sqrt(mean)
        whitened = matrix / weight[:, None]
        basis = nuisance_basis(whitened)
        face = nuisance_basis(whitened[:, fit.active])
        # Normalize by the nominal atomic and molecular coefficients. Holding
        # this test direction fixed isolates the effect of nuisance freedom.
        raw = nominal_gas[model] / weight
        unprojected = float(raw @ raw)
        full = perpendicular(raw, basis)
        active = perpendicular(raw, face)
        cov = np.zeros((len(names), len(names)))
        if np.any(fit.active):
            jac = whitened[:, fit.active]
            cov[np.ix_(fit.active, fit.active)] = np.linalg.pinv(
                jac.T @ jac, hermitian=True
            )
        sigmas = np.sqrt(np.maximum(np.diag(cov), 0.0))
        reports.append(
            {
                "deviance": fit.deviance,
                "kkt": fit.kkt_error,
                "amplitudes": dict(zip(names, fit.scale.tolist())),
                "active_face_conditional_amplitude_sigma": {
                    name: float(sigma) if enabled else None
                    for name, enabled, sigma in zip(names, fit.active, sigmas)
                },
                "rank_all": basis.shape[1],
                "rank_active": face.shape[1],
                "transport_information_raw": unprojected,
                "transport_information_fraction_all": float(full @ full / unprojected),
                "transport_information_fraction_active": float(
                    active @ active / unprojected
                ),
            }
        )
    record = {
        "delta_deviance": delta,
        "closure": closure,
        "twice_plugin_kl": [2.0 * poisson_kl(*means), 2.0 * poisson_kl(*means[::-1])],
        "models": dict(zip(("conventional", "radial"), reports)),
        "decomposition": aggregate(local, sensitivity, np.mean(means, axis=0), groups),
    }
    for partition in (
        [f"band{i + 1}" for i in range(4)],
        ["west", "inner", "east"],
        [
            f"{region}_band{i + 1}"
            for region in ("west", "inner", "east")
            for i in range(4)
        ],
    ):
        if not np.isclose(
            sum(record["decomposition"][r]["value"] for r in partition),
            delta,
            atol=1e-7,
            rtol=0,
        ):
            raise RuntimeError("The partition fails to reproduce the fitted contrast")
    return record, local, sensitivity, np.mean(means, axis=0)


def run(bank, out, config, kinds=KINDS, profile_names=PROFILE_NAMES):
    counts = bank["counts"].ravel()
    shape = bank["counts"].shape
    groups = masks(bank)
    profiles = [
        name
        for name in profile_names
        if name not in ("physical_mixture", "gas_and_spectral")
        or all(
            f"{case}_{level}_constant_co" in bank
            for case in CASES if case.rsplit('_', 1)[0] in kinds
            for level in LEVELS
        )
    ]
    if tuple(profiles) == PROFILE_NAMES:
        pairs = [(profiles[0], name) for name in profiles[1:]]
        pairs += [
            ("ic_only", "physical_mixture"),
            ("ic_and_bands", "gas_and_spectral"),
            ("physical_mixture", "gas_and_spectral"),
        ]
    else:
        pairs = list(combinations(profiles, 2))
    results = {}
    maps = {}
    for source in kinds:
        results[source] = {}
        for domain in ("full", "retained"):
            keep = np.broadcast_to(bank[f"region_{domain}"], shape).ravel()
            included = {name: mask[keep] for name, mask in groups.items()}
            record = results[source][domain] = {
                "counts": int(counts[keep].sum()),
                "bins": int(keep.sum()),
                "levels": {},
            }
            for level in LEVELS:
                tags = [f"{source}_{family}_{level}" for family in ("base", "radial")]
                nominal = [design(bank, tag, "nominal")[0][keep] for tag in tags]
                nominal_gas = []
                for i, matrix in enumerate(nominal):
                    coefs = supported_fit(counts[keep], matrix).scale[:2]
                    gas_difference = nominal[1 - i][:, :2] - matrix[:, :2]
                    nominal_gas.append(gas_difference @ coefs)
                level_record = record["levels"][str(level)] = {
                    "profiles": {},
                    "paired_changes": {},
                }
                evaluations = {}
                for profile in profiles:
                    models = [design(bank, tag, profile) for tag in tags]
                    if models[0][1] != models[1][1]:
                        raise ValueError("Transport members have different nuisance ordering")
                    matrices = [matrix[keep] for matrix, _ in models]
                    # Each model gets the same column count and name ordering.
                    result, local, sensitivity, mean = fit_pair(
                        counts[keep],
                        matrices,
                        models[0][1],
                        nominal_gas,
                        included,
                    )
                    level_record["profiles"][profile] = result
                    evaluations[profile] = local, sensitivity, mean
                    if level == max(LEVELS):
                        output = np.full(counts.shape, np.nan)
                        output[keep] = local
                        maps[f"{source}_{domain}_{profile}"] = output.reshape(shape)
                for first, second in pairs:
                    x, x_grad, x_ref = evaluations[first]
                    y, y_grad, y_ref = evaluations[second]
                    level_record["paired_changes"][f"{second}_minus_{first}"] = (
                        aggregate(
                            y - x,
                            y_grad - x_grad,
                            (x_ref + y_ref) / 2,
                            included,
                        )
                    )
            record["refinement"] = {
                name: contrast_gate(
                    *(
                        record["levels"][str(level)]["profiles"][name]["delta_deviance"]
                        for level in LEVELS
                    ),
                    config,
                )
                for name in profiles
            }
            print(
                source,
                domain,
                {
                    name: round(value["nside1024"], 4)
                    for name, value in record["refinement"].items()
                },
                flush=True,
            )
    payload = {
        "energy_bands_GeV": ENERGIES,
        "profiles": profiles,
        "results": results,
        "uncertainty": "Conditional fixed-prediction Poisson plug-in sigma with midpoint mean. "
        "Paired changes use the difference of count derivatives on identical pixels. "
        "These summaries omit refitting, foreground model discrepancy and calibration.",
        "information": "The direction holds each pair's nominal fitted gas amplitudes fixed while "
        "substituting the corresponding gas templates. Whitened projection uses all "
        "nuisance columns or the fitted active face. This is local curvature.",
    }
    out.mkdir(parents=True, exist_ok=True)
    (out / "profile.json").write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n"
    )
    np.savez_compressed(out / "local_deviance.npz", **maps)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--with-co", action="store_true")
    parser.add_argument("--sample", choices=("SOURCE", "early", "late"))
    parser.add_argument("--kinds", nargs="+", choices=KINDS, default=KINDS)
    parser.add_argument("--profiles", nargs="+", choices=PROFILE_NAMES, default=PROFILE_NAMES)
    parser.add_argument(
        "--config", type=Path, default=Path("configs/cycle4/production.json")
    )
    args = parser.parse_args()
    if args.cache:
        if not args.sample:
            parser.error("--sample is required with --cache")
        capture(args.cache, args.sample, args.archive, args.with_co, args.kinds)
    if args.out:
        with np.load(args.archive) as data:
            run(dict(data), args.out, json.loads(args.config.read_text()), args.kinds, args.profiles)
    elif not args.cache:
        parser.error("Specify --out to fit or --cache to export detector templates")


if __name__ == "__main__":
    main()
