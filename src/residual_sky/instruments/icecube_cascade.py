"""Reproduce IceCube's 2023 fixed-template cascade fits from the public release."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy import units as u
from astropy_healpix import HEALPix
from scipy.interpolate import UnivariateSpline
from scipy.optimize import brentq, minimize, minimize_scalar
from scipy.stats import beta, norm


MODELS = ("pi0", "kra5", "kra50")
# Table 1 and archived executed notebook, respectively.
PUBLISHED = {
    "pi0": (748.0, 22.19, 1.26e-6, 2.18e-11),
    "kra5": (275.6, 19.06, 6.13e-6, 0.55),
    "kra50": (211.1, 15.56, 3.72e-5, 0.37),
}
KRA_MD5 = {"kra5": "4789fc0eb36cac5d664a1b1ef281af77",
           "kra50": "eeed75b8ed7cfae43cbd55ec7c6ee1a1"}
LIVETIME_S = 304047105.0735066


def event_contrast(events, model):
    return ((events[f"{model}_SoB_space"] - events[f"{model}_SoB_space_ss"])
            * events[f"{model}_SoB_energy"]).to_numpy()


def log_likelihood_ratio(counts, contrasts):
    counts = np.atleast_1d(counts).astype(float)
    design = np.asarray(contrasts).reshape(len(contrasts), -1)
    if np.any(counts < 0) or counts.sum() > len(design):
        return -np.inf
    term = np.sum(design * counts, axis=1) / len(design)
    if np.any(term <= -1):
        return -np.inf
    return float(np.log1p(term).sum())


def fit_pure(contrast):
    n = len(contrast)
    minimum = contrast.min()
    bound = n if minimum > -1 else np.nextafter(-n / minimum, 0)

    def score(count):
        return np.sum(contrast / (1 + count * contrast / n)) / n

    if score(0) <= 0:
        return 0.0, 0.0, 0.0
    upper = bound * (1 - 1e-10)
    count = brentq(score, 0, upper, xtol=1e-9) if score(upper) < 0 else upper
    alternate = minimize_scalar(lambda x: -log_likelihood_ratio(x, contrast),
                                bounds=(0, upper), method="bounded")
    if not alternate.success or abs(count - alternate.x) > 0.01:
        raise ValueError("Independent optimizer disagrees with score root")
    return count, 2 * log_likelihood_ratio(count, contrast), float(alternate.x)


def fit_conditional_mixture(contrasts):
    """Fit an observed-event interpolation of the three released templates."""
    n, models = contrasts.shape
    scale = 1000.0
    design = contrasts * scale / n
    safe = n / max(1, -contrasts.min()) / scale * (1-1e-9)

    def objective(parameters):
        relative = design @ parameters
        if np.any(relative <= -1):
            return np.inf, np.zeros(models)
        return -np.log1p(relative).sum(), -(design.T @ (1 / (1+relative)))

    result = minimize(objective, np.zeros(models), method="SLSQP", jac=True,
                      bounds=[(0, safe)]*models,
                      constraints=[{"type": "ineq", "fun": lambda x: safe-x.sum(),
                                    "jac": lambda x: -np.ones(models)}],
                      options={"ftol": 1e-12, "maxiter": 500})
    if not result.success or result.x.sum() >= safe*(1-1e-5):
        raise ValueError(f"Mixture failed or reached the conservative positivity bound: {result.message}")
    loss, gradient = objective(result.x)
    # A concave log likelihood is globally maximized by this orthant KKT solution.
    active = result.x > 1e-7
    if np.any(np.abs(gradient[active]) > 1e-4) or np.any(gradient[~active] < -1e-4):
        raise ValueError("Mixture failed the first-order optimality check")
    return {
        "amplitudes_in_event_count_units": dict(zip(MODELS, (scale*result.x).tolist())),
        "ts_relative_to_shared_null": float(-2*loss),
        "minimum_evaluated_event_density_relative_to_null": float(np.min(1+design @ result.x)),
        "status": "conditional observed-data fit; no joint trials calibration",
    }


def trial_tail(ts, bins, values):
    index = np.searchsorted(bins, ts)
    total, tail = int(values.sum()), int(values[index:].sum())
    if not 0 < tail < total:
        raise ValueError("Observed TS is outside the released calibrated tail")
    return {
        "histogram_p": tail / total,
        "histogram_p_95pct_mc_interval": [
            beta.ppf(0.025, tail, total - tail + 1),
            beta.ppf(0.975, tail + 1, total - tail),
        ],
        "histogram_trials": total,
        "tail_trials": tail,
        "one_sided_sigma": norm.isf(tail / total),
        "next_lower_edge_p": float(values[max(index - 1, 0):].sum() / total),
    }


def declination_bands(npix, edges):
    nside = int(round(np.sqrt(npix / 12)))
    if 12 * nside**2 != npix:
        raise ValueError(f"Invalid HEALPix length {npix}")
    grid = HEALPix(nside=nside, order="ring")
    _, dec = grid.healpix_to_lonlat(np.arange(npix))
    bands = np.searchsorted(edges, np.sin(dec.to_value(u.rad)), side="right") - 1
    if bands.min() < 0 or bands.max() >= len(edges) - 1:
        raise ValueError("Declination edges do not cover template")
    return bands, 4 * np.pi / npix


def pi0_acceptance(template, area, sin_dec, energies):
    bands, omega = declination_bands(len(template), sin_dec)
    band_flux = np.bincount(bands, weights=template, minlength=len(sin_dec) - 1) * omega
    index = 2.7
    e_low, e_high = energies[:-1], energies[1:]
    average_e = ((1 - index) / (2 - index)) * (
        (e_high**(2 - index) - e_low**(2 - index)) /
        (e_high**(1 - index) - e_low**(1 - index)))
    published_integral = 1e-18 * (average_e / 1e5)**(-index) * np.diff(energies)
    exact_integral = (1e-18 * 1e5**index / (1 - index)
                      * (e_high**(1 - index) - e_low**(1 - index)))
    acceptance = LIVETIME_S * (band_flux @ area @ published_integral)
    exact = LIVETIME_S * (band_flux @ area @ exact_integral)
    return float(acceptance), float(exact)


def kra_acceptance(template, energy_left, area, sin_dec, energies):
    bands, omega = declination_bands(len(template), sin_dec)
    summed = np.zeros((len(sin_dec) - 1, len(energy_left)))
    for i in range(len(summed)):
        summed[i] = template[bands == i].sum(axis=0, dtype=np.float64)
    upper = np.r_[energy_left[1:], 1.1 * energy_left[-1]]
    widths = upper - energy_left
    response_bin = np.searchsorted(energies, energy_left, side="right") - 1
    good = (response_bin >= 0) & (response_bin < area.shape[1])
    reference = np.sum(summed[:, good] * widths[good] * area[:, response_bin[good]])
    overlap = np.maximum(0, np.minimum(energies[1:, None], upper)
                         - np.maximum(energies[:-1, None], energy_left))
    split = np.sum((summed @ overlap.T) * area)
    factor = LIVETIME_S * omega / 3
    return float(factor * reference), float(factor * split)


def load_kra(path, model):
    with path.open("rb") as stream:
        md5 = hashlib.file_digest(stream, lambda: hashlib.md5(usedforsecurity=False))
    if md5.hexdigest() != KRA_MD5[model]:
        raise ValueError("KRA object array differs from the official Zenodo file")
    # This legacy object-array input is only loaded after checking the exact release digest.
    combined, _, _, energy_left = np.load(path, allow_pickle=True, encoding="latin1")
    return combined, energy_left


def reproduce(release, kra_root):
    main = release / "MainResult"
    events = pd.read_csv(main / "event_contributions_gp.csv")
    if not np.array_equal(events["index"], np.arange(len(events))):
        raise ValueError("Event indices were reordered or duplicated")
    bins = pd.read_csv(main / "bkg_trials_binning.csv")
    values = pd.read_csv(main / "bkg_trials_values.csv")
    area = np.loadtxt(main / "effa_values.csv", delimiter=",")
    sin_dec = np.loadtxt(main / "effa_bins_sindec.csv")
    energies = np.loadtxt(main / "effa_bins_energy.csv")
    contrasts = np.column_stack([event_contrast(events, model) for model in MODELS])
    output = {}
    for j, model in enumerate(MODELS):
        count, ts, alternate_count = fit_pure(contrasts[:, j])
        pure = np.zeros(len(MODELS))
        pure[j] = count
        pure_difference = abs(2 * log_likelihood_ratio(pure, contrasts) - ts)
        calibration = pd.read_csv(main / f"ns_bias_{model}.csv").sort_values("median_ns")
        correction = UnivariateSpline(calibration.median_ns, calibration.n_inj,
                                      s=500 * len(calibration))
        corrected = float(correction(count))
        fold = None
        if model == "pi0":
            template = np.load(main / "Fermi-LAT_pi0_map.npy")
            fold = pi0_acceptance(template, area, sin_dec, energies)
        elif kra_root is not None:
            path = kra_root / f"KRA-gamma_{model[3:]}PeV_maps_energies.tuple.npy"
            if path.exists():
                fold = kra_acceptance(*load_kra(path, model), area, sin_dec, energies)
        flux_scale = 1e-11 if model == "pi0" else 1.0
        flux = corrected / fold[0] * flux_scale if fold else None
        alternatives = corrected / fold[1] * flux_scale if fold else None
        observed = PUBLISHED[model]
        tail = trial_tail(ts, bins[model].to_numpy(), values[model].to_numpy())
        output[model] = {
            "n_s": count, "ts": ts, "independent_optimizer_n_s": alternate_count,
            "bias_corrected_n_s": corrected, "pure_limit_ts_abs_difference": pure_difference,
            "flux": flux, "flux_alternative_quadrature": alternatives,
            "nominal_expected_events": None if fold is None else fold[0],
            "flux_unit": "TeV cm^-2 s^-1 at 100 TeV, per flavor" if j == 0 else "model flux multiplier",
            "reference_n_s": observed[0], "reference_ts": observed[1],
            "published_p": observed[2], "published_flux": observed[3],
            **tail,
        }
        assert abs(count - observed[0]) < 0.1 and abs(ts - observed[1]) < 0.01
        assert pure_difference < 1e-10
        assert abs(tail["histogram_p"] / observed[2] - 1) < 0.03
        if flux is not None:
            assert abs(flux / observed[3] - 1) < 0.03
    return {
        "evidence_type": "public collaboration reproduction",
        "release_doi": "10.21234/8v5d-rn16",
        "events": len(events),
        "observed_event_contrast_correlation": np.corrcoef(contrasts, rowvar=False).tolist(),
        "conditional_mixture": fit_conditional_mixture(contrasts),
        "fits": output,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release", type=Path, required=True)
    parser.add_argument("--kra", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = reproduce(args.release, args.kra)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
