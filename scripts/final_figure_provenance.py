"""Write SHA-256 receipts for the final figures and native foreground inputs."""

import argparse
import json
from pathlib import Path

from verify_final_profiles import digest

ROOT = Path(__file__).resolve().parent.parent
RECIPES = (
    (
        "atlas",
        "Observed, fitted and signed residual LAT maps",
        ("cycle4/results/production/calibrated_base_full.fits",),
        (),
        "Aggregate four observed and fitted bins before forming signed deviance. Same per-row count normalization and common signed range.",
        "Counts per reconstructed cell and signed deviance square roots",
        "Measured photon variation. Map colors do not represent an interval.",
        "Common detector-space likelihood and fixed source mask",
    ),
    (
        "transport",
        "Propagated proton sections, diffusion law and true emitted intensity",
        (
            "cycle3/propagation_refined/*/output/model.fits.gz",
            "cycle4/bank/calibrated_*_1024/{hadron}.fits",
        ),
        (),
        "Actual cylindrical density-grid proton member at the closest 100 GeV node with a fixed solar normalization. Same 10 GeV stellar-frame gas intensity energy for both.",
        "kpc, proton-density ratios, spectral index, log intensity ratio",
        "Predictions conditioned on implemented source and propagation setups.",
        "Origin, boundary and implemented diffusion law",
    ),
    (
        "profile",
        "Paired local deviance and spatial/energy decomposition on the same LAT photons",
        ("cycle4/results/production/calibrated_base_full.fits",),
        (
            "results/final/profiles/*/profile.json",
            "results/final/profiles/*/local_deviance.npz",
        ),
        "Same-scale signed maps. Independently optimized retained and full domains. Sum local fields over fitted bins.",
        "Poisson deviance and degrees",
        "Paired fixed-prediction uncertainty is reported in the numeric archive, not encoded as map clipping.",
        "Order reversal, local cancellation and reconstruction band dependence",
    ),
    (
        "response",
        "Observer geometry, rays and true-versus-reconstructed shape contrast",
        (
            "cycle3/propagation_refined/radial/output/model.fits.gz",
            "cycle4/bank/calibrated_*_1024/{hadron}.fits",
            "cycle4/fold_PSF[03]/*_calibrated_*_1024/prediction.fits",
            "cycle4/selections/PSF[03]/counts.fits",
        ),
        (),
        "Axisymmetric cylindrical interpolator, Solar radius 8.3 kpc. Unit hadronic templates. No line-of-sight density path substitutes for the computed radiative ray.",
        "kpc and dimensionless normalized density or model difference",
        "Deterministic true and folded model predictions.",
        "Instrument-dependent survival of physical morphology",
    ),
    (
        "graphs",
        "Graph topology, early/late residual and additive cross-power",
        ("cycle4/results/production/*/calibrated_base_full.fits",),
        (
            "results/cycle2/graphs/graph_covariates.npz",
            "results/cycle2/graphs/graph_angular.npz",
            "results/cycle2/graphs/graph_joint_gas.npz",
            "results/cycle4/fine_cross_epoch/cross_epoch_graphs.json",
        ),
        "Weighted angular and joint-gas edges over the actual sky. Independent retained-epoch refits and sparse filtering of band 1.",
        "Galactic degrees, normalized HI and CO tracer fields, standardized residuals and cross-power",
        "Conditional central simulated intervals supplied by the independent epoch product.",
        "Residual coherence and angular specificity control",
    ),
    (
        "holdout",
        "Physical holdout feature geometry, balanced accuracy and abstention",
        (
            "cycle3/results/lat104/base_min_full.fits",
            "cycle3/results/lat104_xco/trial_radial_xco_full.fits",
            "cycle3/foreground_fold104/*/prediction.fits",
            "cycle2/fold104_physics_graph/*/prediction.fits",
        ),
        (
            "results/cycle4/graph_holdout/holdout_geometry.json",
            "results/cycle3/classification/classifications.json",
        ),
        "Whiten and project derivative space, fit PCA to ten actual templates, project alternate separately. Geometry is descriptive.",
        "Whitened feature coordinates, correlation and proportions",
        "Prediction intervals are repeated independent counting experiments on the same physical models.",
        "Generalization collapse and known coverage trade with alternate rejection",
    ),
    (
        "photons",
        "Matched sky masks and intensity over LAT, WCDA and KM2A",
        (
            "cycle4/bank/calibrated_radial_1024/{hadron}.fits",
            "cycle3/lhaaso/km2a-source-v2.tar.gz",
        ),
        (
            "results/cycle4/matched/matched_photons.json",
            "results/cycle4/tev_ensemble/tev_nuclear_scenarios.json",
            "results/cycle3/populations/population_consistency.json",
        ),
        "Spherical published source circles. Matched detector-space LAT amplitudes and measurement-space TeV evaluation. Shading uses six independently propagated cases.",
        "GeV differential intensity, TeV E-squared intensity, dimensionless hadronic multipliers",
        "Statistical and combined measurement errors, conditional fitted scale uncertainties, scenario ranges.",
        "Geometric matching leaves a hadronic scaling mismatch",
    ),
    (
        "tracks",
        "True Earth flavor, actual track response and conditional directional separation",
        (
            "cycle4/emission_muon_*/neutrino_*_energy_cube.fits",
            "cycle3/public_tracks/dr2/irfs/IC86_effectiveArea.csv",
        ),
        (
            "results/cycle4/tracks/response_82034/flavored_response.npz",
            "results/cycle4/tracks/conditional_validation.json",
        ),
        "HEALPix-to-Galactic viewing grid, released charge-combined effective area and reconstructed events; angular summary projects out each RA mean.",
        "E-squared intensity, reconstructed events, effective area, conditional KL distance",
        "Pooling comparison uses two independent integrations. Forecast shapes and rates are conditional.",
        "Instrument and RA conditioning weaken morphological transport information",
    ),
    (
        "worlds",
        "Representative foreground perturbations and empirical fitted contrast shifts",
        (
            "cycle3/foreground_fold104/original_radial_h2_const/prediction.fits",
            "cycle3/results/lat104/gamma_optimized_min_full.fits",
            "cycle4/results/production/early/calibrated_radial_full.fits",
            "cycle3/bright_fold104/source_??/prediction.fits",
        ),
        ("results/cycle4/discrepancy/foreground_worlds.*",),
        "Draw perturbations at fixed seeds using the scenario generator. Show the median-spread response draw out of 31, subtracting and printing its sky median.",
        "Predicted fractional count shifts and signed Poisson deviance difference",
        "Show 96 discrete draws per scenario, median and central empirical 95 per cent range.",
        "Tested scenarios do not centrally cover historical observed shift",
    ),
    (
        "nuclei",
        "Independent proton/helium checks and all-particle knee",
        (),
        (
            "results/cycle4/nuclei/nuclear_ensemble.json",
            "results/cycle4/nuclei/nuclear_knee_shape.json",
        ),
        "Kinetic energy per particle, measured characteristic energies; knee comparison has a fixed 1 PeV pivot.",
        "GeV or PeV; scaled flux; ratio; mean natural log mass",
        "Archived per-point uncertainties and scenario envelopes, not a joint covariance.",
        "Local spectral training does not reproduce the knee and mass evolution",
    ),
    (
        "refinement",
        "Finest adaptive refinement across predictions and selection likelihoods",
        (),
        (
            "results/cycle4/production/source_response_bank.npz",
            "results/cycle4/production/production_likelihood.json",
        ),
        "Compare actual template arrays on the identical detector grid. Aggregate by broad energy for plot and show fitted contrast from each observing selection.",
        "Percentage relative difference and Poisson deviance",
        "Deterministic resolution sensitivity with separate count and likelihood gates.",
        "Response shapes can pass while fitted model contrast fails",
    ),
)


def resolved(root, patterns):
    write = {}
    for pattern in patterns:
        if "{hadron}" in pattern:
            candidates = []
            for directory in sorted(root.glob(pattern.split("/{hadron}")[0])):
                candidates.extend(
                    p
                    for p in directory.glob("*.fits")
                    if p.name
                    in {f"{gas}_{directory.name}.fits" for gas in ("hi", "h2")}
                )
        else:
            candidates = sorted(root.glob(pattern))
        if not candidates:
            raise FileNotFoundError(root / pattern)
        write.update(
            {
                p.relative_to(root).as_posix(): digest(p)
                for p in candidates
                if p.is_file()
            }
        )
    return write


def dump(path, data):
    path.write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--figures", type=Path, required=True)
    p.add_argument("--wcda", type=Path, required=True)
    a = p.parse_args()
    entries = []
    for i, (
        label,
        title,
        native,
        repo,
        workflow,
        units,
        uncertainty,
        claim,
    ) in enumerate(RECIPES, 1):
        entries.append(
            {
                "figure": i,
                "id": label,
                "objective": title,
                "generating_command": "scripts/plot_final_figures.py",
                "plot_module": (
                    "scripts/plot_final_figures.py"
                    if i <= 4
                    else "scripts/plot_final_diagnostics.py"
                    if i <= 9
                    else "scripts/plot_final_supplement.py"
                ),
                "native_cache_inputs": resolved(a.cache, native),
                "repository_inputs": resolved(ROOT, repo),
                "workflow_and_assumptions": workflow,
                "units": units,
                "uncertainty": uncertainty,
                "related_claim": claim,
                "outputs": {
                    n.name: digest(n)
                    for n in sorted(a.figures.glob(f"fig{i:02d}_{label}.*"))
                },
                "plot_config": "Shared Matplotlib style, actual WCS or HEALPix coordinates, signed zero-centered scales. PDF vectors and native-resolution raster layers, PNG 320 dpi.",
            }
        )
        assert len(entries[-1]["outputs"]) == 2
    entries[6]["public_archive"] = {"wcda-source": digest(a.wcda)}
    dump(ROOT / "submission/final/Figure_Provenance.json", entries)
    final = a.cache / "final"
    files = resolved(
        final,
        (
            "co_bank/*_512/hadronic_h2_emission.json",
            "co_bank/*_1024/hadronic_h2_emission.json",
            "fold_*/co_*/response_inputs.json",
            "fold_*/co_*/prediction.fits",
            "fold_*/gamma_optimized_min_inverse_compton/response_inputs.json",
            "fold_*/gamma_optimized_min_inverse_compton/prediction.fits",
        ),
    )
    if len(files) != 64:
        raise ValueError(f"Expected 64 native radiative/fold records, got {len(files)}")
    radiation = {
        p.relative_to(final).as_posix(): json.loads(p.read_text())
        for p in sorted(final.glob("co_bank/*/hadronic_h2_emission.json"))
    }
    dump(
        ROOT / "results/final/native_receipts.json",
        {
            "path_root": "RST_RESEARCH_CACHE/final",
            "SHA256": files,
            "molecular_radiation_recipes": radiation,
        },
    )


if __name__ == "__main__":
    main()
