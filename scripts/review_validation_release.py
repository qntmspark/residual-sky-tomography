
"""Write the scientific audit and figure provenance for the validation revision."""

from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
VALID = ROOT/"results/validation"
SUBMISSION = ROOT/"submission/validation"
BASELINE = ROOT/"submission/release"


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def save(path, data):
    path.write_text(json.dumps(data,indent=2,ensure_ascii=False)+"\n",
                    encoding="utf-8",newline="\n")


def provenance():
    original=read(BASELINE/"Figure_Provenance.json")
    source=original.copy()
    for name, description in {
        "fig04_response":"Cycle 4 calibrated 1024 HERMES hadronic cubes and separate PSF0/PSF3 response folds. "
                         "The true intensity is integrated in energy and solid-angle rebinned to one-degree CAR.",
        "fig06_photons":"Separate published survey masks, matched 0.8 LAT geometries and conditional amplitude "
                        "profiles, published TeV flux and errors, and the 180 joint WCDA population intensity draws.",
        "fig08_worlds":"Cycle 4 foreground-world NPZ and numerical reference. The observed label and the generator "
                       "identities are shown in a shared legend.",
    }.items():
        source[name]={"generator":"scripts/plot_validation_figures.py","inputs":description}
    for name, record in source.items():
        record["sha256"] = {fmt:sha256((SUBMISSION/"figures"/f"{name}.{fmt}").read_bytes()).hexdigest()
                             for fmt in ("pdf","png")}
    save(SUBMISSION/"Figure_Provenance.json",source)


def record_baseline():
    previous=read(ROOT/"results/release/publication_validation.json")
    values=read(ROOT/"results/release/numerical_validation.json")
    paper=previous["pdfs"]["MNRAS_Manuscript_RihaanShah.pdf"]
    save(VALID/"baseline_audit.json",{
        "commit":"11f0e3d4a648d3016f367673fa2aebaaf47e3b52","release":"v0.2.0",
        "independently_rendered_baseline":True,
        "article":paper,"references":previous["references"],"figures_reviewed":sorted(previous["figure_dimensions_points"]),
        "early_retained":values["early"]["values"]["retained"],
        "late_retained":values["late"]["values"]["retained"],
        "limitations_identified":[
            "Late tied contrast fails the relative gate at the original top tier.",
            "Only the early campaign repeated all gas coalitions.",
            "The Figure 6 source curve added separate marginal medians.",
            "Superposed survey circles obscure Figure 6 map coverage.",
            "The true and count maps in Figure 4 use different spatial representation.",
            "The Figure 8 observed annotation crosses the top border at printed dimensions."
        ],
    })


def scientific_audit():
    native=read(VALID/"late_refinement.json")
    q=native["domains"]["retained"]["profiles"]
    cols=[q[k]["contrast"] for k in ("physical_mixture","gas_and_spectral")]
    a,b=cols
    state=lambda d: "passes" if d["passes"] else "fails"
    check=(f"The targeted adjacent refinement gives {a['refined']:+.5f} tied and {b['refined']:+.5f} four-band. "
           f"The tied magnitude {state(a)} with {a['absolute_drift']:.4f} absolute and {a['relative_drift']:.4%} relative drift. "
           f"The expanded magnitude {state(b)} with {b['absolute_drift']:.4f} absolute and {b['relative_drift']:.4%} relative drift.")
    output=f"""# Scientific claim audit

| Claim | Evidence and limits |
|---|---|
| Early retained reversal | The same 354,978 photons yield −178.844148 tied and +185.280854 with four bands. Both original refinement gates pass. [Baseline profiles](../../results/final/profiles/early/profile.json) |
| Late independence | The early weeks 10–113 and late weeks 114–271 share zero (RUN_ID, EVENT_ID) pairs, and every reconstructed bin adds to the five-year SOURCE cube. [Native event verification](../../results/validation/epoch_events.json) |
| Late convergence | The common 1024 tier gives −184.286237 and +258.603912 on 505,654 retained photons. The original tied 10.7574% miss remains part of the convergence history. {check} The additional comparison refines the central two-degree strip. [Native and optimization diagnostics](../../results/validation/late_refinement.json) |
| Attribution | The exact differential gains for atomic gas, original molecular gas and constant CO are 104.54, 86.70, 172.88 early and 152.69, 93.60, 196.60 late. Constant CO is largest in both epochs. The new gradients quantify conditional counting uncertainty. Molecular collinearity and positivity bounds limit physical interpretation. [Early](../../results/validation/attribution_early.json) · [Late](../../results/validation/attribution_late.json) |
| Angular repeatability | Lowest-band angular values 0.448 and 0.449 exceed the gas-graph values 0.344 and 0.347. Each observed scan maximum has empirical upper-tail rank 1/129 under its specified conditional generating reference. [Cross-epoch data](../../results/cycle4/fine_cross_epoch/cross_epoch_graphs.json) |
| Physical holdouts | Released and regenerated holdouts each give balanced accuracy 0.50. The repeated photon draws test count variability at fixed provenance. [Holdout geometry](../../results/cycle4/graph_holdout/holdout_geometry.json) |
| GeV–TeV comparison | The TeV points and LAT-normalized curves have survey-specific sky supports. The joint population scenario sums over classes within each of 180 realizations before taking marginal energy quantiles. It depends on the assumed source priors and visibility. [Joint population receipt](../../results/validation/population_consistency.json) |
| Neutrino comparison | The public acceptance calculation starts from forward-modeled shape differences and tests separability conditional on the RA treatment and prescribed normalization. [Track result](../../results/cycle4/tracks/conditional_validation.json) |
"""
    (ROOT/"submission/validation/Scientific_Claim_Audit.md").write_text(output,encoding="utf-8",newline="\n")


if __name__=="__main__":
    provenance()
    record_baseline()
    if (VALID/"late_refinement.json").is_file():
        scientific_audit()
