"""Summarize the matched- and additional-tier attribution from archived fits."""

from pathlib import Path
import json

import numpy as np

from lat_release_attribution import GASES, fractions


ROOT = Path(__file__).resolve().parents[1]


def summarize(root):
    results = root / "results"
    paths = {"early_1024": results/"validation/attribution_early.json",
             "late_1024": results/"validation/attribution_late.json",
             "late_refined": results/"revision/attribution_late_refined.json"}
    estimates = {}
    for label, path in paths.items():
        row = json.loads(path.read_text(encoding="utf-8"))
        values = row["differential_shapley_improvement"]
        covariance = np.asarray(row["conditional_poisson"]["covariance"])
        estimates[label] = {"photons": row["photons"], "differential": values,
                            "fractional": fractions([values[g] for g in GASES], covariance),
                            "paired_contrast_change": row["paired_closure"]["refitted_change"]}
    one, two = (estimates[k]["fractional"] for k in ("early_1024", "late_1024"))
    shift = np.array(list(two["values"].values())) - np.array(list(one["values"].values()))
    covariance = np.array(one["covariance"]) + np.array(two["covariance"])
    return {"order": GASES, "samples": estimates, "late_minus_early_fraction": shift.tolist(),
            "conditional_late_minus_early_covariance": covariance.tolist(),
            "scope": "The differences use disjoint photons and plug-in counting covariance. "
                     "This covariance omits shared physical and detector systematics."}


def format_tuple(items):
    return "(" + ", ".join(f"{x:.1f}" for x in items) + ")"


def main():
    analysis = summarize(ROOT)
    (ROOT/"results/revision/attribution_fractions.json").write_text(
        json.dumps(analysis, indent=2)+"\n", encoding="utf-8")
    estimates = analysis["samples"]
    rows = tuple(estimates.values())
    percent = [np.array(list(r["fractional"]["values"].values()))*100 for r in rows]
    errors = [np.array(r["fractional"]["marginal_sigma"])*100 for r in rows]
    refined = estimates["late_refined"]["differential"]
    text = (
        r"\newcommand{\RevisionAttribution}{%" + "\n"
        f"Their shares are {format_tuple(percent[0])} and {format_tuple(percent[1])} per cent. "
        f"The conditional standard deviations are {format_tuple(errors[0])} and {format_tuple(errors[1])} "
        "percentage points, using the joint counting covariance. Constant CO has the largest fitted "
        "share in each epoch. The epochs use distinct photons and observing responses, so this comparison "
        "leaves physical evolution unconstrained. The additional late central-plane tier gives "
        f"differential contributions of {refined[GASES[0]]:.2f}, {refined[GASES[1]]:.2f} and {refined[GASES[2]]:.2f} "
        f"for a net {estimates['late_refined']['paired_contrast_change']:.2f}, preserving their order.\n"
        "}\n"
    )
    (ROOT/"manuscript/revision/revision_values.tex").write_text(text, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
