
"""Generate publication sentences and tables from the additional-tier receipt."""

import argparse
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
LABELS = {"physical_mixture":"Tied", "gas_and_spectral":"Four bands"}


def command(name, body):
    return "\\newcommand{\\" + name + "}{%\n" + body + "\n}\n"


def rows(record):
    fits, costs = [], []
    for domain, experiment in record["domains"].items():
        for profile, row in experiment["profiles"].items():
            q = row["contrast"]
            status = "Pass" if q["passes"] else "Fail"
            label = LABELS[profile]
            fits.append(f"{domain.title()} & {label} & {q['previous']:+.2f} & {q['refined']:+.2f} "
                        f"& {q['absolute_drift']:.2f} & {q['relative_drift']:.2%} & {status} " + r"\\")
            for name, objective in row["models"].items():
                costs.append(f"{domain.title()} & {label} & {name.title()} "
                             f"& {objective['deviance_previous']:.2f} & {objective['deviance_refined']:.2f} "
                             f"& {objective['deviance_shift']:+.2f} & {objective['direct_kkt']:.2g} " + r"\\")
    return ("\n".join(fits).replace("%",r"\%"), "\n".join(costs))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record",type=Path,default=ROOT/"results/validation/late_refinement.json")
    p.add_argument("--out",type=Path,default=ROOT/"manuscript/validation/validation_values.tex")
    args=p.parse_args()
    record=json.loads(args.record.read_text(encoding="utf-8"))
    q=record["domains"]["retained"]["profiles"]
    tied, four = [q[k]["contrast"] for k in LABELS]
    def value(row):
        return "$" + f"{row['refined']:+.2f}" + "$"
    def drift(row):
        return f"{row['absolute_drift']:.2f} ({row['relative_drift']:.2%})".replace("%",r"\%")
    final_gate = ("Both pass the unchanged gate."
                  if tied["passes"] and four["passes"] else
                  ("Both miss the unchanged gate." if not tied["passes"] and not four["passes"]
                   else "The tied endpoint passes the unchanged gate." if tied["passes"]
                   else "The four-band endpoint passes the unchanged gate."))
    remaining = ("The additional adjacent-level comparison meets the unchanged gate at both endpoints."
                 if tied["passes"] and four["passes"] else
                 "The additional adjacent-level comparison leaves a convergence qualification for the late magnitude.")
    interpretation = ("" if tied["refined"] < 0 < four["refined"] else
                      " The highest central tier changes the sign pattern.")
    result = ("The additional native central tier gives " + value(tied) + " and " + value(four)
              + ". Their absolute and relative shifts from the 1024 tier are " + drift(tied)
              + " and " + drift(four) + ", respectively. " + final_gate + interpretation)
    full_tied = record["domains"]["full"]["profiles"]["physical_mixture"]["contrast"]
    if not full_tied["passes"]:
        full_drift = f"{full_tied['relative_drift']:.2%}".replace("%", r"\%")
        result += f" The full-region tied fit misses the gate with {full_drift} relative drift."
    atlas_rows, model_rows = rows(record)
    max_l1 = max(x["relative_l1"] for x in record["components"].values())
    max_band = max(abs(y) for x in record["components"].values() for y in x["relative_band_totals"])
    supplement = (r"""The additional tier uses native HEALPix $N_{\rm side}=2048$ for both molecular fields and 512 for \HI{} in $|b|<2^\circ$. The radiation is recomputed with the same propagated densities, AAfrag and gas conversion prescriptions. Existing level-1024 intensity is kept outside the strip. We forward-fold all six changed maps independently with the late SOURCE response and use identical nuisance columns, cuts, positivity constraints and counts. """
    "The largest relative detector-space template shape and band-total differences are "
    f"{max_l1:.4%} and {max_band:.4%}.".replace("%",r"\%") + r"""

\begin{table}[!htbp]\small
\centering
\caption{Additional angular step. The same absolute, relative and sign criteria apply to both profiles.}
\begin{tabular}{llrrrrc}
\toprule
Domain & Profile & Tier 1024 & New & Abs. drift & Rel. drift & Gate\\
\midrule
""" + atlas_rows + r"""
\bottomrule
\end{tabular}
\end{table}
\begin{table}[!htbp]\small
\centering
\caption{Individual minimized deviances at the original and additionally refined tiers. The last column gives the directly reconstructed maximum scaled projected gradient.}
\setlength{\tabcolsep}{4.5pt}
\begin{tabular}{lllrrrr}
\toprule
Domain & Profile & Model & Original & Refined & Shift & Gradient\\
\midrule
""" + model_rows + r"""
\bottomrule
\end{tabular}
\end{table}
""")
    sentence = ("Both source-retained endpoints pass the next central refinement."
                if tied["passes"] and four["passes"]
                else "The additional angular check leaves a qualification on late convergence.")
    if interpretation:
        sentence = "The sign pattern changes at the highest central tier."
    args.out.write_text(command("ValidationLateAbstract", sentence)
                       + command("ValidationLateResults", result)
                       + command("ValidationLateDiscussion", remaining + interpretation)
                       + command("ValidationLateSupplement", supplement), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
