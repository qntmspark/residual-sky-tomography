"""Write the regional and emission quantities used in the publication LaTeX."""

import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def publication_values(regional, projection):
    epochs = regional["epochs"]
    early = epochs["early"]
    share = sum(field["preference_shift"] for field in early["regions"]) / early["global_shift"]
    lines = [rf"\newcommand{{\RegionalShiftShare}}{{{100*share:.1f}}}"]
    for component, macro in (("pion", "PionPlaneShare"), ("ic", "ICPlaneShare")):
        fraction = projection["component_maps"][component]["fraction_in_latitude_band_5_deg_native_centre_selection"]
        lines.append(rf"\newcommand{{\{macro}}}{{{100*fraction:.1f}}}")
    lines.append(r"\newcommand{\PublicationEnergyRows}{%")
    for name, epoch in epochs.items():
        values = (*epoch["band_total"], epoch["global_shift"])
        lines.append(name.title() + " & " + " & ".join(f"${value:+.2f}$" for value in values) + r" \\")
    return "\n".join([*lines, "}", ""])


def main():
    results = ROOT / "results/publication"
    regional = json.loads((results / "regional_lat.json").read_text(encoding="utf-8"))
    projection = json.loads((results / "gamma_projection.json").read_text(encoding="utf-8"))
    tex = ROOT / "manuscript/publication/publication_values.tex"
    tex.write_text(publication_values(regional, projection), encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
