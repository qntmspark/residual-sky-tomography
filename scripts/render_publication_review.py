"""Render Figure 3 and 6 comparisons and record provenance for the publication."""

from hashlib import sha256
import json

import pymupdf

from render_mnras_comparisons import ROOT, label, place


BASE = ROOT / "submission/revision"
CURRENT = ROOT / "submission/publication"
PAIRS = (
    (3, "Galactic residual morphology", "fig03_profile", "fig03_regions"),
    (6, "Galactic gamma-ray emission", "fig06_photons", "fig06_emission"),
)


def build_previews(output):
    with pymupdf.open() as comparison, pymupdf.open() as enlarged:
        for number, title, old, new in PAIRS:
            page = comparison.new_page(width=1190, height=600)
            label(page, 33, 35, f"Figure {number}  |  {title}", 21)
            label(page, 33, 66, "v0.4.0", 12)
            label(page, 615, 66, "v0.5.0", 12)
            place(page, pymupdf.Rect(30, 78, 575, 568), BASE, old)
            place(page, pymupdf.Rect(612, 78, 1157, 568), CURRENT, new)
            with pymupdf.open(CURRENT / "figures" / f"{new}.pdf") as figure:
                width, height = figure[0].rect.br
            scaled_height = height * 1010 / width
            page = enlarged.new_page(width=1070, height=scaled_height + 99)
            label(page, 30, 35, f"Figure {number}  |  {title}", 21)
            place(page, pymupdf.Rect(30, 62, 1040, 62 + scaled_height), CURRENT, new)
        comparison.save(output / "Before_After_Figure_Comparison.pdf", garbage=4, deflate=True)
        enlarged.save(output / "Enlarged_Figure_Previews.pdf", garbage=4, deflate=True)


def provenance(output):
    baseline = json.loads((BASE / "review/Figure_Provenance.json").read_text(encoding="utf-8"))
    records = dict(baseline)
    del records["fig03_profile"]
    records["s03_spectra"] = records.pop("fig06_photons")
    for stem in records:
        records[stem] = {**records[stem], "unchanged_from": "v0.4.0", "baseline_asset":
                         "fig06_photons" if stem == "s03_spectra" else stem}
    revisions = {
        "fig03_regions": ("scripts/plot_regional_lat.py", [
            "results/final/profiles/early/response_bank.npz",
            "results/final/profiles/early/profile.json",
            "results/final/profiles/early/local_deviance.npz",
            "results/release/late/response_bank.npz",
            "results/release/late/profile.json",
            "results/release/late/local_deviance.npz",
            "results/cycle2/graphs/graph_covariates.npz",
            "results/publication/regional_lat.json",
        ]),
        "fig04_response": ("scripts/plot_publication_figures.py", [
            "results/revision/fig04_components.npz", "results/revision/fig04_apertures.json",
        ]),
        "fig06_emission": ("scripts/plot_galactic_gamma.py", [
            "results/publication/gamma_native.json", "results/publication/gamma_components.npz",
            "results/publication/gamma_projection.json",
            "results/cycle4/emission/calibrated_base_1024/hadronic_h2_emission.json",
        ]),
    }
    for stem, (generator, inputs) in revisions.items():
        records[stem] = {"generator": generator, "inputs": inputs, "entry_point": "scripts/plot_publication_figures.py"}
    for stem, data in records.items():
        actual = {fmt: sha256((CURRENT / "figures" / f"{stem}.{fmt}").read_bytes()).hexdigest()
                  for fmt in ("pdf", "png")}
        if stem not in revisions:
            assert actual == data["sha256"], stem
        data["sha256"] = actual
    (output / "Figure_Provenance.json").write_text(
        json.dumps(records, indent=2, ensure_ascii=False, sort_keys=True) + "\n",
        encoding="utf-8", newline="\n",
    )


def main():
    output = CURRENT / "review"
    build_previews(output)
    provenance(output)


if __name__ == "__main__":
    main()
