"""Build internal vector comparisons and the final figure provenance inventory."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import pymupdf


ROOT = Path(__file__).resolve().parents[1]
LAST = ROOT / "submission/validation"
FINAL = ROOT / "submission/revision"
FIGURES = ("fig03_profile", "fig04_response", "fig06_photons", "fig07_tracks", "fig08_worlds")
CROPS = {
    "3d": (FIGURES[0], (0,.648,1,1), (0,.597,1,1)),
    "4d": (FIGURES[1], (0,.659,.449,1), (0,.633,.452,1)),
    "4e": (FIGURES[1], (.449,.659,.95,1), (.452,.633,.919,1)),
    "7c": (FIGURES[3], (0,.495,.50,1), (.024,.464,.49,.947)),
    "7d": (FIGURES[3], (.50,.495,1,1), (.511,.464,.99,.947)),
}


def place(page, rect, prefix, name, selection=(0,0,1,1)):
    with pymupdf.open(prefix / "figures" / f"{name}.pdf") as asset:
        width, height = asset[0].rect.br
        a, b, c, d = selection
        page.show_pdf_page(rect, asset, 0, clip=pymupdf.Rect(a*width, b*height, c*width, d*height))


def label(page, x, y, text, size):
    page.insert_text((x, y), text, fontname="tiro", fontsize=size, color=(.10,.15,.22))


def comparative(output):
    with pymupdf.open() as proof:
        for first in (0, 3):
            picked = FIGURES[first:first+3]
            page = proof.new_page(width=1000, height=80+len(picked)*355)
            label(page,24,30,"Publication figure comparison",20)
            label(page,34,56,"v0.3.0",12)
            label(page,518,56,"v0.4.0",12)
            for i, name in enumerate(picked):
                top=72+355*i
                label(page,28,top+13,f"Figure {int(name[3:5])}",12)
                place(page,pymupdf.Rect(25,top+22,481,top+340),LAST,name)
                place(page,pymupdf.Rect(517,top+22,973,top+340),FINAL,name)
        proof.save(output/"Before_After_Figure_Comparison.pdf", garbage=4, deflate=True)
    with pymupdf.open() as proof:
        for letter,(name, previous, proposed) in CROPS.items():
            page = proof.new_page(width=792, height=612)
            label(page,28,31,f"Panel {letter}",18)
            label(page,29,54,"v0.3.0",11)
            place(page,pymupdf.Rect(29,61,763,294),LAST,name,previous)
            label(page,29,314,"v0.4.0",11)
            place(page,pymupdf.Rect(29,322,763,580),FINAL,name,proposed)
        proof.save(output/"Enlarged_Panel_Review.pdf", garbage=4, deflate=True)


def provenance(output):
    records = json.loads((LAST/"Figure_Provenance.json").read_text(encoding="utf-8"))
    additions = {
        "fig03_profile": ["results/final/profiles/early/local_deviance.npz",
                          "results/revision/fig03_decomposition.json"],
        "fig04_response": ["results/revision/fig04_components.npz",
                           "results/revision/fig04_apertures.json"],
        "fig07_tracks": ["results/revision/fig07_earth.npz", "results/revision/IC86_effectiveArea.csv",
                         "results/cycle4/tracks/response_82034/flavored_response.npz",
                         "results/revision/fig07_verification.json"],
    }
    for name, record in records.items():
        record["entry_point"] = "scripts/plot_mnras_figures.py"
        if name in additions:
            record["inputs"] = additions[name]
            record["generator"] = ("scripts/plot_mnras_tracks.py" if name == "fig07_tracks"
                                   else "scripts/plot_mnras_figures.py")
        record["sha256"] = {fmt: sha256((FINAL/"figures"/f"{name}.{fmt}").read_bytes()).hexdigest()
                            for fmt in ("pdf","png")}
    (output/"Figure_Provenance.json").write_text(json.dumps(records,ensure_ascii=False,indent=2)+"\n",
                                                encoding="utf-8",newline="\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--provenance-only", action="store_true")
    args = p.parse_args()
    output = FINAL/"review"
    provenance(output)
    if not args.provenance_only:
        comparative(output)


if __name__ == "__main__":
    main()
