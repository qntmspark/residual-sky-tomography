"""Prepare the figure-review LaTeX, editable letter companion and contact sheet."""

import argparse
import re
from pathlib import Path

from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parent.parent
CAPTIONS = re.compile(
    r"\\researchfig\{(fig\d+_[a-z]+\.pdf)\}\{[^}]+\}\{(.*)\}$", re.MULTILINE
)
FIGURES = (
    (
        "Observed and predicted LAT counts",
        "Expose the spatial and energy footprint of the fit and its residuals.",
        "Cycle 4 calibrated conventional SOURCE FITS and the fixed source mask.",
    ),
    (
        "The physical fields",
        "Connect radial diffusion to propagated particle density and intrinsic photon morphology.",
        "Calibrated DRAGON2 density FITS and HERMES H I and H2 cubes.",
    ),
    (
        "The foreground-dependent likelihood",
        "Localize the changes in the likelihood ordering in energy and Galactic longitude.",
        "Final-cycle paired profiles and local-deviance arrays for SOURCE and early.",
    ),
    (
        "Projection and detector response",
        "Trace rays through the computed disc and compare shapes after independent detector responses.",
        "DRAGON2 radial proton grid, fine true-sky HERMES cubes and LAT PSF0 and PSF3 predictions.",
    ),
    (
        "Graph topology and epoch coherence",
        "Show how tracer-defined edges act on observed residuals and validate the local sum.",
        "HI4PI and Planck CO, actual Laplacians and the fine independently fitted early and late atlases.",
    ),
    (
        "Known-class recovery and withheld models",
        "Link the grouped classification result to the template feature geometry and rejection coverage.",
        "Controlled detector template banks, full-band projected features and the four group holdouts.",
    ),
    (
        "Matched GeV and TeV sky regions",
        "Show each survey footprint with physical predictions and the GeV-constrained hadronic contribution.",
        "WCDA and KM2A masks and fluxes, HERMES map and nuclear ensemble, and matched LAT fits.",
    ),
    (
        "Conditional neutrino observables",
        "Identify information removed by reconstruction, pooling and RA conditioning.",
        "Earth-flavor HERMES cubes, IC86 effective area, folded track arrays and pooling comparison.",
    ),
    (
        "Tested foreground alternatives",
        "Relate perturbations of the expected counts to the observed and simulated contrast shifts.",
        "Earlier folded templates, the discrepancy generator and 96 archived realizations per case.",
    ),
)


def prepare(staged, figures):
    staged.mkdir(parents=True, exist_ok=True)
    captions = {}
    for path in (ROOT / "manuscript/final").glob("*.tex"):
        for name, caption in CAPTIONS.findall(path.read_text(encoding="utf-8")):
            surplus = caption.count("}") - caption.count("{")
            if surplus not in (0, 1) or (surplus and not caption.endswith("}")):
                raise ValueError(f"Unbalanced figure caption in {path}: {name}")
            captions[name] = caption[:-1] if surplus else caption
    if len(captions) != len(FIGURES):
        raise ValueError(
            f"Expected {len(FIGURES)} main figure captions, recovered {len(captions)}"
        )
    doc = [
        r"\documentclass[11pt]{article}",
        r"\usepackage[margin=17mm]{geometry}",
        r"\usepackage{graphicx,amsmath,hyperref}",
        r"\newcommand{\HI}{\mbox{H\,\textsc{i}}}",
        r"\newcommand{\Htwo}{\mbox{H$_2$}}",
        r"\graphicspath{{figures/}}",
        r"\setlength{\parindent}{0pt}",
        r"\begin{document}",
    ]
    for i, ((name, caption), (title, purpose, products)) in enumerate(
        zip(sorted(captions.items()), FIGURES), 1
    ):
        doc.extend(
            [
                rf"\section*{{Figure {i}. {title}}}",
                r"\vspace{-2mm}",
                rf"\begin{{center}}\includegraphics[width=\linewidth,height=.63\textheight,keepaspectratio]{{{name}}}\end{{center}}",
                r"\small " + caption,
                "",
                r"\textbf{Scientific purpose.} " + purpose,
                "",
                r"\textbf{Associated products.} " + products,
                r"\clearpage",
            ]
        )
    doc.append(r"\end{document}")
    (staged / "figure_review.tex").write_text("\n".join(doc) + "\n", encoding="utf-8")
    parts = (
        (ROOT / "submission/final/Cover_Letter.txt")
        .read_text(encoding="utf-8")
        .strip()
        .split("\n\n")
    )
    substitutions = {
        ord("“"): chr(96) * 2,
        ord("”"): "''",
        ord("’"): "'",
        ord("&"): r"\&",
    }
    letter = [
        r"\documentclass[11pt]{article}",
        r"\usepackage[margin=30mm]{geometry}",
        r"\usepackage{hyperref}",
        r"\setlength{\parindent}{0pt}",
        r"\setlength{\parskip}{0.8em}",
        r"\pagestyle{empty}",
        r"\begin{document}",
        r"\noindent{\large \bfseries Manuscript cover letter}\par",
        *[p.translate(substitutions).replace("\n", r"\\") + "\n" for p in parts],
        r"\end{document}",
    ]
    (staged / "letter.tex").write_text("\n".join(letter) + "\n", encoding="utf-8")
    cell_width, cell_height = 750, 590
    out = Image.new("RGB", (3 * cell_width, 3 * cell_height), "#e4e8ec")
    draw = ImageDraw.Draw(out)
    for k, name in enumerate(sorted(captions)):
        xpos, ypos = k % 3 * cell_width, k // 3 * cell_height
        with Image.open(figures / Path(name).with_suffix(".png")) as source:
            tile = source.convert("RGB")
            tile.thumbnail((cell_width - 36, cell_height - 60))
            out.paste(tile, (xpos + (cell_width - tile.width) // 2, ypos + 42))
        draw.text(
            (xpos + 19, ypos + 13),
            f"Figure {k + 1}  |  {FIGURES[k][0]}",
            fill="#203040",
            font_size=21,
        )
    out.save(figures / "Figure_Contact_Sheet.png")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", type=Path, required=True)
    p.add_argument("--figures", type=Path, required=True)
    a = p.parse_args()
    prepare(a.stage, a.figures)
