
"""Assemble review pages and submission metadata from the release LaTeX sources."""
import argparse
import re
from pathlib import Path

from prepare_final_documents import CAPTIONS


PURPOSE = (
    "Distinguishes the intrinsic Galactic field from expected and observed detector counts.",
    "Displays propagated density and its energy-dependent ratio on the native physical grid.",
    "Traces the early source-retained reversal to the reconstructed likelihood cells.",
    "Compares the true hadronic sky with expected counts after two LAT responses.",
    "Connects tracer-weighted graphs and residuals in disjoint observing epochs.",
    "Compares GeV and TeV observations and predictions using survey-specific source masks.",
    "Shows the public track response and the remaining conditional directional information.",
    "Shows count perturbations and their independently refitted likelihood shifts.",
)


def text(path):
    return path.read_text(encoding="utf-8")


def prepare(stage, destination):
    captions = {}
    for path in stage.glob("*.tex"):
        for name, caption in CAPTIONS.findall(text(path)):
            if caption.count("}") > caption.count("{"):
                caption = caption[:-1]
            if caption.count("}") != caption.count("{"):
                raise ValueError(f"Unbalanced caption for {name}")
            captions[name] = caption
    if len(captions) != len(PURPOSE):
        raise ValueError(f"Expected {len(PURPOSE)} main figures, found {len(captions)}")
    extra = (
        ("s01_holdout.pdf", "S1", "Projected template geometry and conditional performance in four physical holdouts."),
        ("s02_lat_atlas.pdf", "S2", "Complete four-band LAT count, prediction and residual atlas."),
        ("fig10_nuclei.pdf", "Nuclear checks", "Local nuclear validation and the high-energy extrapolation boundary."),
        ("fig11_refinement.pdf", "Angular refinement", "Numerical behavior under changes of the adaptive angular level."),
    )
    if (stage / "figures/s03_spectra.pdf").is_file():
        extra += (("s03_spectra.pdf", "S3", "Survey-specific GeV and TeV apertures and validated spectral comparisons."),)
    doc = [
        r"\documentclass[11pt]{article}", r"\usepackage[margin=17mm]{geometry}",
        r"\usepackage{graphicx,amsmath,hyperref}", r"\graphicspath{{figures/}}",
        r"\newcommand{\HI}{\mbox{H\,\textsc{i}}}", r"\newcommand{\Htwo}{\mbox{H$_2$}}",
        r"\setlength{\parindent}{0pt}", r"\begin{document}",
    ]
    rows = [(name, str(i), caption, purpose) for i, ((name, caption), purpose)
            in enumerate(zip(sorted(captions.items()), PURPOSE), 1)]
    purposes = {
        "fig03_regions.pdf": "Localizes the foreground-dependent likelihood reversal in three Galactic fields.",
        "fig06_emission.pdf": "Compares two intrinsic emission mechanisms at the same native energy.",
    }
    rows = [(name, label, caption, purposes.get(name, purpose)) for name, label, caption, purpose in rows]
    rows += [(name, label, purpose, "") for name, label, purpose in extra]
    for name, label, caption, purpose in rows:
        doc.extend((rf"\section*{{Figure {label}}}",
                    rf"\begin{{center}}\includegraphics[width=\linewidth,height=.69\textheight,keepaspectratio]{{{name}}}\end{{center}}",
                    r"\small " + caption, "", purpose, r"\clearpage"))
    (stage / "figure_review.tex").write_text("\n".join([*doc, r"\end{document}", ""]), encoding="utf-8")
    trans = str.maketrans({"’": "'", "−": "$-$", "&": r"\&"})
    letter = text(destination / "Cover_Letter.txt").strip().translate(trans)
    parts = [p.replace("\n",r"\\") for p in letter.split("\n\n")]
    doc = [
        r"\documentclass[11pt]{article}", r"\usepackage[margin=28mm]{geometry}",
        r"\setlength{\parindent}{0pt}", r"\setlength{\parskip}{0.8em}", r"\pagestyle{empty}",
        r"\begin{document}", r"{\large\bfseries Manuscript cover letter}\par",
        "\n\n".join(parts), r"\end{document}", "",
    ]
    (stage / "letter.tex").write_text("\n".join(doc), encoding="utf-8")


def metadata(source, destination, include_ai_use=True):
    abstract = text(source / "abstract.tex")
    if r"\ValidationLateAbstract{}" in abstract:
        definitions = text(source / "validation_values.tex")
        response = re.search(r"\\newcommand\{\\ValidationLateAbstract\}\{(.*?)\n?\}", definitions, re.S)
        if response is None:
            raise ValueError("Missing validation abstract sentence")
        abstract = abstract.replace(r"\ValidationLateAbstract{}", response[1].lstrip("%").strip())
    abstract = " ".join(abstract.split())
    abstract = re.sub(r"\$([-+]\d+\.\d+)\$",r"\1",abstract)
    abstract = abstract.replace(r"\,", " ").replace("~"," ")
    abstract = re.sub(r"(?<!\w)-(?=\d)", "−", abstract)
    if any(c in abstract for c in ("\\", "$", "{", "}")):
        raise ValueError("Unsupported abstract markup")
    main = text(source / "main.tex")
    title = re.search(r"\\title\[[^\]]+\]\{(.*)\}", main)[1]
    keywords = re.search(r"\\begin\{keywords\}\s+(.*?)\s+\\end\{keywords\}", main, re.S)[1]
    sections = (
        ("Title", title), ("Abstract", abstract), ("Keywords", keywords.replace(" -- ", ", ")),
        ("Author and corresponding author", "Rihaan Shah\nUnaffiliated\nrihaan2901@gmail.com\nORCID 0009-0001-4672-5483"),
        ("Funding", "This research received no specific external funding."),
        ("Competing interests", "The author declares no competing interests."),
        ("Data availability", "The public detector and physical inputs are cited in the paper and provenance manifests. The current repository and prepared derived artifacts are private. The corresponding author can provide the portable reviewer package, code and other derived materials upon request."),
    )
    if include_ai_use:
        sections += (("AI use", "OpenAI Codex assisted with code development, data processing, literature and manuscript drafting, and preparation and checking of figures. The numerical results and figure panels were generated by the analysis programs from the stated inputs. Responsibility for the analysis, interpretation and manuscript rests with the author."),)
    (destination / "Submission_Metadata.txt").write_text(
        "MNRAS Paper\n\n" + "\n\n".join(f"{name}\n{body}" for name, body in sections) + "\n",
        encoding="utf-8", newline="\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", type=Path, required=True)
    p.add_argument("--destination", type=Path, required=True)
    p.add_argument("--omit-ai-use", action="store_true")
    a = p.parse_args()
    prepare(a.stage, a.destination)
    metadata(a.stage, a.destination, include_ai_use=not a.omit_ai_use)


if __name__ == "__main__":
    main()
