"""Assemble the verified MNRAS source, figures and lightweight reproduction packages."""

import argparse
import re
from hashlib import sha256
from pathlib import Path
from shutil import copy2
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import pymupdf

ROOT = Path(__file__).resolve().parent.parent
DEST = ROOT / "submission/final"
SOURCES = ROOT / "manuscript/final"

REPRO_PATHS = (
    "pyproject.toml",
    "src",
    "tests",
    "scripts",
    "configs",
    "data/manifests",
    "results/final/environment.json",
    "results/final/native_receipts.json",
    "results/final/profiles",
    "results/final/reference-additions.json",
    "results/final/verification/profile_verification.json",
    "results/final/verification/python-regressions.log",
    "results/final/verification/hermes-regressions.log",
    "results/cycle4/production/source_response_bank.npz",
    "results/cycle4/production/production_likelihood.json",
    "results/cycle4/foreground_profiles",
    "results/cycle4/matched",
    "results/cycle4/tev_ensemble",
    "results/cycle4/fine_cross_epoch",
    "results/cycle4/graph_holdout",
    "results/cycle4/discrepancy",
    "results/cycle4/tracks/conditional_validation.json",
    "results/cycle4/tracks/aa_frag_flavor.json",
    "results/cycle4/tracks/track_photon_scenarios.json",
    "results/cycle4/tracks/response_82034",
    "results/cycle4/nuclei",
    "results/cycle4/verification/reference-metadata.json",
    "results/cycle2/graphs",
    "results/synthetic/graph_pilot.json",
    "results/cycle3/populations/population_consistency.json",
    "results/cycle3/classification/classifications.json",
    "reports/final-evidence-inventory.md",
    "reports/final-claim-audit.md",
    "reports/final-figure-review.md",
    "reports/final-reproduction.md",
    "reports/cycle4-reproduction.md",
    "reports/cycle3-reproduction.md",
    "reports/cycle2-reproduction.md",
    "reports/cycle4-gates.md",
    "reports/cycle4-claim-evidence.csv",
    "submission/final/Figure_Provenance.json",
    "submission/final/Reviewer_Response_Readiness.md",
)

PDFS = {
    "main": "MNRAS_Manuscript_RihaanShah.pdf",
    "supplement": "MNRAS_Supplementary_Material.pdf",
    "figure_review": "MNRAS_Figure_Review.pdf",
    "letter": "Cover_Letter.pdf",
}

BUILD_GUIDE = """# MNRAS LaTeX source

The top-level inputs are main.tex (article), supplement.tex (scientific
supplement), figure_review.tex (independent figure pages), and letter.tex
(cover letter). The MNRAS v3.2 class and independent figure PDFs are included.

Run pdflatex -interaction=nonstopmode -halt-on-error main.tex twice or use
latexmk -pdf main.tex. Compile the other files by changing the input name. The
release was also built with native Tectonic using its standard LaTeX bundle.
Run the compiler with this directory as its working directory.
"""


def files(paths):
    for path in paths:
        if path.is_file():
            yield path
        else:
            assert path.is_dir(), path
            yield from (
                p
                for p in path.rglob("*")
                if p.is_file()
                and "__pycache__" not in p.parts
                and not p.name.endswith(".pyc")
            )


def pack(path, paths, extras=None, checksums=False):
    if extras is None:
        extras = {}
    entries = {name: p.read_bytes() for name, p in paths}
    entries.update({name: value.encode("utf-8") for name, value in extras.items()})
    if checksums:
        entries["SHA256SUMS.txt"] = "".join(
            f"{sha256(blob).hexdigest()}  {name}\n"
            for name, blob in sorted(entries.items())
        ).encode("utf-8")
    with ZipFile(path, "w", compression=ZIP_DEFLATED, compresslevel=7) as z:
        for name, blob in sorted(entries.items()):
            record = ZipInfo(name, date_time=(2026, 12, 1, 0, 0, 0))
            record.compress_type = ZIP_DEFLATED
            z.writestr(record, blob)
    with ZipFile(path) as z:
        assert z.testzip() is None


def heading_block(page, title, next_title):
    text = page.get_text(sort=False)
    block = text.split(title, 1)[1].split(next_title, 1)[0]
    text = " ".join(block.split())
    text = re.sub(r"(?<=\w)- (?=[a-z])", "-", text)
    return text.replace("−-", "−")


def metadata(main, stage):
    with pymupdf.open(main) as doc:
        first = doc[0]
        abstract = heading_block(first, "ABSTRACT", "Key words:")
    text = (SOURCES / "main.tex").read_text(encoding="utf-8")
    title = re.search(r"\\title\[[^\]]+\]\{(.*)\}", text).group(1)
    keywords = re.search(r"\\begin\{keywords\}\s+(.*?)\s+\\end", text, re.DOTALL).group(
        1
    )
    data = (stage / "values.tex").read_text(encoding="utf-8")
    if "still being calculated" in data or "??" in abstract:
        raise ValueError(
            "The publication package requires completed fits and resolved cross-references"
        )
    record = f"""MNRAS Paper

Title
{title}

Abstract
{abstract}

Keywords
{keywords.replace(" -- ", ", ")}

Author and corresponding author
Rihaan Shah
Unaffiliated
rihaan2901@gmail.com
ORCID 0009-0001-4672-5483

Funding
This research received no specific external funding.

Competing interests
The author declares no competing interests.

Data availability
Public Fermi-LAT photon and response products are available from the Fermi Science
Support Center. WCDA and KM2A masks and fluxes, the IceCube cascade map products,
and IceTracks events and instrument response are cited in the manuscript.
Public input versions and checksums are preserved in the research manifests.
Code, table values, portable detector-space products and high-resolution figures
are maintained in the private project repository
https://github.com/qntmspark/residual-sky-tomography
and can be provided to the editorial office or readers by the corresponding author.

AI use
OpenAI Codex assisted with code development, data processing, literature and
manuscript drafting, and preparation and checking of figures. The numerical
results and figure panels were generated by the analysis programs from the stated
inputs. Responsibility for the analysis, interpretation and manuscript rests with
the author.
"""
    (DEST / "Submission_Metadata.txt").write_text(record, encoding="utf-8")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", required=True, type=Path)
    a = p.parse_args()
    stage = a.stage
    for name, output in PDFS.items():
        copy2(stage / "build" / f"{name}.pdf", DEST / output)
    paper = DEST / PDFS["main"]
    metadata(paper, stage)
    figs = DEST / "figures"
    figs.mkdir(exist_ok=True)
    names = sorted((stage / "figures").glob("fig[0-9][0-9]_*.*"))
    assert len(names) == 22, names
    for figure in names:
        copy2(figure, figs / figure.name)
    copy2(stage / "figures/Figure_Contact_Sheet.png", DEST / "Figure_Contact_Sheet.png")
    src_inputs = [(p.name, p) for p in stage.glob("*.tex")]
    src_inputs.append(("mnras.cls", stage / "mnras.cls"))
    src_inputs.extend((f"figures/{p.name}", p) for p in figs.glob("*.pdf"))
    pack(DEST / "MNRAS_LaTeX_Source.zip", src_inputs, {"README.md": BUILD_GUIDE})
    figure_inputs = [
        (p.relative_to(DEST).as_posix(), p)
        for p in files(
            [figs, DEST / "Figure_Contact_Sheet.png", DEST / "Figure_Provenance.json"]
        )
    ]
    figure_inputs.append(
        ("Published_Figure_Review.md", ROOT / "reports/final-figure-review.md")
    )
    pack(DEST / "MNRAS_Figures.zip", figure_inputs, checksums=True)
    raw = (ROOT / "reports/final-reproduction.md").read_text(encoding="utf-8")
    repro_inputs = [
        (p.relative_to(ROOT).as_posix(), p)
        for p in files([ROOT / v for v in REPRO_PATHS])
    ]
    pack(
        DEST / "MNRAS_Reviewer_Reproducibility.zip",
        repro_inputs,
        {"README.md": raw},
        checksums=True,
    )
    for v in PDFS.values():
        with pymupdf.open(DEST / v) as f:
            print(v, len(f), sum(len(page.get_fonts()) for page in f))


if __name__ == "__main__":
    main()
