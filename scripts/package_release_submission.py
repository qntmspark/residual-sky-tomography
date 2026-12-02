
"""Assemble the private publication package from the verified release checkout."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
from shutil import copy2

import pymupdf

from package_final_submission import BUILD_GUIDE, PDFS, files, pack
from validate_final_pdfs import bibliography, document, zip_inventory

ROOT = Path(__file__).resolve().parent.parent
SOURCES = ROOT / "manuscript/release"
DEST = ROOT / "submission/release"
REVIEW = (
    "pyproject.toml", "requirements-lock.txt", ".github/workflows/scientific-regressions.yml",
    "Snakefile", "Cycle2.smk", "Cycle3.smk", "Cycle4.smk", "environment.yml", "data_manifest.yaml",
    "src", "scripts", "tests", "configs", "data/manifests",
    "third_party", "THIRD_PARTY_NOTICES.md", "DATA_AVAILABILITY.md", "CITATION.cff",
    "docs/reproduction.md", "docs/methodology.md", "docs/limitations.md",
    "reports/release-claim-audit.md", "reports/final-reproduction.md",
    "reports/cycle2-reproduction.md", "reports/cycle3-reproduction.md", "reports/cycle4-reproduction.md",
    "results/final/profiles/early", "results/final/profiles/SOURCE/response_bank.npz",
    "results/release/late", "results/release/attribution.json", "results/release/numerical_validation.json",
    "results/cycle4/production/production_likelihood.json", "results/cycle4/hermes/nonlinear_offset.fits",
    "results/cycle4/fine_cross_epoch", "results/cycle4/graph_holdout", "results/cycle4/matched",
    "results/cycle4/tracks/conditional_validation.json",
    "submission/release/Figure_Provenance.json", "submission/release/Reviewer_Response_Readiness.md",
    "submission/release/requirements-publication.txt",
)
REVIEW_README = """# Residual-sky tomography reviewer package

Use Python 3.12. From this directory, install and independently refit the
conventional and radial calibrated full and retained models at both angular
levels in the disjoint early and late data.

    python -m pip install -r requirements-lock.txt -e .
    python scripts/verify_release_profiles.py --refit --out verification.json
    python scripts/plot_release_figures.py --only 3 --out regenerated-figures
    python -m pytest -q tests/test_release_profiles.py

Set OPENBLAS_NUM_THREADS=1 in your shell before the refit. Without --refit,
the verifier checks closure, gates, count partition and archive checksums
without a new minimization. See docs/reproduction.md for native regeneration.
The optional large-input retrospective tests in the original suite use the
full repository and some local native caches.

Verify SHA256SUMS.txt before use. The package contains project results and
derived detector-space data accessible to reviewers by arrangement. Consult
THIRD_PARTY_NOTICES.md for source terms and DATA_AVAILABILITY.md for released
inputs. The figures and LaTeX distribution are separate submission archives.
"""


def paths(root, names):
    return [(p.relative_to(root).as_posix(), p) for p in files([root / v for v in names])]


def verify(destination=DEST, sources=SOURCES):
    summary = {}
    for key, name in PDFS.items():
        target = destination / name
        info, content = document(target)
        info["bytes"] = target.stat().st_size
        assert "??" not in content
        if key == "main":
            counts = lambda title: len(set(re.findall(rf"(?m)^{title} (\d+)\.", content)))
            info.update(tables=counts("Table"), figures=counts("Figure"),
                        figure_alt_text_blocks=content.count("Alt text:"),
                        abstract_words=len(content.split("ABSTRACT",1)[1].split("Key words:",1)[0].split()))
            assert info["tables"] == len(re.findall(r"\\label\{tab:", "\n".join(
                f.read_text(encoding="utf-8") for f in sources.glob("*.tex") if f.stem != "supplement")))
            assert info["figures"] == info["figure_alt_text_blocks"] == 8
            assert info["abstract_words"] <= 250 and info["bytes"] < 10_000_000
            assert "178.84" in content and "258.60" in content
            assert "[!tp]" not in content
        summary[name] = info
    loaded = {}
    for path in sorted((destination / "figures").glob("*.pdf")):
        with pymupdf.open(path) as doc:
            assert len(doc) == 1 and not doc.is_repaired
            size = doc[0].rect
            assert size.width >= 450 and size.height >= 150 and doc[0].get_fonts()
            loaded[path.name] = [round(size.width, 2), round(size.height, 2)]
    assert len(loaded) == 12
    all_files = [p for p in sorted(destination.rglob("*")) if p.is_file() and p.name != "SHA256SUMS.txt"]
    size = sum(p.stat().st_size for p in all_files)
    assert size < 350_000_000 and max(p.stat().st_size for p in all_files) < 100_000_000
    (destination / "SHA256SUMS.txt").write_text(
        "".join(f"{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(destination).as_posix()}\n" for p in all_files),
        encoding="utf-8", newline="\n")
    return {"pdfs": summary, "references": bibliography(sources),
            "figure_dimensions_points": loaded, "archives": zip_inventory(destination),
            "submission_directory_bytes": size}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--validation", type=Path, required=True)
    args = parser.parse_args()
    for name, output in PDFS.items():
        copy2(args.stage / "build" / f"{name}.pdf", DEST / output)
    figs = DEST / "figures"
    pack(DEST / "MNRAS_LaTeX_Source.zip",
         [(p.name,p) for p in args.stage.glob("*.tex")]
         + [("mnras.cls",args.stage/"mnras.cls"), ("MNRAS_README.txt",args.stage/"MNRAS_README.txt")]
         + [(f"figures/{p.name}",p) for p in figs.glob("*.pdf")],
         {"README.md": BUILD_GUIDE}, checksums=True)
    pack(DEST / "MNRAS_Figures.zip",
         paths(DEST,("figures", "Figure_Contact_Sheet.png", "Figure_Provenance.json"))
         + [("Published_Figure_Review.md",ROOT/"reports/release-figure-review.md")],
         checksums=True)
    pack(DEST / "MNRAS_Reviewer_Reproducibility.zip", paths(ROOT, REVIEW),
         {"README.md": REVIEW_README}, checksums=True)
    validation = json.dumps(verify(), indent=2) + "\n"
    args.validation.write_text(validation, encoding="utf-8")
    print(validation, end="")


if __name__ == "__main__":
    main()
