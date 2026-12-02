
"""Build the curated private validation package from native LaTeX outputs."""

import argparse
from hashlib import sha256
import json
import re
from pathlib import Path
from shutil import copy2

import pymupdf

from package_final_submission import BUILD_GUIDE, PDFS, pack
from package_release_submission import REVIEW_README, paths, verify


ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "submission/validation"
SOURCES = ROOT / "manuscript/validation"
REVIEW = (
    "pyproject.toml", "requirements-lock.txt", ".github/workflows/scientific-regressions.yml",
    "Snakefile", "Cycle2.smk", "Cycle3.smk", "Cycle4.smk", "environment.yml", "data_manifest.yaml",
    "src", "scripts", "tests", "configs", "data/manifests", "third_party", "THIRD_PARTY_NOTICES.md",
    "CITATION.cff", "DATA_AVAILABILITY.md", "docs/reproduction.md",
    "docs/validation-reproduction.md", "docs/limitations.md",
    "results/final/profiles/early", "results/validation/source_counts.npz",
    "results/release/late", "results/cycle4/production/production_likelihood.json",
    "results/cycle4/hermes/nonlinear_offset.fits",
    "results/validation/attribution_early.json", "results/validation/attribution_late.json",
    "results/validation/epoch_events.json", "results/validation/population_consistency.json",
    "results/validation/wcda_inner_joint_realizations.npz",
    "results/validation/refined_components.npz", "results/validation/native_components.json",
    "results/validation/late_refinement.json", "results/validation/reference_verification.json",
    "results/validation/response_figure_profiles.json",
    "submission/validation/Figure_Provenance.json", "submission/validation/requirements-publication.txt",
)
DRAFT_REPRO = REVIEW_README.replace(
    "python -m pytest -q tests/test_release_profiles.py",
    "python -m pytest -q tests/test_release_profiles.py tests/test_validation_science.py")
DRAFT_REPRO += """
For the new matched native central tier and the 32 independent fits across both epochs:

    python scripts/lat_validate_refinement.py verify --out results/validation
    python scripts/lat_release_attribution.py --sample results/final/profiles/early --epoch early --out attributed-early.json
    python scripts/lat_release_attribution.py --sample results/release/late --epoch late --out attributed-late.json

See docs/validation-reproduction.md for the receipt comparisons and native
observation and figure instructions.
"""


def audit_current_text(stage):
    required = [*SOURCES.glob("*.tex"), DEST/"Cover_Letter.txt", DEST/"Submission_Metadata.txt",
                stage/"main.tex", stage/"letter.tex"]
    prohibited = ("OpenAI Codex", "AI use")
    for document in required:
        text = document.read_text(encoding="utf-8")
        assert all(marker not in text for marker in prohibited), document.name
    for file in ("main.pdf", "letter.pdf"):
        with pymupdf.open(stage/"build"/file) as doc:
            text = "".join(p.get_text() for p in doc)
            assert all(marker not in text for marker in prohibited), file


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args = p.parse_args()
    stage = args.stage
    audit_current_text(stage)
    for kind, name in PDFS.items():
        copy2(stage/"build"/f"{kind}.pdf", DEST/name)
    figure_inputs = sorted((DEST/"figures").glob("*.pdf"))
    archive_inputs = [(f"figures/{file.name}",file) for file in figure_inputs]
    compiler_inputs = [(file.name,file) for file in stage.glob("*.tex")] + [
        ("mnras.cls",stage/"mnras.cls"),("MNRAS_README.txt",stage/"MNRAS_README.txt")]
    figures = paths(DEST,("figures","Figure_Contact_Sheet.png","Figure_Provenance.json"))
    figures += [("Figure_Revision_Report.md",ROOT/"submission/validation/Figure_Revision_Report.md")]
    pack(DEST/"MNRAS_LaTeX_Source.zip",compiler_inputs+archive_inputs,{"README.md":BUILD_GUIDE},checksums=True)
    pack(DEST/"MNRAS_Figures.zip",figures,checksums=True)
    curated = [(name,file) for name,file in paths(ROOT,REVIEW)
               if not (name.startswith("scripts/") and file.name.startswith(
                    ("prepare_", "package_", "render_release_", "write_final_tex", "validate_final_pdfs")))]
    assert all("hermes-upstream-draft" not in name for name,_ in curated)
    assert all("results/archival/lhaaso" not in name and "anc/" not in name for name,_ in curated)
    pack(DEST/"MNRAS_Reviewer_Reproducibility.zip",curated,{"README.md":DRAFT_REPRO},checksums=True)
    checked = verify(DEST, SOURCES)
    verification = json.loads((ROOT / "results/validation/reference_verification.json").read_text(encoding="utf-8"))
    cited = set(re.findall(r"\\bibitem\[[^\]]*\]\{([^{}]+)\}",
                           (SOURCES / "references.tex").read_text(encoding="utf-8")))
    assert cited == {entry["citekey"] for entry in verification["records"]}
    assert checked["references"] == verification["entries"] == len(cited)
    checked["packages_sha256"]={f.name:sha256(f.read_bytes()).hexdigest() for f in sorted(DEST.glob("*.zip"))}
    args.out.write_text(json.dumps(checked,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(json.dumps(checked,indent=2))


if __name__=="__main__":
    main()
