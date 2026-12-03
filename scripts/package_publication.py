"""Package and audit the distinct editorial and internal review deliverables."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
from shutil import copy2

import pymupdf

from package_final_submission import BUILD_GUIDE, PDFS, pack
from package_release_submission import paths
from package_mnras_revision import REPRO_INPUTS as BASE_INPUTS
from validate_final_pdfs import bibliography, document, zip_inventory


ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT/"submission/publication"
EDITORIAL = DEST/"editorial"
REVIEW_DIR = DEST/"review"
SOURCE = ROOT/"manuscript/publication"
VALIDATION = ROOT/"results/publication"
PUBLICATION = "publication_validation.json"
REPRO_INPUTS = BASE_INPUTS + (
    "docs/publication-reproduction.md", "results/cycle2/graphs/graph_covariates.npz",
    "results/cycle4/emission/calibrated_base_1024/hadronic_h2_emission.json",
    "results/cycle4/emission/calibrated_base_1024/hadronic_hi_emission.json",
    "results/publication/gamma_components.npz", "results/publication/gamma_native.json",
    "results/publication/gamma_projection.json", "results/publication/regional_lat.json",
    "results/publication/frozen_figures.json", "submission/publication/review/Figure_Provenance.json",
    "manuscript/publication/results.tex", "manuscript/publication/supplement.tex",
    "manuscript/publication/multimessenger.tex", "manuscript/publication/figure_alt.tex",
    "manuscript/publication/publication_values.tex",
)
EXCLUDED_SCRIPTS = ("prepare_", "package_", "render_", "write_final_tex", "validate_final_pdfs")


def page_files():
    for kind, name in PDFS.items():
        yield kind, (REVIEW_DIR if kind == "figure_review" else EDITORIAL)/name


def package(stage):
    for kind, destination in page_files():
        copy2(stage/"build"/f"{kind}.pdf", destination)
    source_files = [(f.name, f) for f in stage.glob("*.tex") if f.stem != "figure_review"] + [
        (name, stage/name) for name in ("mnras.cls", "MNRAS_README.txt")]
    panels = paths(DEST, ("figures",))
    source_files += [(name, file) for name, file in panels if file.suffix == ".pdf"]
    guide = BUILD_GUIDE.replace("figure_review.tex (independent figure pages), and letter.tex", "and letter.tex")
    pack(EDITORIAL/"MNRAS_LaTeX_Source.zip", source_files, {"README.md": guide}, checksums=True)
    pack(REVIEW_DIR/"MNRAS_Figures.zip", panels + [
        (name, REVIEW_DIR/name) for name in ("Figure_Contact_Sheet.png","Figure_Provenance.json",
                                           "Figure_Revision_Report.md")], checksums=True)
    curated = [(name, file) for name, file in paths(ROOT, REPRO_INPUTS)
               if not (name.startswith("scripts/") and file.name.startswith(EXCLUDED_SCRIPTS))]
    assert all("hermes-upstream-draft" not in name and "anc/" not in name
               and not name.startswith("results/archival/lhaaso") for name,_ in curated)
    readme = ("# Residual-sky tomography reviewer package\n\n"
              "Read docs/publication-reproduction.md for the pinned setup, portable figures and original count-space "
              "refits, portable figure recipes and the central-refinement conditions.\n")
    pack(REVIEW_DIR/"MNRAS_Reviewer_Reproducibility.zip", curated, {"README.md": readme}, checksums=True)


def verify():
    page_data = {}
    for kind, path in page_files():
        data, prose = document(path)
        assert "??" not in prose and "OpenAI Codex" not in prose and "AI use" not in prose
        data["bytes"] = path.stat().st_size
        if kind == "main":
            data["figures"] = len(set(re.findall(r"(?m)^Figure (\d+)\.",prose)))
            data["tables"] = len(set(re.findall(r"(?m)^Table (\d+)\.",prose)))
            data["alt_text_blocks"] = prose.count("Alt text:")
            data["abstract_words"] = len(prose.split("ABSTRACT",1)[1].split("Key words:",1)[0].split())
            assert data["figures"] == data["alt_text_blocks"] == 8
            assert data["tables"] == 7 and data["bytes"] < 10_000_000
            assert all(k in prose for k in ("178.84", "258.60", "443.24", "81.05"))
        if kind == "supplement":
            assert all(label in prose for label in ("Figure S3:", "Table S6:"))
        if kind == "figure_review":
            assert data["pages"] == 13
        page_data[path.name] = data
    for name, count in (("Before_After_Figure_Comparison.pdf", 2), ("Enlarged_Figure_Previews.pdf", 2)):
        with pymupdf.open(REVIEW_DIR/name) as doc:
            assert doc.page_count == count and all(p.get_xobjects() for p in doc)
        page_data[name] = {"pages":count, "bytes":(REVIEW_DIR/name).stat().st_size}
    ref = json.loads((ROOT/"results/validation/reference_verification.json").read_text(encoding="utf-8"))
    citekeys = set(re.findall(r"\\bibitem\[[^\]]*\]\{([^{}]+)\}", (SOURCE/"references.tex").read_text(encoding="utf-8")))
    assert citekeys == {entry["citekey"] for entry in ref["records"]}
    assert len(citekeys) == bibliography(SOURCE) == 71
    source_text = (EDITORIAL/"Submission_Metadata.txt").read_text(encoding="utf-8")
    assert "Unaffiliated" in source_text and "AI use" not in source_text
    figure_data = {}
    for path in sorted((DEST/"figures").glob("*.pdf")):
        with pymupdf.open(path) as doc:
            assert len(doc) == 1 and not doc.is_repaired
            page = doc[0]
            fonts = {x[0] for x in page.get_fonts()}
            assert page.rect.width >= 450 and page.rect.height >= 150 and fonts
            assert all(doc.extract_font(f)[-1] or "/Type3" in doc.xref_object(f) for f in fonts)
            figure_data[path.name] = {"points":list(page.rect.br),"embedded_fonts":len(fonts)}
    assert len(figure_data) == 13
    zips = {**zip_inventory(EDITORIAL), **zip_inventory(REVIEW_DIR)}
    assert len(zips) == 3
    files = [p for p in DEST.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt"]
    size = sum(p.stat().st_size for p in files)
    assert size < 350_000_000 and max(p.stat().st_size for p in files) < 100_000_000
    (DEST/"SHA256SUMS.txt").write_text("".join(
        f"{sha256(p.read_bytes()).hexdigest()}  {p.relative_to(DEST).as_posix()}\n"
        for p in sorted(files)),encoding="utf-8",newline="\n")
    return {"pdfs":page_data,"references":len(citekeys),"figures":figure_data,"archives":zips,
            "submission_directory_bytes":size,
            "checksummed_files":len(files),
            "archives_sha256":{p.name:sha256(p.read_bytes()).hexdigest() for p in sorted(DEST.rglob("*.zip"))}}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", type=Path, help="Provide the native compilation directory when building archives.")
    a = p.parse_args()
    if a.stage:
        package(a.stage)
    checked = verify()
    (VALIDATION/PUBLICATION).write_text(json.dumps(checked,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(f'{checked["checksummed_files"]} files, {len(checked["figures"])} figures, {checked["references"]} references and 3 archives verified')


if __name__ == "__main__":
    main()
