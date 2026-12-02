"""Validate compiled release PDFs, bibliography closure, and archived file checksums."""

import argparse
import hashlib
import json
import re
from pathlib import Path
from zipfile import ZipFile

import pymupdf

FOLDER = Path(__file__).resolve().parent.parent
NAMES = {
    "main": "MNRAS_Manuscript_RihaanShah.pdf",
    "supplement": "MNRAS_Supplementary_Material.pdf",
    "figure_review": "MNRAS_Figure_Review.pdf",
    "letter": "Cover_Letter.pdf",
}


def document(path):
    with pymupdf.open(path) as pdf:
        assert not pdf.is_repaired and len(pdf) > 0, path
        fonts = set()
        pages = []
        for p in pdf:
            ext = p.rect
            if not (590 <= ext.width <= 615 and 775 <= ext.height <= 845):
                raise ValueError(
                    f"Unexpected PDF extent on {path} page {p.number + 1}: {ext}"
                )
            fonts.update(x[0] for x in p.get_fonts())
            data = p.get_text()
            assert len(data.strip()) > 120, (path, p.number)
            for block in p.get_text("blocks"):
                if not pymupdf.Rect(4, 4, ext.width - 4, ext.height - 4).contains(
                    pymupdf.Rect(block[:4])
                ):
                    raise ValueError(
                        f"Block too close to PDF edge in {path}, page {p.number + 1}: {block[:4]}"
                    )
            pages.append(data)
        empty = [f for f in fonts if not pdf.extract_font(f)[-1]]
        # Type 3 fonts are intrinsically embedded char procedures.
        empty = [f for f in empty if "/Type3" not in pdf.xref_object(f)]
        if empty:
            raise ValueError(f"Missing font data in {path}: {empty}")
    return {"pages": len(pages), "embedded_font_resources": len(fonts)}, "\n".join(
        pages
    )


def bibliography(source):
    refs = (source / "references.tex").read_text(encoding="utf-8")
    acceptable = re.findall(r"\\bibitem\[[^\]]*\]\{([^{}]+)\}", refs)
    all_cites = []
    for name in (
        "main",
        "theory",
        "methods",
        "results",
        "multimessenger",
        "discussion",
    ):
        prose = (source / f"{name}.tex").read_text(encoding="utf-8")
        all_cites.extend(
            key.strip()
            for group in re.findall(r"\\cite[a-z]*\{([^{}]+)\}", prose)
            for key in group.split(",")
        )
    assert len(acceptable) == len(set(acceptable)), "Duplicate bibliography key"
    assert set(acceptable) == set(all_cites), (
        set(acceptable) - set(all_cites),
        set(all_cites) - set(acceptable),
    )
    return len(acceptable)


def zip_inventory(release):
    output = {}
    for path in release.glob("*.zip"):
        with ZipFile(path) as archive:
            assert archive.testzip() is None
            names = archive.namelist()
            assert len(names) == len(set(names))
            assert all(
                ".." not in Path(n).parts and not n.startswith(("/", "\\"))
                for n in names
            )
            if "SHA256SUMS.txt" in names:
                hashes = archive.read("SHA256SUMS.txt").decode("utf-8").splitlines()
                assert len(hashes) == len(names) - 1
                for entry in hashes:
                    want, name = entry.split("  ", 1)
                    actual = hashlib.sha256(archive.read(name)).hexdigest()
                    assert actual == want, name
            output[path.name] = {
                "members": len(names),
                "size_bytes": path.stat().st_size,
            }
    return output


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--release", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    pdfs = {}
    for key, name in NAMES.items():
        path = a.release / name
        info, content = document(path)
        if key == "main":
            assert "??" not in content
            info["tables"] = len(set(re.findall(r"(?m)^Table (\d+)\.", content)))
            info["main_figures"] = len(set(re.findall(r"(?m)^Figure (\d+)\.", content)))
            info["figure_alt_text_blocks"] = content.count("Alt text:")
            abstract = content.split("ABSTRACT", 1)[1].split("Key words:", 1)[0]
            info["abstract_words"] = len(abstract.split())
            assert info["tables"] == 7 and info["main_figures"] == 9, info
            assert info["figure_alt_text_blocks"] == 9 and info["abstract_words"] <= 250, info
            assert path.stat().st_size < 10_000_000
        pdfs[name] = info
    result = {
        "pdfs": pdfs,
        "reference_count": bibliography(FOLDER / "manuscript/final"),
        "archives": zip_inventory(a.release),
    }
    all_files = [p for p in a.release.rglob("*") if p.is_file()]
    assert all(p.stat().st_size < 100_000_000 for p in all_files)
    assert sum(p.stat().st_size for p in all_files) < 350_000_000
    result["largest_release_file_bytes"] = max(p.stat().st_size for p in all_files)
    output = json.dumps(result, indent=2) + "\n"
    if a.out:
        a.out.write_text(output, encoding="utf-8")
    print(output, end="")


if __name__ == "__main__":
    main()
