
"""Render review contact sheets and page-level visual QA images."""
import argparse
from pathlib import Path

import pymupdf
from PIL import Image, ImageDraw


def pages(path, out, scale=1.35):
    with pymupdf.open(path) as doc:
        images = []
        for i, page in enumerate(doc, 1):
            pix = page.get_pixmap(matrix=pymupdf.Matrix(scale, scale), alpha=False)
            image = Image.frombytes("RGB", [pix.width, pix.height], pix.samples)
            if out:
                image.save(out / f"{path.stem}_{i:02}.png")
            images.append(image)
    return images


def contact(items, path, columns, tile, label):
    width, height = tile
    panel = Image.new("RGB", (columns * width, ((len(items)+columns-1)//columns)*height), "#e8edf2")
    draw = ImageDraw.Draw(panel)
    for i, image in enumerate(items):
        image = image.copy()
        image.thumbnail((width-20, height-35), Image.Resampling.LANCZOS)
        x, y = (i % columns)*width, (i//columns)*height
        draw.text((x+13, y+8), f"{label} {i+1}", fill="#1f3046", font_size=16)
        panel.paste(image, (x+(width-image.width)//2, y+28))
    panel.save(path)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", type=Path, required=True)
    p.add_argument("--destination", type=Path, required=True)
    args = p.parse_args()
    build = args.stage / "build"
    qa = args.stage / "qa"
    qa.mkdir(exist_ok=True)
    article = pages(build / "main.pdf", qa)
    review = pages(build / "figure_review.pdf", qa)
    supplement = pages(build / "supplement.pdf", qa)
    pages(build / "letter.pdf", qa)
    figures = [Image.open(f) for f in sorted((args.destination / "figures").glob("fig0*.png"))]
    contact(article,args.destination / "Manuscript_Page_Contact_Sheet.png",4,(380,530),"Manuscript page")
    contact(figures,args.destination / "Figure_Contact_Sheet.png",2,(800,640),"Figure")
    contact(review,qa / "all_review_pages.png",4,(345,485),"Figure review page")
    contact(supplement,qa / "all_supplement_pages.png",3,(360,500),"Supplement page")


if __name__ == "__main__":
    main()
