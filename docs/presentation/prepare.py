"""Writes the two pictures the slide deck needs that are not committed as they are used.

Run:  .venv\\Scripts\\python.exe docs/presentation/prepare.py [out_dir]     (needs only PySide6)

Both come from files already in the repository; neither is a new screenshot:

    docs/images/wordmark-dark.svg   ->  wordmark_dark.png   the name, large enough for a title slide
    docs/images/editor.png          ->  features_strip.png  its lower half: the same features coloured in
                                                            the bases and listed in the Features table

The default out_dir is `build` beside this file; it is not committed (see .gitignore). `build.js` reads
the pictures from there and takes every other one straight from docs/images and docs/guide/images.
"""
import sys
from pathlib import Path

from PySide6.QtCore import QRect, QRectF, Qt
from PySide6.QtGui import QGuiApplication, QImage, QPainter
from PySide6.QtSvg import QSvgRenderer

ROOT = Path(__file__).resolve().parents[2]
WORDMARK_HEIGHT = 320          # shown at about 1.5 inches, so ~210 dpi on the title slide
FEATURES_STRIP = QRect(0, 500, 1600, 380)   # of docs/images/editor.png, which is 1600x940


def render(svg, height):
    """The drawing as an ARGB image `height` pixels high, as wide as its proportions give."""
    drawing = QSvgRenderer(str(svg))
    if not drawing.isValid():
        raise SystemExit(f"{svg}: not a drawing Qt can read")
    box = drawing.viewBoxF()
    img = QImage(round(height * box.width() / box.height()), height, QImage.Format_ARGB32)
    img.fill(Qt.transparent)
    p = QPainter(img)
    p.setRenderHints(QPainter.Antialiasing | QPainter.SmoothPixmapTransform)
    drawing.render(p, QRectF(0, 0, img.width(), img.height()))
    p.end()
    return img


def crop(png, rect):
    img = QImage(str(png))
    if img.isNull():
        raise SystemExit(f"{png}: not a picture Qt can read")
    if not QRect(0, 0, img.width(), img.height()).contains(rect):
        raise SystemExit(f"{png} is {img.width()}x{img.height()}, too small for {rect}")
    return img.copy(rect)


def main(out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    made = []
    for img, name in (
        (render(ROOT / "docs/images/wordmark-dark.svg", WORDMARK_HEIGHT), "wordmark_dark.png"),
        (crop(ROOT / "docs/images/editor.png", FEATURES_STRIP), "features_strip.png"),
    ):
        if not img.save(str(out_dir / name)):
            raise SystemExit(f"could not write {out_dir / name}")
        made.append(f"{name} ({img.width()}x{img.height()})")
    print("wrote " + ", ".join(made) + f" in {out_dir}")


if __name__ == "__main__":
    QGuiApplication(sys.argv)
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent / "build")
