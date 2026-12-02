"""Writes every picture file of the program from the three drawings in docs/images/.

Run:  python packaging/make_icon.py        (needs only PySide6, which the app already needs; no Pillow)

The outputs are committed, so a normal build does not run this. Re-run it only after changing a drawing:
    docs/images/icon.svg                         the icon: the A drawn as two DNA strands with one base pair, on a light rounded tile
    docs/images/wordmark.svg, wordmark-dark.svg  the name with that A in it (the README shows them); dark: light letters
        ->  packaging/DNAtelier.ico              the exe icon, 7 sizes (16 to 256 px)
        ->  app/logo/icon_<size>.png             the same sizes, for the window icon (main.py)
        ->  app/logo/wordmark.png, ..._dark      for the welcome page (light and dark theme), at twice the size shown

The letters in the drawings are outlines of Nunito (SIL Open Font License 1.1), so no font is needed here or in the program.
"""
import struct
import sys
from pathlib import Path

from PySide6.QtCore import QBuffer, QByteArray, QIODevice, QRectF, Qt
from PySide6.QtGui import QGuiApplication, QImage, QPainter
from PySide6.QtSvg import QSvgRenderer

ROOT = Path(__file__).resolve().parent.parent
SIZES = (16, 24, 32, 48, 64, 128, 256)
ICO = ROOT / "packaging" / "DNAtelier.ico"
LOGO_DIR = ROOT / "app" / "logo"
DOCS = ROOT / "docs" / "images"
WORDMARK_HEIGHT = 120   # pixels, shown at half of it


def render(svg, height, width=None):
    """The drawing as an ARGB image `height` pixels high (as wide as its proportions give, unless `width` is given)."""
    drawing = QSvgRenderer(str(svg))
    if not drawing.isValid():
        raise SystemExit(f"{svg}: not a drawing Qt can read")
    box = drawing.viewBoxF()
    width = width or round(height * box.width() / box.height())
    img = QImage(width, height, QImage.Format_ARGB32)
    img.fill(Qt.transparent)
    p = QPainter(img)
    p.setRenderHints(QPainter.Antialiasing | QPainter.SmoothPixmapTransform)
    drawing.render(p, QRectF(0, 0, width, height))
    p.end()
    return img


def png_bytes(img):
    data = QByteArray()
    buf = QBuffer(data)
    buf.open(QIODevice.WriteOnly)
    img.save(buf, "PNG")
    return bytes(data)


def bmp_bytes(img):
    """ICO bitmap entry: a BITMAPINFOHEADER (height doubled), bottom-up BGRA pixels, then a 1-bit AND mask (all zero:
    the alpha channel does the transparency)."""
    w, h = img.width(), img.height()
    img = img.convertToFormat(QImage.Format_ARGB32)
    pixels = bytearray()
    for y in range(h - 1, -1, -1):
        for x in range(w):
            c = img.pixelColor(x, y)
            pixels += bytes((c.blue(), c.green(), c.red(), c.alpha()))
    mask_row = ((w + 31) // 32) * 4
    header = struct.pack("<IiiHHIIiiII", 40, w, h * 2, 1, 32, 0, len(pixels), 0, 0, 0, 0)
    return header + bytes(pixels) + bytes(mask_row * h)


def write_ico(path, images):
    """Sizes up to 64 px as classic bitmaps (the safest for old tools); 128 and 256 px as PNG (what Windows itself does)."""
    entries = [(size, png_bytes(img) if size >= 128 else bmp_bytes(img)) for size, img in images.items()]
    out = bytearray(struct.pack("<HHH", 0, 1, len(entries)))
    offset = 6 + 16 * len(entries)
    for size, data in entries:
        out += struct.pack("<BBBBHHII", size % 256, size % 256, 0, 0, 1, 32, len(data), offset)   # 0 means 256
        offset += len(data)
    for _, data in entries:
        out += data
    Path(path).write_bytes(bytes(out))


if __name__ == "__main__":
    app = QGuiApplication(sys.argv)
    images = {size: render(DOCS / "icon.svg", size, size) for size in SIZES}
    write_ico(ICO, images)
    LOGO_DIR.mkdir(exist_ok=True)
    for size, img in images.items():
        img.save(str(LOGO_DIR / f"icon_{size}.png"))
    render(DOCS / "wordmark.svg", WORDMARK_HEIGHT).save(str(LOGO_DIR / "wordmark.png"))
    render(DOCS / "wordmark-dark.svg", WORDMARK_HEIGHT).save(str(LOGO_DIR / "wordmark_dark.png"))
    print(f"wrote {ICO.name} ({', '.join(map(str, SIZES))} px) and app/logo/*.png")
