"""Makes the annotated pictures of the guide (docs/guide/images/*.png) from the real program, numbered circles included:

    python scripts/make_guide_images.py            every picture
    python scripts/make_guide_images.py welcome    only these

Like make_screenshots.py (real fonts, windows open briefly, a temporary data folder). Each picture is a list of
(number, widget-or-rect, where the number sits); neighbouring numbers get different colours.
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
import make_screenshots as S  # noqa: E402  (sets up the app and the temporary data folder)

from PySide6.QtCore import QRectF, Qt, QTimer  # noqa: E402
from PySide6.QtGui import QBrush, QColor, QFont, QPainter, QPen, QPixmap  # noqa: E402
from PySide6.QtWidgets import QApplication, QToolBar, QWidget  # noqa: E402

OUT = S.ROOT / "docs" / "guide" / "images"
COLOURS = ["#e0245e", "#1d6fe0", "#16a34a", "#ea580c", "#8b5cf6", "#0891b2", "#374151"]   # one after the other: neighbours differ
RADIUS = 15


def rect_of(target, top):
    """(x, y, w, h) of a widget in the window `top`, or the tuple itself."""
    if isinstance(target, QWidget):
        p = target.mapTo(top, target.rect().topLeft())
        return p.x(), p.y(), target.width(), target.height()
    return target


def annotate(top, name, marks, raw=None, pad=0, crop=None, zoom=1, radius=RADIUS, ring=2):
    """Grab `top`, draw each mark's ring and numbered disc, save docs/guide/images/<name>.png (and <raw>.png without them)."""
    image = top.grab()
    if raw:
        image.save(str(OUT / f"{raw}.png"))
    if pad:   # a margin all round, so a number can sit outside the edge of a dialog
        canvas = QPixmap(image.width() + 2 * pad, image.height() + 2 * pad)
        canvas.fill(top.palette().window().color())
        q = QPainter(canvas)
        q.drawPixmap(pad, pad, image)
        q.end()
        image = canvas
    if crop:   # a part of the picture, enlarged: the marks below are given in the picture's own coordinates
        image = image.copy(*crop).scaled(int(crop[2] * zoom), int(crop[3] * zoom), Qt.KeepAspectRatio, Qt.SmoothTransformation)
    p = QPainter(image)
    p.setRenderHint(QPainter.Antialiasing)
    p.translate(pad, pad)
    font = QFont("Segoe UI", 12 + (radius - RADIUS) // 2)
    font.setBold(True)
    p.setFont(font)
    for n, target, anchor in marks:
        x, y, w, h = rect_of(target, top)
        if crop:
            x, y, w, h = (x - crop[0]) * zoom, (y - crop[1]) * zoom, w * zoom, h * zoom
            if isinstance(anchor, tuple):
                anchor = ((anchor[0] - crop[0]) * zoom, (anchor[1] - crop[1]) * zoom)
        colour = QColor(COLOURS[(n - 1) % len(COLOURS)])
        p.setPen(QPen(colour, 3 + (radius - RADIUS) // 4))
        p.setBrush(Qt.NoBrush)
        p.drawRoundedRect(QRectF(x - ring, y - ring, w + 2 * ring, h + 2 * ring), 8, 8)
        cx, cy = anchor if isinstance(anchor, tuple) else {"tl": (x, y), "tr": (x + w, y), "bl": (x, y + h), "br": (x + w, y + h),
                                                           "l": (x, y + h / 2), "r": (x + w, y + h / 2),
                                                           "t": (x + w / 2, y - 4), "b": (x + w / 2, y + h + 4),   # outside the ring
                                                           "L": (x - 22, y + h / 2), "R": (x + w + 22, y + h / 2),
                                                           "C": (top.width() + 20, y + h / 2)}[anchor]   # C: one column of numbers beside the picture
        p.setPen(QPen(QColor("white"), 2))
        p.setBrush(QBrush(colour))
        p.drawEllipse(QRectF(cx - radius, cy - radius, 2 * radius, 2 * radius))
        p.setPen(QColor("white"))
        p.drawText(QRectF(cx - radius, cy - radius, 2 * radius, 2 * radius), Qt.AlignCenter, str(n))
    p.end()
    path = OUT / f"{name}.png"
    image.save(str(path))
    print(path.relative_to(S.ROOT))


def grab_modal(open_dialog, take):
    """Open a modal dialog with `open_dialog()`, call `take(dialog)` once it is shown, then close it."""
    def later():
        dialog = QApplication.activeModalWidget()
        take(dialog)
        dialog.reject()
    QTimer.singleShot(1200, later)
    open_dialog()


# ------------------------------------------------------------------------------------------------------ chapter 1

def main_window():
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    S.settle(1.0)
    annotate(win.window(), "main_window_annotated", [
        (1, (0, 0, 650, 33), (690, 16)),            # menu bar
        (2, (2, 35, 126, 32), (160, 51)),           # lock, circular
        (3, (838, 35, 556, 32), (815, 51)),         # search
        (4, (1394, 35, 205, 32), (1500, 16)),       # From / To
        (5, (0, 69, 203, 24), (232, 81)),           # view tabs
        (6, (883, 69, 167, 24), (862, 81)),         # genetic code
        (7, (1053, 69, 252, 24), (1235, 108)),      # background genome
        (8, (1314, 69, 150, 24), (1390, 108)),      # filters, history
        (9, (1467, 69, 131, 24), (1500, 108)),      # display switches
        (10, (0, 94, 1117, 26), (600, 107)),        # pane header
        (11, (2, 124, 1112, 792), (1100, 400)),     # sequence view
        (12, (1124, 124, 474, 378), (1160, 150)),   # map
        (13, (1124, 537, 474, 380), (1550, 870)),   # features table
        (14, (0, 919, 1600, 21), (700, 924)),       # status bar
    ], raw="main_window")
    win.window().close()

# ------------------------------------------------------------------------------------------------------ chapter 2

def with_recent_files():
    from sourcefiles import add_recent
    for name in ("pBAD30_eilR.gb", "pFG051_Chlor.gb", "vibrio_cholerae_N16961.gb"):
        add_recent(str(S.DEMO / name))


def empty_window():
    win = S.M.new_window()
    win.window().resize(900, 560)
    S.settle()
    annotate(win.window(), "empty_window", [
        (1, (0, 0, 650, 33), (690, 16)),                       # menus
        (2, (0, 35, 900, 32), (450, 100)),                     # the toolbar, greyed
        (3, (340, 293, 220, 24), (450, 345)),                  # the hint
        (4, (0, 540, 600, 20), (640, 545)),                    # the tip
    ], raw="empty_window_raw", pad=0)
    win.window().close()


def welcome():
    import sponsors
    from PySide6.QtWidgets import QLabel
    with_recent_files()
    win = S.M.new_window()
    dialog = sponsors.SponsorsDialog(win)
    dialog.show()
    S.settle(1.0)
    links = next(w for w in dialog.findChildren(QLabel) if "User Guide" in w.text())
    q = dialog.quick
    annotate(dialog, "welcome_annotated", [
        (1, dialog.news, "tr"), (2, dialog.recent, "tr"),
        (3, q["choose_file"], "t"), (4, q["new_file"], "t"), (5, q["import_ncbi"], "t"), (6, q["demo"], "t"),
        (7, dialog.update_button, "R"), (8, dialog.tip, "tr"), (9, links, "R"),
    ], raw="welcome", pad=0)
    dialog.close()
    win.window().close()


def new_sequence():
    from PySide6.QtWidgets import QLineEdit, QPlainTextEdit, QCheckBox
    win = S.M.new_window()
    def take(d):
        d.resize(520, d.sizeHint().height())
        S.settle(0.4)
        annotate(d, "new_sequence_annotated", [
            (1, d.findChild(QLineEdit), "C"), (2, d.findChild(QPlainTextEdit), "C"),
            (3, d.findChild(QCheckBox), "C"),
        ], raw="new_sequence", pad=44, ring=1)
    grab_modal(win.new_file, take)
    win.window().close()


def ncbi_dialog():
    win = S.M.new_window()
    import ncbi_dialog
    d = ncbi_dialog.NcbiDialog(win)
    d.show()
    S.settle(0.8)
    annotate(d, "ncbi_annotated", [
        (1, d.database, "C"), (2, d.query, "C"),
        (3, d.save_button, "C"), (4, d.key, "C"),
    ], raw="ncbi", pad=44, ring=1)
    d.close()
    win.window().close()


# ------------------------------------------------------------------------------------------------------ chapter 3

def toolbar_widget(win, action):
    return next(w for t in win.findChildren(QToolBar) if (w := t.widgetForAction(action)) is not None)


def editing():
    """A few edits made, a stretch selected, the History panel open."""
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    ed = win.editor
    ed.set_cursor(300)
    ed.type_bases("GATC")
    ed.select(1000, 1006)
    ed.backspace()
    ed.select(2000, 2012)
    ed.paste("ATGCATGCATGC")
    ed.select(2500, 2560)
    win.history_dock.show()
    S.settle(1.0)
    top = win.window()
    ed.select(2500, 2560)
    ed.reveal.emit(2500)
    S.settle(0.8)
    sb = win.statusBar()
    annotate(top, "editing_annotated", [
        (1, toolbar_widget(win, win.lock_action), "b"),
        (2, win.range_box, "b"),
        (3, win.sequence_view, (60, 330)),
        (4, (1250, sb.y() + 0, 350, sb.height()), (1200, 905)),
        (5, win.history_dock.widget().list, "tl"),
        (6, win.history_dock.widget().button, "tl"),
    ], raw="editing")
    ed.doc.modified = False
    win.window().close()


# ------------------------------------------------------------------------------------------------------ chapter 5

def feature_dialog():
    import feature_dialog as fd
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    ed = win.editor
    ed.select(2500, 2560)
    def take(d):
        d.name.setText("my_tag")
        d.qualifiers.setPlainText("note=my note\ngene=lacZ")
        d.resize(520, d.sizeHint().height())
        S.settle(0.4)
        annotate(d, "feature_dialog_annotated", [
            (1, d.name, "C"), (2, d.kind, "C"), (3, d.location, "C"), (4, d.direction, "C"),
            (5, d.color_button, "C"), (6, d.qualifiers, "C"),
        ], raw="feature_dialog", pad=44, ring=1)
    grab_modal(lambda: fd.edit_feature(win, ed), take)
    ed.doc.modified = False
    win.window().close()


def features_panels():
    """The Features table and the Display (Filters) panel side by side."""
    from PySide6.QtWidgets import QToolButton
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    win.display_dock.show()
    S.settle(1.0)
    top = win.window()
    panel = win.display_dock.widget()
    filters = next(w for w in win.findChildren(QToolButton) if w.text() == "Filters")
    annotate(top, "features_annotated", [(1, filters, "t"), (2, panel, "tl")], raw="features")
    win.window().close()


def detect_dialog():
    from PySide6.QtWidgets import QPushButton
    from annotation import DetectDialog
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    ed = win.editor
    d = DetectDialog(win, ed)
    d.resize(1300, 560)   # the size it had as a window; it is a pane in the app
    d.show()
    S.settle(3.0)
    buttons = {b.text(): b for b in d.findChildren(QPushButton)}
    annotate(d, "detect_annotated", [
        (1, d.view, "tr"), (2, d.table, "tl"), (3, d.info, "tl"),
        (4, buttons["Sources"], "t"), (5, buttons["Add Ticked Features"], "t"),   # its settings are behind the pane's cog
    ], raw="detect", pad=24)
    d.close()
    win.window().close()


# ------------------------------------------------------------------------------------------------------ chapter 6

def primer_dialog():
    from primer_panel import PrimerDialog
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    ed = win.editor
    ed.select(2000, 2022)
    d = PrimerDialog(win, ed)
    d.show()
    S.settle(1.5)
    d.resize(560, d.sizeHint().height())
    S.settle(0.5)
    annotate(d, "primer_dialog_annotated", [
        (1, d.name, "C"), (2, d.sequence, "C"), (3, d.reverse, "C"), (4, d.note, "C"),
    ], raw="primer_dialog", pad=44, ring=1)
    d.close()
    win.window().close()


def inside(widget, top, rect):
    """`rect` (x, y, w, h in `widget`) in the coordinates of `top`."""
    p = widget.mapTo(top, rect.topLeft())
    return p.x(), p.y(), rect.width(), rect.height()


def features_view():
    """The Features view as a pane of its own (every column shown)."""
    from feature_table import FeatureTable
    win = S.window(S.DEMO / "pBAD30_eilR.gb", tool="Features")
    S.settle(1.0)
    top = win.window()
    table = win.findChild(FeatureTable)
    annotate(top, "features_view_annotated", [
        (1, table.filter, (1450, 134)), (2, (0, 152, 560, 28), (610, 167)),
        (3, (0, 182, 502, 238), (250, 450)), (4, (503, 182, 56, 238), (531, 450)),
    ], raw="features_view")
    win.window().close()


def primers_view():
    """The Primers view as a pane of its own: a primer opened to show its binding sites."""
    from primer_panel import PrimerPanel
    win = S.window(S.DEMO / "pBAD30_eilR.gb", tool="Primers")
    S.settle(1.0)
    top = win.window()
    panel = win.findChild(PrimerPanel)
    tree = panel.tree
    first = tree.topLevelItem(0)
    tree.expandAll()
    S.settle(0.8)
    row = inside(tree.viewport(), top, tree.visualItemRect(first))
    wide = 632
    marks = [(1, (0, 158, wide, 26), (wide + 40, 165)), (2, (row[0], row[1], wide, row[3]), (wide + 90, row[1] + 22)),
             (3, (0, 186, 30, 130), (15, 345)), (4, (1255, 125, 340, 24), (1225, 137))]
    if first.childCount():
        child = inside(tree.viewport(), top, tree.visualItemRect(first.child(0)))
        marks.insert(2, (5, (child[0], child[1], wide, child[3]), (wide + 40, child[1] + 9)))
    annotate(top, "primers_view_annotated", marks, raw="primers_view", ring=1)
    win.window().close()


def database_tab(key, name, marks_for):
    import db_tabs
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    win.window().resize(1600, 400)
    db_tabs.open_tab(win, key)
    S.settle(1.5)
    top = win.window()
    tab = win.findChild(db_tabs.DatabaseTab)
    annotate(top, name + "_annotated", marks_for(tab), raw=name)
    win.window().close()


def features_database():
    database_tab("features", "features_db", lambda tab: [
        (1, tab.table, (900, 430)), (2, tab.preview, (1100, 300)), (3, (1325, 98, 270, 30), (1300, 113))])


def pcr_tab():
    from pcr import PcrPage
    win = S.window(S.DEMO / "pBAD30_eilR.gb", tool="PCR")
    page = win.findChild(PcrPage)
    page.editor.select(1500, 1900)
    S.settle(0.8)
    page.design()
    S.settle(2.5)
    top = win.window()
    both = (page.fwd.mapTo(top, page.fwd.rect().topLeft()).x(), page.fwd.mapTo(top, page.fwd.rect().topLeft()).y(),
            page.fwd.width(), page.rev.mapTo(top, page.rev.rect().bottomLeft()).y() - page.fwd.mapTo(top, page.fwd.rect().topLeft()).y())
    settings = (538, page.tm.mapTo(top, page.tm.rect().topLeft()).y() - 3, 525,
                page.design_button.mapTo(top, page.design_button.rect().bottomLeft()).y() - page.tm.mapTo(top, page.tm.rect().topLeft()).y() + 6)
    annotate(top, "pcr_annotated", [
        (1, page.left_view, (25, 900)), (2, both, (900, 134)), (3, settings, (1040, 247)),
        (4, page.table, (560, 570)), (5, page.details, (1040, 874)),
        (6, union(top, page.info, page.open_button), (800, 930)),
    ], raw="pcr", pad=30)
    page.editor.doc.modified = False
    win.window().close()


def primer_database():
    import db_tabs
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    win.window().resize(1600, 330)
    db_tabs.open_tab(win, db_tabs.PRIMERS)
    S.settle(1.5)
    top = win.window()
    tab = win.findChild(db_tabs.DatabaseTab)
    annotate(top, "primer_db_annotated", [
        (1, tab.table, (600, 350)), (2, tab.preview, (1100, 250)), (3, (848, 98, 748, 30), (820, 113)),
    ], raw="primer_db")
    win.window().close()


# ------------------------------------------------------------------------------------------------------ chapter 7

def union(top, *widgets):
    """The rectangle (in `top`) round several widgets."""
    boxes = [inside(w, top, w.rect()) for w in widgets]
    x0, y0 = min(b[0] for b in boxes), min(b[1] for b in boxes)
    return x0, y0, max(b[0] + b[2] for b in boxes) - x0, max(b[1] + b[3] for b in boxes) - y0


def assembly_gibson():
    """The Assembly tab, Gibson: pBAD30 rebuilt from its backbone and its eilR insert."""
    import assembly as A
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    win.show_assembly()
    panel = win.assembly
    panel.method.setCurrentIndex(0)
    panel.count.setValue(2)
    doc = win.editor.doc
    for i, (start, end) in enumerate([(0, 5118), (5118, doc.length)]):
        panel._set_source(i, A.snapshot(doc), "pBAD30_eilR.gb", None)
        panel._use(i, start, end)
    panel.circular.setChecked(True)
    panel.add_homology()
    S.settle(1.5)
    top = win.window()
    strip = union(top, panel.method, panel.buttons["perform"])   # the settings row, Perform Assembly at its right end
    actions = union(top, panel.status, panel.report_button, panel.buttons["primers"])   # the bar under the map
    annotate(top, "assembly_annotated", [
        (1, strip, (-22, strip[1] + 13)), (2, panel.map_area, (-22, inside(panel.map_area, top, panel.map_area.rect())[1] + 79)),
        (3, panel.product_tile, "C"), (4, actions, "C"),
        (5, panel.seqstack, (-22, inside(panel.seqstack, top, panel.seqstack.rect())[1] + 240)),
    ], raw="assembly", pad=40)
    win.editor.doc.modified = False
    win.window().close()


def kld_page():
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    win.show_assembly()
    p = win.assembly
    names = [p.method.itemText(k) for k in range(p.method.count())]
    p.method.setCurrentIndex(names.index("KLD"))
    ed = win.editor
    ed.set_cursor(1000)
    ed.type_bases("GATCGATC")
    S.settle(2.0)
    top = win.window()
    k = p.kld_page
    annotate(top, "kld_annotated", [
        (1, k.left, (-22, 340)), (2, union(top, k.changes), (900, 181)), (3, k.info, (900, 640)), (4, k.right, "C"),
        (5, union(top, p.method, k.tm, k.group, k.warn), (-22, inside(k.tm, top, k.tm.rect())[1] + 13)),
        (6, union(top, k.save), (1355, 897)),
    ], raw="kld", pad=40)
    ed.doc.modified = False
    win.window().close()


def digest_view():
    from tools import DigestDialog
    win = S.window(S.DEMO / "pBAD30_eilR.gb", tool="Digest")
    S.settle(1.0)
    top = win.window()
    page = win.findChild(DigestDialog)
    singles = [n for n, c in page.cuts.items() if len({t for t, _ in c}) == 1][:2]
    for n in singles:
        page._ticked(n, True)
    page.show_list()
    S.settle(1.2)
    annotate(top, "digest_annotated", [
        (1, union(top, page.filter, page.criteria), (-22, 200)), (2, page.enzymes, (-22, 500)),
        (3, page.table, (990, 300)), (4, page.gel, "C"), (5, page.tabs, (1100, 143)),
    ], raw="digest", pad=40)
    win.window().close()


def restriction_criteria():
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    win.display_dock.show()
    panel = win.display_dock.widget()
    S.settle(0.6)
    win.editor.set_display(enzymes=True)
    panel.expander.setChecked(True)
    S.settle(1.2)
    dock = win.display_dock
    annotate(dock, "restriction_annotated", [
        (1, panel.enzymes if isinstance(panel.enzymes, QWidget) else dock, "C"),
        (2, panel.criteria_box, "C"),
    ], raw="restriction", pad=40)
    win.window().close()


def synthesis_tab():
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    win.editor.select(500, 1300)
    win.show_synthesis(win.editor.selected_sequence())
    S.settle(2.0)
    top = win.window()
    panel = win.findChild(__import__("synthesis_panel").SynthesisPanel)
    annotate(top, "synthesis_annotated", [
        (1, panel.view, (-22, 300)), (2, union(top, panel.paste_button, panel.selection_button, panel.whole_button, panel.clear_button), "C"),
        (3, panel.salis, "C"), (4, panel.idt, "C"),
    ], raw="synthesis", pad=40)
    win.window().close()


# ------------------------------------------------------------------------------------------------------ chapter 8

def spacer_finder():
    from PySide6.QtWidgets import QPushButton
    from cas9 import Cas9Dialog
    win = S.window(S.DEMO / "pBAD30_eilR.gb", tool="Spacer Finder")
    win.editor.select(5100, 5700)
    S.settle(1.0)
    page = win.findChild(Cas9Dialog)
    buttons = {b.text(): b for b in page.findChildren(QPushButton)}
    buttons["Find Guides"].click()
    S.settle(1.5)
    buttons["Check Specificity"].click()
    S.settle(2.5)
    top = win.window()
    row = union(top, page.nuclease, page.region, page.max_mm, buttons["Find Guides"])
    annotate(top, "spacer_annotated", [
        (1, row, (-22, row[1] + 13)), (2, page.genome_label, (-22, inside(page.genome_label, top, page.genome_label.rect())[1] + 10)),
        (3, page.table, (-22, 420)), (4, union(top, buttons["Check Specificity"], buttons["Add Selected as Feature"]), "C"),
        (5, page.status, "C"),
    ], raw="spacer", pad=40)
    win.editor.doc.modified = False
    win.window().close()


# ------------------------------------------------------------------------------------------------------ the tutorial (chapter 0)

def tutorial_open():
    """Step 1: the plasmid of the tutorial in the default layout."""
    win = S.window(S.DEMO / "tutorial_plasmid.gb")
    S.settle(1.5)
    annotate(win.window(), "tutorial_open", [
        (1, (0, 0, 650, 33), (690, 16)),               # menu bar: Help > Tutorial, File > Open
        (2, (0, 69, 203, 24), (232, 81)),              # view tabs
        (3, (2, 124, 1112, 792), (-22, 300)),          # Sequence pane
        (4, (1124, 124, 474, 378), (1160, 150)),       # Map pane
        (5, (1124, 512, 474, 404), "C"),               # Features pane
        (6, (1126, 512, 176, 24), (1420, 524)),        # its view picker
        (7, (70, 35, 60, 32), (160, 51)),              # Circular
        (8, (2, 35, 66, 32), (-22, 51)),               # DNA lock
        (9, (1445, 921, 155, 18), (1522, 958)),        # length in the status bar
    ], pad=40, ring=1)
    win.window().close()


def tutorial_detect():
    """Step 2: Detect Features on the tutorial plasmid, in a pane of its own."""
    win = S.window(S.DEMO / "tutorial_plasmid.gb", tool="Detect Features")
    S.settle(4.0)
    annotate(win.window(), "tutorial_detect", [
        (1, (4, 96, 176, 24), (-22, 108)),             # view picker
        (2, (799, 886, 408, 24), (1230, 898)),         # "7 features found, 5 not annotated"
        (3, (806, 303, 784, 20), (1225, 313)),         # araBAD promoter
        (4, (806, 279, 784, 20), (1195, 289)),         # Pc promoter
        (5, (808, 158, 22, 168), (819, 345)),          # the tick boxes
        (6, (1463, 885, 128, 26), (1527, 862)),             # Add Ticked Features
    ], pad=40, ring=1)
    win.window().close()


def tutorial_reads():
    """Step 3: the reads of the clone in the Alignment view, round the stretch nothing covers."""
    from genome_view import GenomeView
    win = S.window(S.DEMO / "tutorial_plasmid.gb", tool="Alignment")
    win.load_track(str(S.DEMO / "tutorial_reads.bam"), quiet=True)
    S.settle(3.0)
    gv = win.findChild(GenomeView)
    gv.vstart, gv.vend = 4000.0, 5000.0
    gv.refresh()
    S.settle(2.5)
    top, canvas = win.window(), gv.canvas
    origin = canvas.mapTo(top, canvas.rect().topLeft())
    read = {info.split()[0]: rect for rect, (kind, *rest, info) in canvas.hits if kind == "read"}   # a read's box, by name
    box = lambda name: tuple(int(v) for v in (origin.x() + read[name].x(), origin.y() + read[name].y(), read[name].width(), read[name].height()))
    stripe = lambda pos: (int(canvas.x(pos)) + origin.x() - 4, 362, 8, 145)   # a column of the reads, over base `pos`
    clipped, faded, outlined = box("tutorial_04260"), box("tutorial_04350"), box("tutorial_04230")
    marks = [
        (1, (4, 96, 176, 24), (-22, 108)),             # view picker
        (2, (167, 5, 62, 24), (198, -22)),             # Import menu
        (3, (45, 128, 1112, 24), (-22, 140)),          # locus box
        (4, (357, 286, 1236, 33), "C"),                # coverage
        (5, (353, 362, 1240, 145), "C"),               # reads, sequencing errors
        (6, (515, 323, 40, 18), (580, 336)),           # A>G
        (7, (1352, 323, 82, 18), (1470, 336)),         # -28 bp
        (8, (357, 223, 1236, 18), "C"),                # Features row
        (9, clipped, (clipped[0] + 6, 540)),           # a clipped end
        (10, stripe(4419), (stripe(4419)[0] + 4, 540)),   # a base that a few reads have
        (11, stripe(4570), (stripe(4570)[0] + 4, 540)),   # a short insertion
        (12, faded, (faded[0] + 6, 540)),              # mapping quality 0
        (13, outlined, (outlined[0] + 6, 540)),        # mate unmapped
        (14, rect_of(gv.legend, top), (rect_of(gv.legend, top)[0] + 11, 168)),   # the "?" of the legend
    ]
    annotate(top, "tutorial_reads", marks, pad=40, ring=1)
    win.editor.doc.modified = False
    win.window().close()


def tutorial_gibson():
    """Step 5: the clone and the promoter joined by Gibson, two junctions, four oligos."""
    import assembly as A
    from dnatelier_core import Document
    win = S.window(S.DEMO / "tutorial_clone.gb")
    win.show_assembly()
    panel = win.assembly
    panel.method.setCurrentIndex(0)
    panel.count.setValue(2)
    clone, plasmid = win.editor.doc, Document(str(S.DEMO / "tutorial_plasmid.gb"))
    panel._set_source(0, A.snapshot(clone), "my_clone.gb", None)
    panel._use(0, 4808, 4808 + clone.length)   # the clone written from the cut (the origin set there): it passes the origin
    panel._set_source(1, A.snapshot(plasmid), "design.gb", None)
    panel._use(1, 4808, 4836)                  # the araBAD promoter
    panel.circular.setChecked(True)
    panel.add_homology()
    S.settle(1.5)
    annotate(win.window(), "tutorial_gibson", [
        (1, (202, 119, 76, 28), (240, 162)),           # Fragments
        (2, (40, 198, 128, 82), (30, 196)),                  # fragment 1: the clone
        (3, (264, 198, 128, 82), (250, 190)),                 # fragment 2: the promoter
        (4, (6, 386, 1330, 526), (-22, 640)),          # the sequence of the source
        (5, (1476, 889, 117, 24), (1534, 868)),             # Use as Fragment 2
        (6, (1233, 317, 90, 24), (1278, 296)),               # Design Primers
        (7, (170, 212, 92, 60), (216, 292)),           # junction 1
        (8, (398, 212, 94, 60), (445, 292)),           # junction 2
        (9, (5, 321, 600, 16), (630, 329)),            # the product line
        (10, (5, 348, 500, 16), (530, 356)),           # the warning
        (11, (1447, 317, 146, 24), (1520, 296)),               # Save Primers to Database
        (12, (1143, 317, 80, 24), (1183, 296)),                # Full Report
        (13, (1475, 119, 118, 26), "L"),               # Perform Assembly
    ], pad=40, ring=1)
    win.editor.doc.modified = False
    win.window().close()


# ------------------------------------------------------------------------------------------------------ chapter 9

def map_view():
    """The Map view of the demo plasmid as a pane of its own: the circle, its features and their names."""
    win = S.window(S.DEMO / "pBAD30_eilR.gb", tool="Map")
    S.settle(1.5)
    win.window().grab().save(str(OUT / "map_view.png"))
    win.window().close()


def alignment_view():
    """The Alignment view with a BAM loaded: coverage, variants and reads, the Tracks panel at the left."""
    from genome_view import GenomeView
    win = S.window(S.DEMO / "pBAD30_eilR.gb", tool="Alignment")
    win.load_track(str(S.DEMO / "pBAD30_eilR_clone_reads.bam"), quiet=True)
    S.settle(3.0)
    gv = win.findChild(GenomeView)
    gv.vstart, gv.vend = 2000.0, 3200.0
    gv.refresh()
    S.settle(2.5)
    top = win.window()
    c = gv.canvas
    base = c.mapTo(top, c.rect().topLeft())
    rows = {n: (t, h) for n, t, h in c.rows}

    def row(name, h=None, grow=0):
        t, hh = rows[name]
        return (base.x(), base.y() + t, c.width(), h or hh)
    bam = "pBAD30_eilR_clone_reads.bam"
    bar = rect_of(gv.status, top)
    builtin = (base.x(), base.y() + rows["Bases"][0], c.width(), rows["Primers"][0] + 16 - rows["Bases"][0])
    annotate(top, "alignment_view_annotated", [
        (1, (0, 123, top.width(), 32), "C"),
        (2, rect_of(gv.tracks_panel, top), (-22, 330)),
        (3, (base.x(), base.y(), c.width(), 43), "C"),
        (4, builtin, "C"),
        (5, row(bam), "C"),
        (6, row(bam + " variants"), "C"),
        (7, row(bam + " reads"), "C"),
        (8, bar, "C"),
    ], raw="alignment_view", pad=40, ring=1)
    win.editor.doc.modified = False
    win.window().close()


def local_align():
    """Local Align after a query made of two pieces of the plasmid, the second one inverted."""
    from editor import reverse_complement
    from local_align import LocalAlignDialog
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    ed = win.editor
    query = ed.doc.sequence(1000, 1400) + reverse_complement(ed.doc.sequence(3000, 3300))
    d = LocalAlignDialog(win, ed)
    d.query.setPlainText(query)
    d.show()
    S.settle(1.0)
    d.align_button.click()
    S.settle(2.5)
    d.resize(900, 560)
    S.settle(0.8)
    tabs = d.tabs.tabBar()
    annotate(d, "local_align_annotated", [
        (1, d.query, (-22, 80)),
        (2, rect_of(d.search_group, d), (-22, 200)),
        (3, inside(tabs, d, tabs.rect()), (-22, 270)),
        (4, inside(d.table, d, d.table.rect()), "C"),
        (5, d.status, "C"),
    ], raw="local_align", pad=44, ring=1)
    ed.doc.modified = False
    d.close()
    win.window().close()


# ------------------------------------------------------------------------------------------------------ chapter 10

def _cds_index(ed, label):
    return next(i for i, f in enumerate(ed.doc.features()) if f.kind == "CDS" and label in str(f.label))


def protein_view():
    """The Protein view of the Ampicillin CDS, with a few residues selected."""
    from protein import ProteinView
    win = S.window(S.DEMO / "pBAD30_eilR.gb", tool="Protein")
    ed = win.editor
    ed.select_feature(_cds_index(ed, "Ampi"))
    S.settle(1.5)
    pv = win.findChild(ProteinView)
    top = win.window()
    r = lambda w: rect_of(w, top)
    annotate(top, "protein_view_annotated", [
        (1, r(pv.title), (-22, r(pv.title)[1] + 13)), (2, union(top, pv.fold, pv.frame), "C"),
        (3, r(pv.text), (-22, r(pv.text)[1] + 100)), (4, r(pv.tracks), (1620, r(pv.tracks)[1] + 400)), (5, r(pv.props), "C"),
    ], raw="protein_view", pad=44, ring=1)
    ed.doc.modified = False
    win.window().close()


def orfs_view():
    """The Detect ORFs view of the demo plasmid."""
    from tools import OrfDialog
    win = S.window(S.DEMO / "pBAD30_eilR.gb", tool="Detect ORFs")
    S.settle(2.5)
    d = win.findChild(OrfDialog)
    top = win.window()
    d.table.selectRow(0)
    S.settle(0.5)
    r = lambda w: rect_of(w, top)
    annotate(top, "orfs_annotated", [
        (1, r(d.min_aa), (-22, r(d.min_aa)[1] + 12)), (2, r(d.table), "C"), (3, r(d.add_button), "C"),
        (4, r(d.motif), "C"),
    ], raw="orfs", pad=44, ring=1)
    win.editor.doc.modified = False
    win.window().close()


def recode_dialog():
    """Recode CDS, with the CDS before and after in the side panel."""
    import codon_usage
    from codon_tools import RecodeDialog
    codon_usage.save_user(codon_usage.read_csv(str(S.DEMO / "codon_usage_ecoli.csv")))
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    ed = win.editor
    ed.select_feature(_cds_index(ed, "eilR"))
    d = RecodeDialog(win, ed)
    d.show()
    S.settle(1.0)
    S.settle(1.0)   # the side panel redraws itself after a moment
    S.settle(1.5)
    r = lambda w: rect_of(w, d)
    annotate(d, "recode_annotated", [
        (1, (126, 33, 529, 58), "C"), (2, r(d.enzymes), "C"), (3, (126, 214, 529, 87), "C"),
        (4, r(d.view), "C"), (5, r(d.report), "C"), (6, r(d.apply_button), (-22, r(d.apply_button)[1] + 13)),
    ], raw="recode", pad=44, ring=1)
    ed.doc.modified = False
    d.close()
    win.window().close()


# ------------------------------------------------------------------------------------------------------ chapter 11

def settings_dialog():
    """Tools > Settings on the Primers page (three boxes), the page tree at the left."""
    from PySide6.QtWidgets import QGroupBox, QPushButton
    from tool_settings import SettingsDialog
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    d = SettingsDialog(win, "Primers")
    d.resize(860, 1010)
    d.show()
    S.settle(1.2)
    r = lambda w: rect_of(w, d)
    page = d.tabs.currentWidget()
    boxes = [g for g in page.findChildren(QGroupBox)]
    restore = next(b for b in page.findChildren(QPushButton) if b.text() == "Restore Defaults")
    marks = [(1, r(d.tabs.tree), (-22, 300))]
    for n, g in enumerate(boxes, 2):
        marks.append((n, r(g), "C"))
    marks.append((len(boxes) + 2, r(restore), (-22, r(restore)[1] + 13)))
    annotate(d, "settings_annotated", marks, raw="settings", pad=44, ring=1)
    win.editor.doc.modified = False
    d.close()
    win.window().close()


# ------------------------------------------------------------------------------------------------------ chapter 4

def edited_bases():
    """The sequence view after an insertion (blue letters, underlined) and a deletion (a small ^ over the gap), not saved yet."""
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    ed, view = win.editor, win.sequence_view
    ed.set_cursor(1000)
    ed.type_bases("GATC")
    ed.select(1015, 1021)
    ed.backspace()
    ed.set_cursor(1000)
    ed.reveal.emit(1000)
    S.settle(1.0)
    bpl, off = view.bases_per_line(), view.viewport().mapTo(view, view.viewport().rect().topLeft())

    def where(pos, count):
        x = off.x() + view.left + (pos % bpl) * view.cw
        y = off.y() + view.offset(view._screen_row(pos)) - view.verticalScrollBar().value()
        return x, y, count * view.cw, view.row_h
    ix, iy, iw, ih = where(1000, 4)
    dx, dy, dw, dh = where(1015, 0)
    crop = (int(ix - 100), int(iy - 75), 340, 125)   # the two edits, enlarged 3 times so the ^ can be seen
    annotate(view, "edited_bases_annotated", [
        (1, (ix - 3, iy - 10, iw + 6, 44), (ix + iw / 2, iy - 40)),
        (2, (dx - 16, iy - 16, 32, 22), (dx, iy - 46)),
    ], raw="edited_bases", crop=crop, zoom=3, radius=30)
    ed.doc.modified = False   # (closing would ask to save)
    win.window().close()


def searching():
    """A search with hits (the counter and highlights) and its options menu open beside it."""
    win = S.window(S.DEMO / "pBAD30_eilR.gb")
    bar = win.search_bar
    bar.box.setText("ATGAGT")
    bar.run(1)
    S.settle(1.0)
    top = win.window()
    sb = win.statusBar()
    annotate(top, "search_annotated", [
        (1, bar.box, "b"), (2, bar.options_button, (1322, 15)), (3, (bar.back.mapTo(top, bar.back.rect().topLeft()).x(), bar.back.mapTo(top, bar.back.rect().topLeft()).y(), 38, bar.back.height()), (1368, 15)),
        (4, win.sequence_view, (60, 330)), (5, (0, sb.y(), 560, sb.height()), (590, 905)),
    ], raw="search")
    bar.menu.popup(bar.options_button.mapToGlobal(bar.options_button.rect().bottomLeft()))
    S.settle(0.6)
    menu = bar.menu
    first, last = bar.scopes["sequence"], bar.scopes["file"]
    box = (first.mapTo(menu, first.rect().topLeft()).x(), first.mapTo(menu, first.rect().topLeft()).y(), first.width(),
           last.mapTo(menu, last.rect().bottomLeft()).y() - first.mapTo(menu, first.rect().topLeft()).y())
    annotate(menu, "search_options_annotated", [
        (1, bar.both, "L"), (2, bar.iupac, "L"), (3, bar.fuzzy_on, "L"), (4, bar.translations, "L"),
        (5, bar.details, "L"), (6, bar.enzymes, "L"), (7, bar.primers, "L"), (8, box, "L"),
    ], raw="search_options", pad=40)
    menu.hide()
    win.window().close()


PICTURES = {"main": main_window, "empty": empty_window, "welcome": welcome, "new": new_sequence, "ncbi": ncbi_dialog, "editing": editing, "search": searching, "edited": edited_bases, "featuredialog": feature_dialog, "features": features_panels, "detect": detect_dialog, "primerdialog": primer_dialog, "pcr": pcr_tab, "primerdb": primer_database, "featuresview": features_view, "primersview": primers_view, "featuresdb": features_database, "assembly": assembly_gibson, "kld": kld_page, "digest": digest_view, "restriction": restriction_criteria, "synthesis": synthesis_tab, "spacer": spacer_finder, "map": map_view, "tutorial_open": tutorial_open, "tutorial_detect": tutorial_detect, "tutorial_reads": tutorial_reads, "tutorial_gibson": tutorial_gibson, "alignview": alignment_view, "localalign": local_align, "protein": protein_view, "orfs": orfs_view, "recode": recode_dialog, "settings": settings_dialog}

if __name__ == "__main__":
    import theme
    theme.apply("light", remember=False)
    OUT.mkdir(parents=True, exist_ok=True)
    for name in sys.argv[1:] or PICTURES:
        PICTURES[name]()
