"""The Protein view: the amino acids of the selected CDS, or of the translation of the selected DNA, in groups of ten (as many a row as
the width allows, each row numbered, every group's end numbered above it), with
the protein's length, mass, isoelectric point and charge, and the features that lie inside the CDS.

Select a CDS (click it) or a stretch of DNA (a frame is chosen beside it) and the view follows. Select letters of the protein to select
their codons in the sequence. Under each line of letters, tracks (protein_tracks.py) show the residues of the selection in the sequence,
the domains (fetched with "Domains…" from UniProt and Pfam, or read from the file's features: domains.py), the secondary structure and
confidence of the 3D model, hydrophobicity, size, charge and property; the legend beside the letters
says what each colour and symbol means and switches the tracks on and off. A selection is bracketed as in the DNA view, its first and
last positions at the brackets. The identity bar under the title says what the protein already has: its mass and charge, its UniProt
entry (or Match to UniProt), the PDB entries the CDS links (a click shows one) and the structure shown. A structure got with "3D Structure…",
or found in the cache of structures got before (shown at once, nothing asked online), shows beside the letters (structure_view.py) for as long as that protein
is shown: the selection is highlighted on it too, and clicking a residue on it selects its codons. Under the letters, the Complex section
(complex_view.py) lists the structure's partner chains and ligands; selecting them there or in 3D makes a second, 3D-only selection that
this panel holds and never sends to the file (`extra`). While a CDS is shown, a selection inside it (a feature, a stretch) keeps it shown.

Mass: sum of the average residue masses + water. Isoelectric point and charge: Henderson-Hasselbalch with the pKa values of EMBOSS's
iep (Rice et al. 2000, see Help > Citations). Everything is computed up to the first stop codon; the numbers are estimates of the
free chain (no signal peptide cut, no modification).
"""
from html import escape

from PySide6.QtCore import QTimer, QUrl, Qt
from PySide6.QtGui import QDesktopServices, QPainter, QPalette, QTextCursor, QTextDocument
from PySide6.QtWidgets import (
    QComboBox, QHBoxLayout, QLabel, QListWidget, QListWidgetItem, QMenu, QMessageBox, QPushButton, QSizePolicy, QSplitter, QToolButton,
    QVBoxLayout, QWidget,
)

import blast
import button_style
import domains
import domains_ui
from editor import HIDDEN_KINDS, mono_font
from file_tabs import page_of
import genetic_code
from mutation import LETTER3
import structure
import theme
import tool_settings
import units
import uniprot_match
import uniprot_ui
from sequence_view import cds_codons, codons
from structure_dialog import StructureDialog
from protein_tracks import TrackLegend, TrackText
from structure_view import TOOL as VIEW3D, StructureView
from complex_view import ComplexSection
from uikit import show_running

PER_LINE, BLOCK, MARGIN = 50, 10, 8          # amino acids per line (to begin with: then as the width allows), per block, and the width of the number column
MAX_BASES = 300_000                          # a longer selection is not translated here
FRAMES = ["+1", "+2", "+3", "−1", "−2", "−3"]
TOOL = "Protein"
LETTERS = {"1": "One letter (Ala = A)", "3": "Three letters (Ala)"}   # saved value (the characters a residue takes) -> label
MOST_LINKS = 6                               # PDB chips in the identity bar (the rest: one "+N" chip that opens the 3D Structure window)
MATCH_TIP = ("Find the UniProt entry with exactly this sequence and store it on the CDS (db_xref). " + uniprot_match.NOTICE
             + " Find Similar Proteins… (in the menu) is another search: it sends the protein sequence itself (and a contact email address) "
               "to the BLAST service of EMBL-EBI.")
tool_settings.register(TOOL, [
    tool_settings.Param("letters", "Letters", "1", choices=LETTERS,
                        tip="How the Protein view writes each amino acid: one letter (A), or its three-letter name (Ala; Ter for a stop, Xaa for an unknown one). "
                            "Also the Letters box beside Frame in the view."),
])
RESIDUE_MASS = {   # average mass of an amino acid in a chain (Da), as on ExPASy
    "G": 57.0519, "A": 71.0788, "S": 87.0782, "P": 97.1167, "V": 99.1326, "T": 101.1051, "C": 103.1388, "L": 113.1594, "I": 113.1594,
    "N": 114.1038, "D": 115.0886, "Q": 128.1307, "K": 128.1741, "E": 129.1155, "M": 131.1926, "H": 137.1411, "F": 147.1766,
    "R": 156.1875, "Y": 163.1760, "W": 186.2132,
}
WATER = 18.0153
PKA_POSITIVE = {"K": 10.8, "R": 12.5, "H": 6.5}      # side chains
PKA_NEGATIVE = {"D": 3.9, "E": 4.1, "C": 8.5, "Y": 10.1}
PKA_N_TERM, PKA_C_TERM = 8.6, 3.6


def until_stop(protein):
    return protein.split("*")[0]


def mass(protein):
    """Average mass in Da of the chain `protein` (letters it does not know, such as X, are left out)."""
    return WATER + sum(RESIDUE_MASS.get(a, 0.0) for a in protein)


def charge(protein, ph):
    """Net charge of the free chain at `ph`."""
    pos = 1 / (1 + 10 ** (ph - PKA_N_TERM)) + sum(1 / (1 + 10 ** (ph - PKA_POSITIVE[a])) for a in protein if a in PKA_POSITIVE)
    neg = 1 / (1 + 10 ** (PKA_C_TERM - ph)) + sum(1 / (1 + 10 ** (PKA_NEGATIVE[a] - ph)) for a in protein if a in PKA_NEGATIVE)
    return pos - neg


def isoelectric_point(protein):
    """The pH where the net charge is zero (bisection: the charge falls as the pH rises)."""
    low, high = 0.0, 14.0
    for _ in range(40):
        mid = (low + high) / 2
        low, high = (mid, high) if charge(protein, mid) > 0 else (low, mid)
    return (low + high) / 2


def cell_width():
    """Characters an amino acid takes in the Protein view: 1 (A) or 3 (Ala), as chosen in Settings."""
    return int(tool_settings.value(TOOL, "letters"))


def index_at(offset, block_number, per_line=PER_LINE, cell=1):
    """The amino acid (0-based) at `offset` characters into the line `block_number` of the text (`per_line` amino acids a line, each
    `cell` characters wide). Any character of a name is its amino acid; the space after a block is the next block's first."""
    group, rest = divmod(max(0, offset - MARGIN), BLOCK * cell + 1)
    return block_number * per_line + min(group * BLOCK + rest // cell, per_line - 1)


def offset_of(i, per_line=PER_LINE, cell=1):
    """(line, characters into the line of the first character of) amino acid `i` in the text (`per_line` amino acids a line, each `cell` characters wide)."""
    line, col = divmod(i, per_line)
    return line, MARGIN + col * cell + col // BLOCK


def layout(protein, per_line=PER_LINE, cell=1):
    """The text: numbered lines of `per_line` amino acids in blocks of BLOCK, each written with `cell` characters (1: the letter; 3: its
    name, `Ter` for a stop, `Xaa` for one it has no name for)."""
    if cell == 3:
        protein = [LETTER3.get(a, "Xaa") for a in protein]
    lines = []
    for start in range(0, len(protein), per_line):
        chunk = protein[start:start + per_line]
        lines.append(f"{start + 1:>{MARGIN - 2}}  " + " ".join("".join(chunk[i:i + BLOCK]) for i in range(0, len(chunk), BLOCK)))
    return "\n".join(lines)


class TitleLabel(QLabel):
    """The view's title on one line beside the buttons: a title that wrapped onto two or three lines made the text under it jump
    as the selection changed. Too long for its room, it is written plain and cut short with "…", the whole title in its tooltip.
    text() is the whole title."""

    def __init__(self):
        super().__init__()
        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self.setMinimumWidth(0)

    def _document(self):
        doc = QTextDocument()
        doc.setDocumentMargin(0)
        doc.setDefaultFont(self.font())
        doc.setHtml(self.text())
        return doc

    def _cut(self):
        """The plain title when it does not fit, else None."""
        doc = self._document()
        return doc.toPlainText() if doc.idealWidth() > self.contentsRect().width() else None

    def setText(self, text):
        super().setText(text)
        self.setToolTip(self._cut() or "")

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self.setToolTip(self._cut() or "")

    def paintEvent(self, event):
        plain = self._cut()
        if plain is None:
            return super().paintEvent(event)
        p = QPainter(self)
        r = self.contentsRect()
        p.setPen(self.palette().color(QPalette.WindowText))
        p.drawText(r, Qt.AlignLeft | Qt.AlignVCenter, self.fontMetrics().elidedText(plain, Qt.ElideRight, r.width()))
        p.end()


class ProteinView(QWidget):
    def __init__(self, editor):
        super().__init__()
        self.editor, self.src, self.own, self.dialogs = editor, None, False, []
        self.structures = {}  # amino acids -> the Structure got for them this session (the few last ones)
        self.anchor = None    # the residue last clicked on the 3D view (Shift+click selects from it)
        self.protein = ""     # the amino acids in the text
        self.shown = None     # what the text shows (see _show)
        self.places = {}      # what was shown before -> the place the reader was in it (see _set_text)
        self.title = TitleLabel()
        self.frame = QComboBox()
        self.frame.addItems(FRAMES)
        self.frame.setToolTip("Reading frame of the selected DNA (a selected CDS has its own)")
        self.frame.currentIndexChanged.connect(lambda _: self.refresh(True))
        self.letters = QComboBox()
        for key, label in LETTERS.items():
            self.letters.addItem(label, key)
        self.letters.setCurrentIndex(self.letters.findData(tool_settings.value(TOOL, "letters")))
        self.letters.setToolTip("How each amino acid is written: one letter or three (also Settings > Protein)")
        self.letters.currentIndexChanged.connect(self._letters_chosen)
        self.text = TrackText(offset_of, index_at, self._relayout, PER_LINE, BLOCK, MARGIN, cell_width())
        self.text.setFont(mono_font(max(9, round(self.font().pointSizeF()))))   # (the system's fixed font is a thin Courier on Windows)
        self.text.selectionChanged.connect(self._text_selected)
        self.text.domain_clicked.connect(self._domain_clicked)
        self.props = QLabel(wordWrap=True, textInteractionFlags=Qt.TextSelectableByMouse)
        self.domain_note = QLabel("Domains fetched for this CDS are hidden: its protein has changed since. Press <b>Domains…</b> again.", wordWrap=True)
        self.domain_note.hide()   # (shown when they are out of date: see _update_tracks)
        self.features = QListWidget()
        self.features.setMaximumHeight(130)
        self.features.setToolTip("Features inside this CDS: click one to select it in the sequence")
        self.features.itemClicked.connect(lambda item: self.editor.select_feature(item.data(Qt.UserRole)))
        self.features.hide()   # shown when the CDS has features inside (see _features)
        self.fold = QPushButton("3D Structure…", clicked=self.show_structure, enabled=False,
                                toolTip="Look up or predict the 3D structure of this protein. The window says which service gets the sequence (only an accession for AlphaFold DB); "
                                        "nothing is sent until you press its button.")
        self.get_domains_button = QPushButton("Domains…", clicked=self.get_domains, enabled=False,
                                              toolTip=domains.TIP)
        self.add_domains = QPushButton("Add Domains as Features", clicked=self.write_domains, visible=False,
                                       toolTip="Write the fetched domains to the file as features (one undo step): they are drawn as domains again when the file is opened")
        # The identity bar: what the protein already has (its properties, its UniProt entry, the PDB entries it links, the structure shown)
        self.match = self._chip("Match to UniProt", MATCH_TIP, self._uniprot_clicked)   # (becomes the UniProt entry once matched)
        menu = QMenu(self.match)
        menu.setToolTipsVisible(True)
        self.open_uniprot = menu.addAction("Open in UniProt", self._open_uniprot)
        self.match_this = menu.addAction("This Protein", self.match_protein)
        menu.addAction("Every CDS of the File", self.match_file)
        self.match_similar = menu.addAction("Find Similar Proteins…", self.find_similar)
        self.match_similar.setToolTip("Search Swiss-Prot for proteins that resemble this one (BLAST at EMBL-EBI), for when there is no exact match, and store the one you pick "
                                      "on the CDS as an inference note. " + blast.NOTICE)
        self.match.setMenu(menu)
        self.links = QWidget()   # the PDB chips
        QHBoxLayout(self.links).setContentsMargins(0, 0, 0, 0)
        self.model_chip = self._chip("", "", self._model_clicked)
        self.identity = QWidget()
        row_ = QHBoxLayout(self.identity)
        row_.setContentsMargins(0, 0, 0, 0)
        row_.addWidget(self.props, 1)
        for w in (self.match, self.links, self.model_chip):
            row_.addWidget(w, 0, Qt.AlignTop)
        self.theme_changed()
        self.looked = set()   # (protein, accession) found in no cache: not read from the disk again at each refresh
        self.tracks = TrackLegend(self._update_tracks)
        letters = QWidget()   # the letters and, on their right, the buttons of the tracks
        row = QHBoxLayout(letters)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self.text, 1)
        row.addWidget(self.tracks)
        top = QHBoxLayout()
        top.addWidget(self.title, 1)
        top.addWidget(QLabel("Letters"))
        top.addWidget(self.letters)
        top.addWidget(QLabel("Frame"))
        top.addWidget(self.frame)
        top.addWidget(self.get_domains_button)
        top.addWidget(self.add_domains)
        top.addWidget(button_style.primary(self.fold))   # it runs the lookup: at the right end, as every Run button
        self.view3d = StructureView()
        self.view3d.picked.connect(self._picked)
        self.view3d.extra_picked.connect(self._extra_picked)
        self.view3d.cleared.connect(lambda: self._set_extra(set()))
        self.view3d.closed.connect(self._closed_3d)
        self.hidden_3d = set()   # the proteins whose 3D view the user hid with its ✕
        self.view3d.hide()
        self.extra = set()       # the 3D-only selection: indices in the model's residues (partner chains) and ligand keys
        self.site = None         # (first, last, {indices in the model}) of the binding site last selected (see select_site)
        self.complex = ComplexSection()
        self.complex.hide()
        self.complex.residues_picked.connect(lambda ks: self._set_extra(set(ks)))
        self.complex.cleared.connect(lambda: self._set_extra(set()))
        self.complex.ligand_picked.connect(self._extra_picked)
        self.complex.site_asked.connect(self.select_site)
        self.complex.centre_asked.connect(lambda key: self.view3d.canvas.centre_on(key))
        self.complex.shown_changed.connect(lambda key, shown: self.view3d.canvas.set_shown(key, shown))
        self.complex.water_changed.connect(lambda on: self.view3d.canvas.set_option("water", on))
        column = QWidget()   # the letters, and the Complex section under them
        under = QVBoxLayout(column)
        under.setContentsMargins(0, 0, 0, 0)
        under.addWidget(letters, 1)
        under.addWidget(self.complex)
        self.split = QSplitter(Qt.Vertical, childrenCollapsible=False)   # side by side in a wide pane: see resizeEvent
        self.split.addWidget(column)
        self.split.addWidget(self.view3d)
        self.split.setStretchFactor(1, 1)
        layout_ = QVBoxLayout(self)
        layout_.addLayout(top)
        layout_.addWidget(self.identity)
        layout_.addWidget(self.split, 1)
        layout_.addWidget(self.domain_note)
        layout_.addWidget(self.features)
        # Dragging a selection fires often: look again once it pauses.
        self.timer = QTimer(self, singleShot=True, interval=120, timeout=self.refresh)
        editor.selection_changed.connect(self._selection_changed)
        editor.display_changed.connect(self._update_tracks)   # (a fetch or a write of domains)
        tool_settings.notifier.changed.connect(self._setting_changed)   # a bound method, like _edited
        editor.changed.connect(self._edited)   # a bound method, not a lambda: Qt drops it when this pane is closed
        self.refresh(True)

    def _chip(self, text, tip, clicked):
        b = QToolButton(text=text, toolTip=tip, objectName="chip")
        b.clicked.connect(clicked)
        return b

    def theme_changed(self):
        """The chips' outline in the theme's colour (a style sheet does not follow a theme switch by itself: theme.refresh_views)."""
        self.identity.setStyleSheet(f"QToolButton#chip {{ border: 1px solid {theme.hex('pill_edge')}; border-radius: 9px; padding: 1px 8px; }}"
                                    "QToolButton#chip[popupMode=\"1\"] { padding-right: 18px; }"   # (the arrow inside the outline)
                                    "QToolButton#chip::menu-button { border: none; width: 16px; }")

    def resizeEvent(self, event):
        super().resizeEvent(event)
        wide = Qt.Horizontal if self.width() > 1.5 * self.height() else Qt.Vertical
        if wide != self.split.orientation():
            self.split.setOrientation(wide)
            if wide == Qt.Horizontal:   # the letters get a whole line (number, 50 amino acids, spaces), the 3D view the rest (as much with three letters: rows are shorter then)
                line = (self.text.fontMetrics().horizontalAdvance("0" * (MARGIN + PER_LINE + PER_LINE // BLOCK)) + 30
                        + self.tracks.width())
                self.split.setSizes([line, max(self.width() - line, 1)])

    # ---- what to show ---------------------------------------------------------------------------------------------------------------
    def _edited(self):
        self.refresh(True)

    def _setting_changed(self, tool):
        if tool == genetic_code.TOOL:   # another genetic code: translate again
            self.refresh(True)
        elif tool == domains.TOOL:   # a source of domains switched off or on
            self._update_tracks()
        elif tool == TOOL:   # the Settings page changed the letters (or this box did: then nothing is left to do but the layout)
            self.letters.blockSignals(True)
            self.letters.setCurrentIndex(self.letters.findData(tool_settings.value(TOOL, "letters")))
            self.letters.blockSignals(False)
            if cell_width() != self.text.cell:
                self._relayout()

    def _letters_chosen(self):
        key = self.letters.currentData()
        if key != tool_settings.value(TOOL, "letters"):
            tool_settings.set_value(TOOL, "letters", key)
            tool_settings.notifier.changed.emit(TOOL)   # (the Settings page and every Protein view follow: see _setting_changed)

    def _selection_changed(self):
        if not self.own:
            self.timer.start()

    def _cds_source(self, f):
        ed = self.editor
        plan = genetic_code.cds_plan(ed.doc, f)     # /transl_table, /codon_start and /transl_except of this CDS
        cods = cds_codons(ed.doc, f)
        extent = units.extent(f, ed.length, ed.circular)   # (end past the length for a CDS through the origin)
        return dict(kind="CDS", feature=f.index, strand=f.strand, name=f.label or "CDS", accession=structure.accession_of(f.qualifiers),
                    links=structure.pdb_links(f.qualifiers), cods=cods, extent=extent, version=ed.version,
                    title=f"<b>{escape(f.label or 'CDS')}</b> · CDS {extent[0] + 1:,}–{extent[1]:,}, {'reverse' if f.strand < 0 else 'forward'} strand"
                          + genetic_code.table_note(plan.table) + (" · translation not reproducible" if plan.why else ""))

    def _within(self, extent, start, end):
        """The selection [start, end) lies in `extent` (read modulo the length on a circle: a selection after the origin is in the tail of a CDS through it)."""
        n = self.editor.length
        return any(extent[0] <= start + k and end + k <= extent[1] for k in ((0, n) if self.editor.circular and n else (0,)))

    def _selection_source(self):
        ed = self.editor
        if not 0 < ed.end - ed.start <= MAX_BASES:
            return None
        k = self.frame.currentIndex()
        strand = 1 if k < 3 else -1
        table = genetic_code.table_id()
        cods = codons(ed.doc, [(ed.start, ed.end)], strand, k % 3, table)   # (end past the length: through the origin)
        return dict(kind="selection", feature=None, strand=strand, name=f"translation {ed.start + 1}", accession="", links=[], cods=cods, extent=(ed.start, ed.end), version=ed.version,
                    title=f"Translation of {ed.start + 1:,}–{ed.end - (ed.length if ed.wraps else 0):,} in frame {FRAMES[k]}" + genetic_code.table_note(table))

    def refresh(self, force=False):
        """Choose what to show for the current selection (keeping a CDS shown while the selection is inside it) and show it."""
        ed, src = self.editor, self.src
        f = ed.by_index.get(ed.current_feature) if ed.current_feature is not None else None
        pinned = (not force and src and src["kind"] == "CDS" and src["version"] == ed.version and
                  self._within(src["extent"], ed.start, ed.end) and not (f and f.kind == "CDS" and f.index != src["feature"]))
        if pinned:
            self._highlight()
            return
        if f is not None and f.kind == "CDS":
            src = self._cds_source(f)
        elif ed.end - ed.start > MAX_BASES:
            src = None
            self._empty(f"The selection is longer than {MAX_BASES:,} bases: select a CDS or a shorter stretch.")
        else:
            src = self._selection_source()
            if src is None:
                self._empty("Select a CDS (click it) or a stretch of DNA to see its protein.")
        self.src = src
        self.frame.setEnabled(src is None or src["kind"] == "selection")
        if src is not None:
            self._show(src)

    def _empty(self, message):
        self._leave()
        self.src = self.shown = None
        self.protein = ""
        self.title.setText(message)
        button_style.set_ready(self.fold, False, "Select a CDS (click it) or a stretch of DNA first")
        self.match_this.setEnabled(False)
        self.match_similar.setEnabled(False)
        self.get_domains_button.setEnabled(False)
        self._identity()
        self.view3d.hide()
        self.complex.hide()
        self.text.protein = ""
        self.text.setPlainText("")
        self._update_tracks()
        self.props.setText("")
        self.features.clear()
        self.features.hide()

    def _show(self, src):
        protein = "".join(aa for _, aa, _, _ in src["cods"])
        # what is shown: a CDS, or a stretch read in a frame (another stretch is another text, read from its top)
        key = ("CDS", src["feature"]) if src["kind"] == "CDS" else ("selection", src["extent"], self.frame.currentIndex())
        self.protein = self.text.protein = protein   # (before the text: its tracks are read from it)
        self._set_text(key, layout(protein, self.text.per_line, self.text.cell))
        chain = until_stop(protein)
        # A stop codon is not an amino acid: count the residues before it, like the properties in the identity bar.
        self.title.setText(f"{src['title']} · {len(chain):,} aa" + (" + stop" if len(chain) < len(protein) else ""))
        button_style.set_ready(self.fold, chain, "No amino acids before the first stop codon")
        self.match_this.setEnabled(src["kind"] == "CDS")
        self.match_similar.setEnabled(src["kind"] == "CDS")
        self.get_domains_button.setEnabled(src["kind"] == "CDS" and bool(chain))
        self._show_3d(chain)
        self._identity()
        if not chain:
            self.props.setText("No amino acids before the first stop codon.")
        else:
            stop = f" · stop codon at aa {len(chain) + 1:,}" if "*" in protein[:-1] else ""
            unknown = f" · {chain.count('X'):,} unknown (X) left out of the mass" if "X" in chain else ""
            self.props.setText(f"<b>{len(chain):,} aa</b> · {mass(chain) / 1000:,.2f} kDa · pI {isoelectric_point(chain):.2f} · "
                               f"charge {charge(chain, 7.0):+.1f} at pH 7{stop}{unknown}")
        self._features(src)
        self._highlight()

    def _place(self):
        """Where the reader is in the text: the scroll bars and the letters selected."""
        cursor = self.text.textCursor()
        return [self.text.verticalScrollBar().value(), self.text.horizontalScrollBar().value()], cursor.anchor(), cursor.position()

    def _leave(self):
        """Note the place in what is shown before something else replaces it (see _set_text)."""
        if self.shown is not None:
            self.places.pop(self.shown, None)
            self.places[self.shown] = self._place()
            while len(self.places) > 8:   # the few last ones are enough
                self.places.pop(next(iter(self.places)))

    def _set_text(self, key, text):
        """Show `text` for `key` (see _show). The same protein again (an edit elsewhere in the sequence shows it anew, often
        after a moment of showing something else) comes back at the place the reader was: same scroll position, same letters
        selected. It used to jump back to the top and drop the selection. The same text is not set again."""
        if key == self.shown and text == self.text.toPlainText():
            return
        if key != self.shown:
            self._leave()
            place = self.places.get(key)
        else:
            place = self._place()
        self.shown = key
        self.text.blockSignals(True)   # (putting the selection back is not the user selecting letters: see _text_selected)
        try:
            self.text.setPlainText(text)
            if place is not None:
                scroll, anchor, position = place
                cursor = QTextCursor(self.text.document())
                cursor.setPosition(min(anchor, len(text)))
                cursor.setPosition(min(position, len(text)), QTextCursor.KeepAnchor)
                self.text.setTextCursor(cursor)
        finally:
            self.text.blockSignals(False)
        if place is not None:
            for bar, value in zip((self.text.verticalScrollBar(), self.text.horizontalScrollBar()), place[0]):
                bar.setValue(value)

    def _relayout(self):
        """The width, or the letters (one or three), call for another layout: lay the letters out again, the row at the top staying in
        view and the letters selected staying selected."""
        text = self.text
        top_residue = text.cursorForPosition(text.viewport().rect().topLeft()).block().blockNumber() * text.per_line
        picked = self._cursor_residues()
        text.cell = cell_width()
        text.per_line = text.wanted_per_line()
        self.places.clear()   # (the places noted were character offsets of the old rows)
        if self.src is None:
            return
        self.shown = None
        self._show(self.src)
        if picked:
            doc = text.document()
            first, last = (min(i, len(self.protein) - 1) for i in picked)
            (line_a, col_a), (line_b, col_b) = (offset_of(i, text.per_line, text.cell) for i in (first, last))
            cursor = QTextCursor(doc)
            cursor.setPosition(doc.findBlockByNumber(line_a).position() + col_a)
            cursor.setPosition(doc.findBlockByNumber(line_b).position() + col_b + text.cell, QTextCursor.KeepAnchor)
            text.blockSignals(True)   # (putting the selection back is not the user selecting letters: see _text_selected)
            text.setTextCursor(cursor)
            text.blockSignals(False)
        row = text.document().findBlockByNumber(top_residue // text.per_line)
        text.verticalScrollBar().setValue(int(text.document().documentLayout().blockBoundingRect(row).top()))

    def show_structure(self):
        """The 3D structure window for the protein shown (it stays open while you go on selecting); None when the one already running
        came back instead."""
        chain = self._chain()
        if show_running(("structure", self.src["name"], chain)):   # (its request runs, the window hidden: that window comes back)
            return None
        dialog = StructureDialog(page_of(self) or self.window(), self.src["name"], chain, self.src["accession"], self.src["links"])
        dialog.found.connect(self._got_structure)
        self.dialogs = [d for d in self.dialogs if d.isVisible()] + [dialog]
        dialog.show()
        return dialog

    def _cds(self):
        """The CDS feature shown, or None (a stretch of DNA is shown, or nothing)."""
        return self.editor.by_index.get(self.src["feature"]) if self.src and self.src["kind"] == "CDS" else None

    def match_protein(self):
        """Match the CDS shown to UniProt by its sequence's checksum (uniprot_ui)."""
        f = self._cds()
        if f is not None:
            uniprot_ui.Matcher(self, [f]).start()

    def find_similar(self):
        """Search Swiss-Prot for proteins similar to the CDS shown (BLAST at EMBL-EBI: uniprot_ui.Similar)."""
        f = self._cds()
        if f is not None:
            uniprot_ui.Similar(self, f).start()

    def match_file(self):
        """Match every CDS of the file that has no UniProt cross-reference yet."""
        cds = [f for f in self.editor.features if f.kind == "CDS"]
        if cds:
            uniprot_ui.Matcher(self, cds).start()
        else:
            QMessageBox.information(self.window(), uniprot_ui.TITLE, "This file has no CDS.")

    def _keep(self, chain, found):
        self.structures.pop(chain, None)
        self.structures[chain] = found
        while len(self.structures) > 5:   # a model is a few hundred kB of text
            self.structures.pop(next(iter(self.structures)))

    def _got_structure(self, chain, found):
        self._keep(chain, found)
        self.hidden_3d.discard(chain)   # (asked for again: shown)
        self.view3d.protein = None        # (a new structure of the same protein replaces the one shown)
        if self.src is not None:
            self._show_3d(self._chain())
            self._identity()
            self._highlight()

    # ---- the identity bar ---------------------------------------------------------------------------------------------------------
    def _identity(self):
        """The chips as the protein shown has them: its UniProt entry or Match to UniProt, its PDB links, the structure shown."""
        src = self.src
        cds, accession = bool(src and src["kind"] == "CDS"), (src or {}).get("accession", "")
        self.match.setText(f"UniProt {accession} ✓" if accession else "Match to UniProt")
        self.match.setToolTip(f"Open {accession} on uniprot.org (the CDS's db_xref). The menu matches again, matches every CDS, or finds "
                              "similar proteins." if accession else MATCH_TIP)
        self.match.setPopupMode(QToolButton.MenuButtonPopup if cds else QToolButton.InstantPopup)   # (not a CDS: the menu only)
        self.open_uniprot.setVisible(bool(accession))
        row = self.links.layout()
        while row.count():
            row.takeAt(0).widget().deleteLater()
        codes = (src or {}).get("links", [])
        for code in codes[:MOST_LINKS]:
            row.addWidget(self._chip(f"PDB {code}", f"Show PDB {code} in 3D (the CDS links it). From the cache when it was got before; "
                                     "otherwise only the code is sent to RCSB PDB.", lambda _=False, c=code: self.show_entry(c)))
        if len(codes) > MOST_LINKS:
            row.addWidget(self._chip(f"+{len(codes) - MOST_LINKS}", "The other linked entries: in the 3D Structure window", self.show_structure))
        found = self.structures.get(self._chain()) if src else None
        self.model_chip.setVisible(found is not None)
        if found is not None:
            self.model_chip.setText(f"3D: {found.info.get('Entry') or found.source}")
            self.model_chip.setToolTip(f"{found.detail}{' (from the cache)' if found.cached else ''}: click to show the 3D view")

    def _uniprot_clicked(self):
        (self._open_uniprot if self.src and self.src["accession"] else self.match_protein)()

    def _open_uniprot(self):
        if self.src and self.src["accession"]:
            QDesktopServices.openUrl(QUrl(f"https://www.uniprot.org/uniprotkb/{self.src['accession']}"))

    def _model_clicked(self):
        chain = self._chain()
        if chain in self.structures:
            self._got_structure(chain, self.structures[chain])

    def show_entry(self, code):
        """Show the PDB entry `code` in 3D: from the cache when it holds that entry for this protein, else through the 3D Structure
        window (its progress and its pill), which sends only the code."""
        chain = self._chain()
        try:
            hit = structure.cached(structure.clean(chain), "", "PDB")
        except structure.StructureError:
            hit = None
        if hit is not None and hit.info.get("Entry") == code:
            self._got_structure(chain, hit)
            return
        dialog = self.show_structure()
        if dialog is not None:
            dialog.get_entry(code)

    def _chain(self):
        """The amino acids of the protein shown, up to its first stop codon."""
        return until_stop("".join(aa for _, aa, _, _ in self.src["cods"]))

    def _show_3d(self, chain):
        """The 3D view of the protein shown, when a structure was got for it or the cache has one (shown at once: nothing is asked
        online); hidden otherwise."""
        found = self.structures.get(chain)
        looked = (chain, self.src["accession"] if self.src else "")
        if found is None and chain and looked not in self.looked:
            found = structure.in_cache(chain, looked[1])
            if found is None:
                self.looked.add(looked)
            else:
                self._keep(chain, found)
        if found is None:
            self.view3d.hide()
        else:
            if self.view3d.protein != chain:
                self.view3d.set_structure(found, chain)
                self.anchor, self.site = None, None
                self._set_extra(set())
                canvas = self.view3d.canvas
                self.complex.set_model(canvas.model, canvas.partners, canvas.water)
            self.view3d.setVisible(chain not in self.hidden_3d)   # (every relayout and refresh comes here: a hidden view stays hidden)
        self.complex.setVisible(self.view3d.isVisibleTo(self))
        self._update_tracks()

    def _closed_3d(self):
        self.hidden_3d.add(self._chain())   # (a relayout shows the view again: see _show_3d)
        self._set_extra(set())
        self.complex.hide()

    # ---- the 3D-only selection --------------------------------------------------------------------------------------------------
    def _set_extra(self, extra):
        """Make `extra` the 3D-only selection (partner residues, ligands): drawn in 3D and marked in the Complex section, nowhere else."""
        self.extra = set(extra)
        self.view3d.set_extra(self.extra)
        self.complex.show_selected(self.extra)

    def _extra_picked(self, key, add):
        """A partner residue or a ligand clicked (in 3D or on its chip): it becomes the 3D-only selection, or joins it with `add`."""
        self._set_extra(self.extra ^ {key} if add else {key})

    def select_site(self, key):
        """Select the residues around the ligand `key`: the protein's go to the file's selection (one stretch of codons, from the first
        to the last, which is all the file's selection can be; the 3D view highlights only the residues of the site themselves),
        the partner chains' join the 3D-only selection with the ligand and its neighbours."""
        canvas = self.view3d.canvas
        residues, ligands = structure.binding_site(canvas.model, key, tool_settings.value(VIEW3D, "radius"))
        mine = sorted({canvas.to_protein[k] for k in residues if k in canvas.to_protein})
        self._set_extra({k for k in residues if k not in canvas.to_protein} | ligands | {key})
        if mine:
            self.site = (mine[0], mine[-1], {k for k in residues if k in canvas.to_protein})
            self._select_residues(mine[0], mine[-1])

    def _update_tracks(self):
        """The tracks under the letters: the model's (structure, confidence) when this protein has one, and those switched on."""
        canvas, text = self.view3d.canvas, self.text
        chain = until_stop(self.protein)
        has_model = bool(chain) and self.view3d.protein == chain and chain in self.structures
        res = canvas.residues
        text.model = {i: (res[ks[0]].ss, res[ks[0]].b) for i, ks in canvas.to_model.items()} if has_model else {}
        text.plddt = has_model and canvas.plddt
        self.tracks.set_model(has_model, text.plddt)
        bars, stale = self._domain_bars()
        text.domains = bars
        self.tracks.set_domains(bool(bars), "The domains fetched for this protein are out of date: press Domains… again." if stale else "")
        self.add_domains.setVisible(any(not b.domain.written for b in bars))   # (only when there is something new to write)
        self.get_domains_button.setText(f"Domains ({len(bars)})" if bars and not stale else "Domains…")
        self.domain_note.setVisible(stale)
        on = [n for n in self.tracks.on() if (has_model or n not in ("Structure", "Confidence")) and (bars or n != "Domains")]
        if not text.plddt and "Confidence" in on:   # an experimental structure has no pLDDT
            on.remove("Confidence")
        text.set_tracks(["Selection", *on])

    def _domain_bars(self):
        """([domains.Bar], stale) of the CDS shown: its written domains and the fetched ones (stale: those fetched for another protein are hidden)."""
        f = self._cds()
        if f is None:
            return [], False
        got = self.editor.cds_domains(f)
        return domains.bars(got.domains, got.places, f.strand, self.editor.length), got.stale

    def get_domains(self):
        """Fetch the domains of the CDS shown (domains_ui: says what is sent, asks, and looks the protein up first when it has no accession)."""
        f = self._cds()
        if f is not None:
            domains_ui.Fetcher(self, f).start()

    def write_domains(self):
        """Write the fetched domains of the CDS shown to the file as features."""
        f = self._cds()
        if f is not None:
            self.editor.write_domains(f.index)

    def _domain_clicked(self, bar):
        """A domain's bar was clicked: select its codons."""
        if self.src is not None:
            self._select_residues(bar.first, min(bar.last, len(self.src["cods"]) - 1))

    def _picked(self, i, extend):
        """A residue clicked on the 3D view: select its codons (with Shift, from the residue clicked before)."""
        lo, hi = (min(i, self.anchor), max(i, self.anchor)) if extend and self.anchor is not None else (i, i)
        if not extend:
            self.anchor = i
        self._select_residues(lo, hi)

    def _features(self, src):
        """The features inside the CDS, each with the amino acids it covers."""
        self.features.clear()
        if src["kind"] != "CDS":
            self.features.hide()
            return
        cods, ed = src["cods"], self.editor
        for f in ed.features:
            if f.index == src["feature"] or f.kind in HIDDEN_KINDS or f.kind in ("CDS", "gene"):
                continue
            lo, hi = units.extent(f, ed.length, ed.circular)
            covered = [i for i, c in enumerate(cods) if units.overlaps(c[2], c[3], lo, hi, ed.length, ed.circular)]
            if covered:
                item = QListWidgetItem(f"{f.label or f.kind} ({f.kind}) · aa {covered[0] + 1:,}–{covered[-1] + 1:,}")
                item.setData(Qt.UserRole, f.index)
                self.features.addItem(item)
        self.features.setVisible(self.features.count() > 0)   # an empty list is not left taking room

    def _highlight(self):
        """Mark the residues of the selection in the sequence: on the Selection track (the letters stay plain) and on the 3D view."""
        ed, src = self.editor, self.src
        hit = [i for i, c in enumerate(src["cods"]) if units.overlaps(c[2], c[3], ed.start, ed.end, ed.length, ed.circular)] if src and ed.end > ed.start else []
        if set(hit) != self.text.marked:
            self.text.marked = set(hit)
            self.text.viewport().update()
        site = self.site
        self.view3d.set_highlight(hit, site[2] if site and hit == list(range(site[0], site[1] + 1)) else None)

    # ---- selecting residues selects their codons ------------------------------------------------------------------------------
    def _cursor_residues(self):
        """(first, last) amino acid the letters selected in the text touch (a name is one residue whatever part of it is selected), or None."""
        cur, text = self.text.textCursor(), self.text
        if not cur.hasSelection():
            return None
        doc = text.document()

        def residue(position):
            block = doc.findBlock(position)
            return index_at(position - block.position(), block.blockNumber(), text.per_line, text.cell)
        ia, ib = residue(cur.selectionStart()), residue(cur.selectionEnd() - 1)
        return ia, max(ib, ia)

    def _text_selected(self):
        picked = self._cursor_residues()
        if picked is None or self.src is None:
            return
        n = len(self.src["cods"]) - 1
        self._select_residues(min(picked[0], n), min(picked[1], n))

    def _select_residues(self, ia, ib):
        """Select the codons of the residues `ia` to `ib` in the sequence (the CDS stays shown)."""
        part = self.src["cods"][ia:ib + 1]
        if part:
            self.own = True
            try:
                first, last = (part[0], part[-1]) if self.src["strand"] > 0 else (part[-1], part[0])   # (cods run in reading order)
                end = last[3] if last[3] > first[2] else last[3] + self.editor.length   # the last codon after the origin of a circle
                self.editor.select(first[2], end)
                self.editor.reveal.emit(part[0][2])
            finally:
                self.own = False
            self._highlight()

