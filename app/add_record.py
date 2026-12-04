"""Import > DNA > Sequence File as New Chromosome: the sequences of another file are added to the open file as new records (a
GenBank file then holds several records, like a genome and its plasmids; a FASTA file gets more sequences).

The new records are written into the file at once (the records already in it are copied unchanged, see multigb.append_genbank /
append_fasta), because every tool that works across the records of a file (the map's list, the whole-file search, the primer
sites on the other records, Detect Features) reads them from the file. The open record keeps its unsaved edits until Save.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (QAbstractItemView, QDialog, QDialogButtonBox, QHeaderView, QLabel, QTableWidget, QTableWidgetItem,
                               QVBoxLayout)

from dnatelier_core import Document, Fasta

from editor import Editor

import button_style
import exports
import multigb
from reference import is_fasta_file, split_genbank
from uikit import plural, right_aligned


def distinct_name(name, stem, taken):
    """`name`, or "name (stem)" when `taken` has it (a name two files share, told apart by the file `stem`; a name the file itself
    repeats gets a number too: "name (stem) 2"...). `taken` gets the answer."""
    out, n = name, 0
    while out in taken:
        n += 1
        out = f"{name} ({stem})" + (f" {n}" if n > 1 else "")
    taken.add(out)
    return out


def files_records(paths, topology=False):
    """[(name, bases)] of every record of the files ([(name, bases, circular)] with `topology`); a name two files share is told apart
    by the file (distinct_name)."""
    out, taken = [], set()
    for path in paths:
        recs = source_records(path)
        for rec, doc in zip(recs, _documents(path, recs), strict=True):
            name = distinct_name(rec.name, Path(path).stem, taken)
            out.append((name, doc.sequence(), doc.circular) if topology else (name, doc.sequence()))
    return out


def _documents(path, recs):
    """The Document of each record of `recs` (source_records of `path`), in order. A multi-record GenBank file is split in one pass:
    the `load` of each record reads the file again from its start (4.0 s for 8 records of 214 MB, 0.5 s in one pass)."""
    if multigb.is_multi_genbank(path) and not is_fasta_file(path):
        with TemporaryDirectory(prefix="dnatelier_records_") as folder:
            for part in split_genbank(path, folder):
                yield Document(str(part))
    else:
        for rec in recs:
            yield rec.load()


def open_name(editor):
    return editor.fasta_record or editor.doc.name or "open sequence"


def document_records(editor, topology=False):
    """[(name, bases)] of every record of the open document's file ([(name, bases, circular)] with `topology`), the open one as it
    is on screen (edits not saved yet); just the open sequence while it has no file."""
    name, ed = open_name(editor), editor.doc
    if not editor.path or not Path(editor.path).exists():
        recs = [(name, ed.sequence(), ed.circular)]
    else:
        recs = [(n, ed.sequence(), ed.circular) if n == name else (n, s, c) for n, s, c in files_records([editor.path], True)]
    return recs if topology else [r[:2] for r in recs]


def source_records(path):
    """The sequences of the file `path` that can be added: [SimpleNamespace(name, length, load)] in file order, `load()` giving
    the Document of that one sequence (a big file is not read whole: only the records chosen are loaded, one at a time)."""
    path = Path(path)
    if is_fasta_file(path):
        fasta = Fasta(str(path))
        out = [SimpleNamespace(name=n, length=int(l), load=lambda n=n: Document.from_fasta(str(path), n)) for n, l in fasta.sequences()]
    elif multigb.is_multi_genbank(path):
        out = [SimpleNamespace(name=n, length=int(l), load=lambda n=n: multigb.read_record(path, n))
               for n, l, _ in multigb.records(path)]
    else:
        doc = exports.open_project(path)[0] if exports.is_project(path) else Document(str(path))
        out = [SimpleNamespace(name=doc.name or path.stem, length=doc.length, load=lambda: doc)]
    if not out:
        raise OSError("no sequence in this file")
    return out


def file_primers(doc, path):
    """The primer_bind features to write with `doc`, read from the file `path`: a .dna file's primer list, as Save As GenBank writes it
    (Editor.file_primer_features). In the window's thread: an Editor is a Qt object."""
    return Editor(doc, Path(path)).file_primer_features()


def append_records(path, records, fasta, primers=None):
    """Add [(name, Document)] at the end of the file `path`: FASTA (only the bases) or GenBank (record k with the primer_bind features
    `primers[k]`, see file_primers). Import as New Chromosome and the `merge` command write the same records."""
    if fasta:
        multigb.append_fasta(path, records)
    else:
        multigb.append_genbank(path, [multigb.renamed_genbank(doc, name, p) for (name, doc), p in zip(records, primers or [None] * len(records))])


def current_names(editor):
    """The record names the open file already has (the LOCUS names of a GenBank file, the sequence names of a FASTA file)."""
    if editor.fasta_records:
        return [n for n, _ in editor.fasta_records]
    try:
        return [n for n, *_ in multigb.records(editor.path)] or [editor.doc.name]
    except OSError:
        return [editor.doc.name]


class AddRecordsDialog(QDialog):
    """Which sequences of the chosen file to add, and under which names (each must be new in the open file)."""

    def __init__(self, parent, target, fasta, records, taken):
        super().__init__(parent)
        self.setWindowTitle("Import as New Chromosome")
        self.records, self.taken = records, set(taken)
        kind = "sequences" if fasta else "records"
        intro = QLabel(wordWrap=True)
        intro.setText(
            f"The ticked sequences are added to <b>{target.name}</b> as new {kind}, after the "
            f"{plural(len(self.taken), kind[:-1])} it already has. The file is written now: the new {kind} do not need Save, and Undo does not "
            "remove them (the sequence open now keeps its unsaved edits until you save it)."
            + ("<br><br>A FASTA file holds only bases: features and primers of the added sequences are not kept. Save the file as "
               "GenBank first to keep them." if fasta else ""))
        self.table = QTableWidget(len(records), 2)
        self.table.setHorizontalHeaderLabels(["Name in the file", "Length"])
        self.table.verticalHeader().hide()
        self.table.setSelectionMode(QAbstractItemView.NoSelection)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeToContents)
        for row, (r, name) in enumerate(zip(records, multigb.new_names([r.name for r in records], self.taken))):   # a name already in the file gets "_2"
            item = QTableWidgetItem(name)
            item.setFlags(item.flags() | Qt.ItemIsUserCheckable | Qt.ItemIsEditable)
            item.setCheckState(Qt.Checked)
            item.setToolTip(f"{r.name} in the chosen file; double-click to rename")
            self.table.setItem(row, 0, item)
            length = QTableWidgetItem(f"{r.length:,} bp")
            length.setFlags(Qt.ItemIsEnabled)
            right_aligned(length)
            self.table.setItem(row, 1, length)
        self.table.itemChanged.connect(self._tidy)   # (after the rows are filled: only what the user types)
        self.problem = QLabel(wordWrap=True)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.button(QDialogButtonBox.Ok).setText(f"&Add to {target.name}")
        button_style.dialog(buttons)
        buttons.accepted.connect(self._accept)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addWidget(intro)
        layout.addWidget(self.table)
        layout.addWidget(self.problem)
        layout.addWidget(buttons)
        self.resize(520, min(560, 260 + 30 * len(records)))

    def _tidy(self, item):
        """A name typed in is shown as it will be written (spaces made "_", an empty one "sequence")."""
        if item.column() == 0 and item.text() != multigb.record_name(item.text()):
            item.setText(multigb.record_name(item.text()))

    def chosen(self):
        """[(record, name)] of the ticked rows (the names as typed, spaces made "_")."""
        out = []
        for row, r in enumerate(self.records):
            item = self.table.item(row, 0)
            if item.checkState() == Qt.Checked:
                out.append((r, multigb.record_name(item.text())))
        return out

    def check(self):
        """'' if the ticked names can be added, else what is wrong."""
        chosen = self.chosen()
        if not chosen:
            return "Tick at least one sequence."
        return multigb.names_problem([name for _, name in chosen], self.taken)

    def _accept(self):
        problem = self.check()
        button_style.set_status(self.problem, problem, "bad")
        if not problem:
            self.accept()
