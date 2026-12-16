"""File > Import from NCBI: search the Nucleotide or Protein database, pick a record, open it (a nucleotide record in a new window with
its annotation; a protein record in the 3D structure window) or save it as a file. The network work runs in a worker thread.

File > Import > Background Genome from NCBI (`GenomeDialog`): search NCBI Datasets for an organism's assemblies, download one
(sequences + GFF3 annotation), open it (the FASTA with its annotation as a track) or make it the background genome of the primer
and spacer off-target checks."""
import threading
from pathlib import Path

from PySide6.QtCore import QObject, Signal
from PySide6.QtWidgets import (
    QAbstractItemView, QCheckBox, QComboBox, QDialog, QFileDialog, QFormLayout, QHBoxLayout, QLabel, QLineEdit, QMessageBox, QProgressBar,
    QPushButton, QVBoxLayout,
)

import button_style
import ncbi
import online
import validate
from storage import local_dir
from structure_dialog import StructureDialog
from data_table import DataTable
from file_tabs import usable_page
from uikit import HideWhileWorking, Process, fit_columns, no_auto_default, plural

COLUMNS = ["Accession", "Title", "Length", "Organism", "Updated"]


class _Relay(QObject):
    """Brings the answer of the worker thread to the GUI thread (lives forever: an answer arriving after the window closed is harmless)."""
    done = Signal(object, object, object)   # token, result, error text
    progress = Signal(object, object)       # token, bytes downloaded so far


_relay = _Relay()


class Cancelled(Exception):
    """The user stopped a download (Cancel, or the window was closed)."""


class NcbiDialog(QDialog):
    def __init__(self, window):
        super().__init__(window)
        self.window, self.records, self.token, self.opened, self.pending = window, [], None, None, None
        self.setWindowTitle("Import from NCBI")
        self.resize(900, 520)
        self.database = QComboBox()
        self.database.addItems(ncbi.DATABASES)
        self.query = QLineEdit(placeholderText="An accession (NC_000913.3, U00096.3, P69905) or words (pUC19 cloning vector)",
                               clearButtonEnabled=True)
        self.query.returnPressed.connect(self.search)   # the one way Enter searches (a default button too made it search twice)
        self.find = QPushButton("Search", clicked=self.search)
        online.mark(self.find, "your search words (or accession) to NCBI (eutils.ncbi.nlm.nih.gov)")
        self.table = DataTable(COLUMNS, filtered=["Organism"])
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        fit_columns(self.table, stretch=1)   # the title takes the room; a long one is elided, whole in its tooltip
        self.table.itemSelectionChanged.connect(self._selected)
        self.table.cellDoubleClicked.connect(lambda *_: self.open())
        self.key = QLineEdit(ncbi.saved_key(), placeholderText="optional: 10 requests a second instead of 3")
        self.key.setEchoMode(QLineEdit.Password)
        self.key.setMaxLength(100)
        self.query.setMaxLength(500)
        self.status = QLabel("Your search words (or accession) are sent to NCBI (eutils.ncbi.nlm.nih.gov); nothing else leaves this computer.",
                             wordWrap=True)
        self.open_button = QPushButton("Open", clicked=self.open)
        self.save_button = QPushButton("Save as File…", clicked=self.save)
        top = QHBoxLayout()
        top.addWidget(self.database)
        top.addWidget(self.query, 1)
        top.addWidget(button_style.primary(self.find))
        keys = QFormLayout()
        keys.addRow("NCBI API key", self.key)
        row = button_style.action_bar(self.status, self.save_button, final=self.open_button)
        layout = QVBoxLayout(self)
        layout.addLayout(top)
        layout.addWidget(self.table, 1)
        layout.addLayout(keys)
        layout.addLayout(row)
        no_auto_default(self)
        _relay.done.connect(self._done)
        # A wrong character in the key is named as soon as it is typed or pasted (and nothing is sent while it is there).
        self.key.textChanged.connect(self._key_typed)
        self.privacy = self.status.text()
        self._selected()

    # ---- searching --------------------------------------------------------------------------------------------------------------
    def _run(self, work, what):
        """Run `work()` in a thread; `_done` gets its result (or the error text) back."""
        self.key.setText(self.key.text().strip())      # a pasted key often carries a space or line break
        ncbi.save_key(self.key.text())
        self.token = token = object()
        self.find.setEnabled(False)
        self.open_button.setEnabled(False)
        self.save_button.setEnabled(False)
        self.status.setText(what)

        def target():
            try:
                result, error = work(), None
            except ncbi.NcbiError as e:
                result, error = None, str(e)
            except Exception as e:   # a bug must not leave the buttons disabled for good
                result, error = None, f"The NCBI request failed: {e or type(e).__name__}"
            try:
                _relay.done.emit(token, result, error)
            except RuntimeError:
                pass   # the program is closing: the relay is already gone
        threading.Thread(target=target, daemon=True).start()

    def _key_ok(self):
        """The API key, trimmed (a pasted key often carries a space or line break) and checked: letters and digits only. A bad one
        is named in the status line and nothing is sent."""
        self.key.setText(self.key.text().strip())
        problem = validate.api_key_problem(self.key.text())
        if problem:
            button_style.set_status(self.status, problem, "bad")
            self.key.setFocus()
        return not problem

    def _key_typed(self, text):
        problem = validate.api_key_problem(text.strip())   # (it quotes the user's characters: escaped by set_status)
        button_style.set_status(self.status, problem or self.privacy, "bad" if problem else None)

    def search(self):
        if not self._key_ok():
            return
        db, term, key = ncbi.DATABASES[self.database.currentText()], self.query.text(), self.key.text()
        self._run(lambda: ("search", ncbi.search(db, term, key)), "Searching NCBI…")

    def _done(self, token, result, error):
        if token is not self.token:
            return
        self.find.setEnabled(True)
        if error:
            button_style.set_status(self.status, error, "bad")
            self._selected()
            return
        kind, value = result
        if kind == "search":
            self._show(value)
        else:
            self._fetched(value)

    def _show(self, records):
        self.records = records
        with self.table.refilling(len(records)):
            for i, r in enumerate(records):
                unit = "aa" if r.db == "protein" else "bp"
                for c, v in enumerate([r.accession, r.title, f"{r.length:,} {unit}", r.organism, r.updated]):
                    self.table.put(i, c, v, key=r.length if c == 2 else None, right=c == 2, tip=v if c == 1 else None)   # (a title is elided when long)
        self.status.setText((f"{plural(len(records), 'record')}. " + ncbi.more_note(records, ncbi.MAX_RESULTS)).strip() if records else "Nothing found: try other words or the exact accession.")
        if records:
            self.table.select_data_row(0)   # the first result, wherever the user's sort has put it
        self._selected()

    def current(self):
        row = self.table.current_data_row()
        return self.records[row] if 0 <= row < len(self.records) else None

    def _selected(self):
        r = self.current()
        for b in (self.open_button, self.save_button):
            button_style.set_ready(b, r is not None, "Search, then pick a record in the list first")
        self.open_button.setText("3D Structure…" if r is not None and r.db == "protein" else "Open")

    # ---- using a record ---------------------------------------------------------------------------------------------------------
    def _fetch(self, then):
        """Fetch the selected record (from the cache if it is there), then call `then(record, path)`."""
        r = self.current()
        if r is None:
            return
        if ncbi.needs_consent(r):
            ask = QMessageBox.question(self, "Large Record", f"{r.accession} has {r.length:,} bases: fetching it can take minutes. Continue?")
            if ask != QMessageBox.Yes:
                return
        if not self._key_ok():
            return
        self.pending = then
        key = self.key.text()
        self._run(lambda: ("fetched", (r, *ncbi.get(r, key))), f"Fetching {r.accession}…")

    def _fetched(self, value):
        record, path, cached = value
        self._selected()   # (first: an error below must not leave the buttons off)
        self.status.setText(f"{record.accession}: {'from the cache' if cached else 'downloaded'} ({path.stat().st_size:,} bytes).")
        self.pending(record, path)

    def open(self):
        self._fetch(self._open_record)

    def _open_record(self, record, path):
        from dnatelier_core import Document
        if record.db == "protein":
            try:
                name, protein = ncbi.protein_of(path)
            except (OSError, UnicodeDecodeError, IndexError) as e:
                QMessageBox.warning(self, "Cannot Open", f"{record.accession}: {e or 'no protein in the record'}")
                return
            self.opened = StructureDialog(self.window, record.title.split(";")[0][:60] or name, protein, record.uniprot)
            self.opened.show()
            return
        try:
            doc = Document(str(path))
        except (OSError, ValueError) as e:
            QMessageBox.warning(self, "Cannot Open", f"{record.accession}: {e}")
            return
        target = Path(f"{record.accession}.gb")
        self.opened = self.window.open_untitled(doc, target)
        self.accept()

    def save(self):
        self._fetch(self._save_record)

    def _save_record(self, record, path):
        name, _ = QFileDialog.getSaveFileName(self, "Save Record", f"{record.accession}{path.suffix}",
                                              "GenBank (*.gb)" if path.suffix == ".gb" else "FASTA (*.fasta)")
        if name:
            try:
                Path(name).write_text(path.read_text(encoding="utf-8"), encoding="utf-8")
            except OSError as e:   # a read-only folder, a full disk: said, not a crash
                QMessageBox.critical(self, "Save Record", f"{name}\n\n{e}")
                return
            button_style.set_status(self.status, f"Saved {name}")


GENOME_COLUMNS = ["Accession", "Organism", "Assembly", "Level", "Size", "Sequences", "Released"]


class GenomeDialog(HideWhileWorking, QDialog):
    """Background genomes from NCBI Datasets: search, download (kept in the data folder), open or use for off-target checks.
    Not modal: a download is a Process of the status bar (Hide, Show, Cancel), and what follows it (opening the genome, making it the
    reference) is done when it ends, or, hidden, when its pill is clicked. A child of the window, not of the file page: closing the file
    leaves the download alone."""
    KEY = "genome"   # what File > Import > Background Genome asks `uikit.find_process` for before it opens another window

    def __init__(self, window):
        super().__init__(window.window())
        self.window, self.assemblies, self.token, self.opened, self.process_name = window, [], None, None, ""
        self.finished.connect(self.deleteLater)
        self.setWindowTitle("Background Genome from NCBI")
        self.resize(980, 520)
        self.query = QLineEdit(placeholderText="An organism (Escherichia coli, Saccharomyces cerevisiae, 562) or an assembly accession "
                                               "(GCF_000005845.2)", clearButtonEnabled=True)
        self.query.returnPressed.connect(self.search)   # the one way Enter searches (a default button too made it search twice)
        self.reference_only = QCheckBox("NCBI reference genomes only", checked=True,
                                        toolTip="Only the assembly NCBI picked as the reference of each species")
        self.find = QPushButton("Search", clicked=self.search)
        self.table = DataTable(GENOME_COLUMNS, filtered=["Organism", "Assembly", "Level"])
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        fit_columns(self.table, stretch=1)
        self.table.itemSelectionChanged.connect(self._selected)
        self.table.cellDoubleClicked.connect(lambda *_: self.open())
        self.status = QLabel("Your search words are sent to NCBI (api.ncbi.nlm.nih.gov); genomes are kept in "
                             f"{local_dir() / 'genomes'}.", wordWrap=True)
        self.open_button = QPushButton("Download and Open", clicked=self.open)
        self.reference_button = QPushButton("Use for Off-target Checks", clicked=self.use_as_reference,
                                            toolTip="The genome the Primers and Spacer Finder tools check for other binding sites "
                                                    "(Primers > Options); one-sequence genomes only")
        # While NCBI answers: a moving bar (a download's size is not known beforehand), and for a download a Cancel.
        self.progress = QProgressBar(minimum=0, maximum=0, textVisible=False, maximumWidth=160)
        self.cancel_button = QPushButton("Cancel", clicked=self.cancel, toolTip="Stop the download (nothing half-written is kept)")
        self.hide_button = QPushButton("Hide", clicked=self.hide_work, toolTip="Put this window away: the download goes on, and the status bar has its button")
        for w in (self.progress, self.hide_button, self.cancel_button):
            keep = w.sizePolicy()
            keep.setRetainSizeWhenHidden(True)   # the buttons beside them do not move when they show
            w.setSizePolicy(keep)
            w.hide()
        self.stop = threading.Event()
        top = QHBoxLayout()
        top.addWidget(self.query, 1)
        top.addWidget(self.reference_only)
        top.addWidget(button_style.primary(self.find))
        row = button_style.action_bar(self.status, self.progress, self.hide_button, self.cancel_button, self.reference_button, final=self.open_button)
        layout = QVBoxLayout(self)
        layout.addLayout(top)
        layout.addWidget(self.table, 1)
        layout.addLayout(row)
        no_auto_default(self)
        _relay.done.connect(self._done)
        _relay.progress.connect(self._progress)
        self._selected()

    def _key(self):
        return ncbi.usable_key()[0]   # set in Import from NCBI (the command line reads it the same way)

    def _run(self, work, what, cancellable=False):
        if cancellable:   # a download (a search is short and stays in the window)
            self.process_name = what.rstrip("…")
            self.process = Process(self.process_name, self, self.KEY, self.bring, self.hide, self._cancel_shown)
        self.token = token = object()
        self.stop.set()   # a download still running for an older request stops
        stop = self.stop = threading.Event()
        for b in (self.find, self.open_button, self.reference_button):
            b.setEnabled(False)
        self.status.setText(what)
        self.progress.show()
        self.cancel_button.setVisible(cancellable)
        self.hide_button.setVisible(cancellable)

        def target():
            try:
                result, error = work(token, stop), None
            except Cancelled:
                result, error = ("cancelled", None), None
            except ncbi.NcbiError as e:
                result, error = None, str(e)
            except OSError as e:
                result, error = None, f"Could not write the genome: {e}"
            except Exception as e:   # a bug must not leave the buttons disabled for good
                result, error = None, f"The NCBI request failed: {e or type(e).__name__}"
            try:
                _relay.done.emit(token, result, error)
            except RuntimeError:
                pass
        threading.Thread(target=target, daemon=True).start()

    def cancel(self):
        """Stop the download: the download loop sees the flag at its next block and removes what it wrote."""
        self.stop.set()
        self.cancel_button.setEnabled(False)
        self.status.setText("Cancelling the download…")
        if self.process is not None:
            self.process.mark_cancelled()

    def _cancel_shown(self):
        """Cancel of the pill: the window comes back to say how it ended (a cancelled download leaves nothing waiting behind its pill)."""
        self.cancel()
        self.bring()

    def done(self, result):   # closed (Close, Escape, the window's ✕): a download running is only put away (Cancel stops it), a search stops
        if self.process is None:
            self.stop.set()
        super().done(result)

    def search(self):
        if self.process is not None:   # (Enter in the search box while a download runs)
            return
        term, only, key = self.query.text(), self.reference_only.isChecked(), self._key()
        self._run(lambda _token, _stop: ("search", ncbi.search_genomes(term, only, key)), "Searching NCBI…")

    def _progress(self, token, got):
        if token is self.token:
            self.status.setText(f"Downloading… {got / 1e6:,.1f} MB")
            if self.process is not None:   # (the pill's name carries the size: the download's total is not known)
                self.process.name = f"{self.process_name}: {got / 1e6:,.1f} MB"
                self.process.progress(got, 0)

    def _done(self, token, result, error):
        if token is not self.token:
            return
        process, self.process = self.process, None
        self.find.setEnabled(True)
        self.progress.hide()
        self.hide_button.hide()
        self.cancel_button.hide()
        self.cancel_button.setEnabled(True)
        if error:
            outcome = lambda: (self.bring(), button_style.set_status(self.status, error, "bad"), self._selected())
        else:
            kind, value = result
            if kind == "search":
                return self._show(value)
            if kind == "cancelled":   # (nothing waits behind a cancelled pill: the window already says so)
                self.status.setText("Download cancelled.")
                self._selected()
                return process and process.drop()
            outcome = lambda: value[0](*value[1:])   # then(assembly, fasta, gff, cached)
        if process is None:
            outcome()
        else:
            process.finish("failed" if error else "done", outcome)   # (hidden: it waits for a click on the pill)

    def _show(self, assemblies):
        self.assemblies = assemblies
        with self.table.refilling(len(assemblies)):
            for i, a in enumerate(assemblies):
                values = [a.accession, a.organism, a.name, a.level, f"{a.length / 1e6:,.2f} Mb", f"{a.sequences:,}", a.released]
                for c, v in enumerate(values):
                    self.table.put(i, c, v, key={4: a.length, 5: a.sequences}.get(c), right=c in (4, 5), tip=a.category or None)
        hint = " Untick “NCBI reference genomes only” to see every assembly." if self.reference_only.isChecked() else ""
        total = getattr(assemblies, "total", len(assemblies))
        more = (f" NCBI lists {total:,}: only the first {len(assemblies)} are shown. Type a narrower name (a strain) or the assembly's accession."
                if total > len(assemblies) else "")
        self.status.setText(f"{plural(len(assemblies), 'assembly')}." + more if assemblies
                            else "Nothing found: check the spelling, or try the taxonomy number." + hint)
        if assemblies:
            self.table.select_data_row(0)
        self._selected()

    def current(self):
        row = self.table.current_data_row()
        return self.assemblies[row] if 0 <= row < len(self.assemblies) else None

    def _selected(self):
        a = self.current()
        for b in (self.open_button, self.reference_button):
            button_style.set_ready(b, a is not None, "Search, then pick a genome in the list first")

    def _download(self, then, index=False):
        a = self.current()
        if a is None:
            return
        folder = ncbi.genome_folder(a)
        if a.length > ncbi.GENOME_WARN_BASES and not (folder / f"{folder.name}.fna").exists():
            if QMessageBox.question(self, "Large Genome", f"{a.accession} has {a.length / 1e6:,.0f} Mb: the download is large "
                                    "and can take a long time. Continue?") != QMessageBox.Yes:
                return
        key = self._key()

        def work(token, stop):   # `stop`: this request's flag (Cancel, closing the window or a newer request sets it)
            def progress(got):
                if stop.is_set():
                    raise Cancelled()   # download_genome removes the half-written files on the way out
                _relay.progress.emit(token, got)
            fasta, gff, cached = ncbi.download_genome(a, key, progress)
            if index:   # index every sequence here, on the worker thread (a big genome takes a while)
                from dnatelier_core import Fasta
                Fasta(str(fasta))
            return "downloaded", (then, a, fasta, gff, cached)
        self._run(work, f"Downloading {a.accession}…", cancellable=True)

    def open(self):
        self._download(self._open_genome)

    def _open_genome(self, assembly, fasta, gff, cached):
        self.status.setText(f"{assembly.accession}: {'already downloaded' if cached else 'downloaded'} ({fasta.parent}).")
        self._selected()
        win = usable_page(self.window).open_path(fasta)
        if win is not None and gff is not None:
            win.load_track(str(gff))
        self.opened = win
        if win is not None:
            self.accept()
        else:
            self.bring()   # (it could not be read: the window, maybe hidden, shows why)

    def use_as_reference(self):
        self._download(self._set_reference, index=True)

    def _set_reference(self, assembly, fasta, gff, cached):
        """The off-target checks read the downloaded FASTA itself: every sequence of it (all chromosomes) is searched."""
        import reference_picker
        from reference import Reference
        self.bring()   # (hidden: the message below is for the window)
        try:
            ref = Reference(str(fasta))   # the .fai index was built by the download step
        except (OSError, ValueError) as e:
            QMessageBox.warning(self, "Background Genome", f"{assembly.accession}: {e}")
            return
        reference_picker.use(fasta)   # every window: the toolbar's reference box, and the primers re-checked
        page = usable_page(self.window)
        if getattr(page, "editor", None) is not None:
            page.primer_options_changed()
        self._selected()
        self.status.setText(f"{assembly.organism} ({assembly.accession}) is now the background genome of the off-target checks: "
                            f"{ref.label()}.")
