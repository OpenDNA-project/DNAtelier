"""The Protein view's "Domains…" button: pressing it is the consent (the button's tooltip says what is sent). It uses the accession of the CDS
(its UniProt db_xref); with none, the exact match by checksum comes first, as Match to UniProt does it. The domains are fetched in a worker
thread (a progress window with Cancel says what is being asked) and shown as a preview the editor holds (they are written to the file only
by "Add Domains as Features"). The lookup itself is domains.py (no window code), which the command line calls too."""
import threading

from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtWidgets import QMessageBox, QProgressDialog

import domains
import structure
import uniprot_ui
from structure import StructureError

TITLE = "Domains"


class _Relay(QObject):
    done = Signal(object, object)   # the domains.Found (None: it failed), the error text


class Fetcher(QObject):
    """One press of the button for CDS feature `f` shown in `view`."""

    def __init__(self, view, f):
        super().__init__(view)
        self.view, self.editor, self.feature = view, view.editor, f
        self.bar, self.cancelled = None, False

    def start(self):
        if not domains.enabled():
            QMessageBox.information(self.view.window(), TITLE, "Both sources of domains, UniProt and Pfam, are switched off: switch one on in Settings > Protein.")
            return
        accession = structure.accession_of(self.feature.qualifiers)   # (another entry: put its accession in the CDS's db_xref)
        if accession:
            self._fetch(accession.upper())
        else:
            uniprot_ui.Matcher(self.view, [self.feature], then=self._fetch).start()

    def _fetch(self, accession):
        """Ask the services for the domains of `accession`, in a worker thread (the protein is read now: it is what they are placed on)."""
        f = self.editor.by_index.get(self.feature.index)
        if f is None:
            QMessageBox.information(self.view.window(), TITLE, "The CDS changed: nothing was fetched. Press Domains… again.")
            self.deleteLater()
            return
        got = self.editor.cds_domains(f)
        sources = domains.enabled()   # (read here: the worker thread must not read the Settings)
        relay = _Relay(self)
        relay.done.connect(self._done)
        sent = f"UniProt{' and InterPro' if 'Pfam' in sources else ''}"
        self.bar = QProgressDialog(f"Fetching the domains of {accession} from {sent} (only the accession is sent)…", "Cancel", 0, 0, self.view.window())
        self.bar.setWindowTitle(TITLE)
        self.bar.setWindowModality(Qt.WindowModal)
        self.bar.setMinimumDuration(0)
        self.bar.setAutoClose(False)
        self.bar.setAutoReset(False)
        self.bar.canceled.connect(self._cancel)
        self.bar.show()
        self.protein = got.protein

        def work():
            try:
                found, error = domains.find(self.protein, accession, sources), None
            except StructureError as e:
                found, error = None, str(e)
            except Exception as e:   # a bug must not leave the window locked
                found, error = None, f"Unexpected error: {e}"
            try:
                relay.done.emit(found, error)
            except RuntimeError:
                pass   # the window is closing: the relay is already gone
        threading.Thread(target=work, daemon=True).start()

    def _cancel(self):
        self.cancelled = True

    def _done(self, found, error):
        if self.bar is not None:
            self.bar.hide()
            self.bar.deleteLater()
            self.bar = None
        parent = self.view.window()
        if self.cancelled:
            self.deleteLater()
            return
        if error:
            QMessageBox.warning(parent, TITLE, f"The domains could not be fetched: {error}\n\nThe file is unchanged.")
        else:
            f = self.editor.by_index.get(self.feature.index)
            if f is None or self.editor.cds_domains(f).protein != self.protein:
                QMessageBox.information(parent, TITLE, "The CDS changed while the domains were fetched: nothing was shown. Press Domains… again.")
                self.deleteLater()
                return
            self.editor.set_domain_preview(self.feature.index, domains.Preview(self.protein, found.domains))
            box = self.view.tracks.buttons["Domains"]
            box.setChecked(True)   # (they would not show otherwise)
            new = self.editor.cds_domains(f).domains
            if found.warnings or not found.domains or not any(not d.written for d in new):
                text = " ".join(found.warnings) or (f"{found.accession} has no domain of the sources switched on." if not found.domains else
                                                    "Every domain listed is in the file as a feature already.")
                (QMessageBox.warning if found.warnings else QMessageBox.information)(parent, TITLE, text)
        self.deleteLater()
