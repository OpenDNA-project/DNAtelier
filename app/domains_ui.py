"""The Protein view's "Domains…" button: pressing it is the consent (the button's tooltip says what is sent). It uses the accession of the CDS
(its UniProt db_xref); with none, the exact match by checksum comes first, as Match to UniProt does it. The domains are fetched in a worker
thread (a progress window with Cancel says what is being asked) and shown as a preview the editor holds (they are written to the file only
by "Add Domains as Features"). The lookup itself is domains.py (no window code), which the command line calls too."""
from html import escape

from PySide6.QtCore import QObject, Qt
from PySide6.QtWidgets import QMessageBox

import domains
import structure
import uniprot_ui
from uikit import finish_progress, in_background, progress_window

TITLE = "Domains"


class Fetcher(QObject):
    """One press of the button for CDS feature `f` shown in `view`."""

    def __init__(self, view, f):
        super().__init__(view)
        self.view, self.editor, self.feature = view, view.editor, f
        self.fetching = False

    def start(self):
        if not domains.enabled():
            QMessageBox.information(self.view.window(), TITLE, "Both sources of domains, UniProt and Pfam, are switched off: switch one on in Settings > Protein.")
            self.deleteLater()
            return
        accession = structure.accession_for(self.feature.qualifiers)[0]   # (another entry: put its accession in the CDS's db_xref)
        if accession:
            self._fetch(accession.upper())
        else:
            matcher = uniprot_ui.Matcher(self.view, [self.feature], then=self._fetch)
            matcher.destroyed.connect(self._matcher_gone)
            matcher.start()

    def _matcher_gone(self):
        """The exact match is over: with no accession found (nothing to fetch), this press is over too."""
        if not self.fetching:
            self.deleteLater()

    def _fetch(self, accession):
        """Ask the services for the domains of `accession`, in a worker thread (the protein is read now: it is what they are placed on)."""
        self.fetching = True
        f = self.editor.by_index.get(self.feature.index)
        if f is None:
            QMessageBox.information(self.view.window(), TITLE, "The CDS changed: nothing was fetched. Press Domains… again.")
            self.deleteLater()
            return
        got = self.editor.cds_domains(f)
        sources = domains.enabled()   # (read here: the worker thread must not read the Settings)
        sent = f"UniProt{' and InterPro' if 'Pfam' in sources else ''}"
        bar = progress_window(self.view.window(), TITLE, f"Fetching the domains of {escape(accession)} from {sent} (only the accession is sent)…", Qt.WindowModal,
                              name=f"{TITLE}: {accession}", owner=self.view)
        bar.show()
        self.protein = got.protein
        in_background("Domains", lambda: uniprot_ui.answer(lambda: domains.find(self.protein, accession, sources)),   # (the error becomes the text _done shows)
                      lambda result: self._done(bar, *result), pill=False)

    def _done(self, bar, found, error):
        process = bar.process   # (its `cancelled`: the window's Cancel or the pill's)
        finish_progress(bar, "failed" if error else "done", lambda: self._show(found, error, process.cancelled))   # (hidden: waits for a click)

    def _show(self, found, error, cancelled):
        try:
            parent = self.view.window()
        except RuntimeError:   # the Protein view was closed meanwhile
            return
        if cancelled:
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
            nothing = domains.nothing_new(found, [d for d in self.editor.cds_domains(f).domains if not d.written], domains.enabled())
            if found.warnings or nothing:
                (QMessageBox.warning if found.warnings else QMessageBox.information)(parent, TITLE, " ".join(found.warnings) or nothing)
        self.deleteLater()
