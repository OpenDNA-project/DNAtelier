"""The Protein view's "Domains…" button: say what is sent and ask (the accession of the CDS, or one typed; with none, the exact match by
checksum comes first, as Match to UniProt does it), fetch the domains in a worker thread, and show them as a preview the editor holds (they
are written to the file only by "Add Domains as Features"). The lookup itself is domains.py (no window code), which the command line calls too."""
import threading
from html import escape

from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtWidgets import QDialog, QDialogButtonBox, QLabel, QLineEdit, QMessageBox, QProgressDialog, QVBoxLayout

import button_style
import domains
import structure
import uniprot_match
import uniprot_ui
from structure import StructureError

TITLE = "Domains"


class _Relay(QObject):
    done = Signal(object, object)   # the domains.Found (None: it failed), the error text


class AskDialog(QDialog):
    """What the button sends, and the accession to use (the CDS's own, or one typed; empty: look the protein up by checksum first)."""

    def __init__(self, parent, name, accession):
        super().__init__(parent)
        self.setWindowTitle(f"{TITLE}: {name}")
        self.resize(520, 10)
        sources = domains.enabled()
        what = " and ".join(sources)
        lead = (f"<b>Get the {escape(what)} domains of {escape(name)}?</b>" if accession else
                f"<b>{escape(name)} has no UniProt accession.</b> It is looked up first, by exact sequence (as Match to UniProt does), then its domains are fetched.")
        self.accession = QLineEdit(accession, placeholderText="UniProt accession, such as P62593")
        self.accession.setToolTip("The CDS's UniProt accession (its db_xref). Type another one to use an entry the exact match cannot find; "
                                  "empty: the protein is looked up by the checksum of its sequence first.")
        self.sends = QLabel(wordWrap=True)
        buttons = QDialogButtonBox(QDialogButtonBox.Cancel)
        buttons.addButton("Get Domains", QDialogButtonBox.AcceptRole)
        button_style.dialog(buttons)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel(lead, wordWrap=True))
        layout.addWidget(QLabel("UniProt accession (leave empty to look the protein up first):"))
        layout.addWidget(self.accession)
        layout.addWidget(self.sends)
        layout.addWidget(buttons)
        self.accession.textChanged.connect(self._notice)
        self._notice()

    def _notice(self):
        text = self.accession.text().strip()
        self.sends.setText(domains.notice(text.upper()) if text else
                           uniprot_match.NOTICE.format(what="the protein") + " Its accession (not the sequence) is then sent to UniProt"
                           + (" and to the EBI's InterPro (for Pfam)" if "Pfam" in domains.enabled() else "") + f", and kept {domains.CACHE_DAYS} days with the answer.")

    def chosen(self):
        return self.accession.text().strip().upper()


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
        ask = AskDialog(self.view.window(), self.feature.label or "the CDS", structure.accession_of(self.feature.qualifiers))
        if button_style.dialog(ask).exec() != QDialog.Accepted:
            return
        if ask.chosen():
            self._fetch(ask.chosen())
        else:
            uniprot_ui.Matcher(self.view, [self.feature], then=self._fetch).start()   # (it asks nothing more: the dialog said what it sends)

    def _fetch(self, accession):
        """Ask the services for the domains of `accession`, in a worker thread (the protein is read now: it is what they are placed on)."""
        got = self.editor.cds_domains(self.editor.by_index[self.feature.index])
        relay = _Relay(self)
        relay.done.connect(self._done)
        self.bar = QProgressDialog("Fetching domains…", "Cancel", 0, 0, self.view.window())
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
                found, error = domains.find(self.protein, accession), None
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
                return
            self.editor.set_domain_preview(self.feature.index, domains.Preview(self.protein, found.accession, found.domains, found.identity))
            box = self.view.tracks.buttons["Domains"]
            if not box.isChecked():   # (they would not show otherwise)
                box.setChecked(True)
            new = self.editor.cds_domains(f).domains
            if found.warnings or not found.domains or not any(not d.written for d in new):
                text = " ".join(found.warnings) or (f"{found.accession} has no domain of the sources switched on." if not found.domains else
                                                    "Every domain listed is in the file as a feature already.")
                (QMessageBox.warning if found.warnings else QMessageBox.information)(parent, TITLE, text)
        self.deleteLater()
