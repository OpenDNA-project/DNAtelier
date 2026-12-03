"""Files a tool can take DNA from: the recently opened list and a reader for any sequence file."""
from pathlib import Path

from PySide6.QtWidgets import QInputDialog, QMessageBox

from dnatelier_core import Document, Fasta

from storage import recent_store

KEY, PIN_KEY, MAX_RECENT = "files/recent", "files/pinned", 12
from reference import FASTA_EXT
OPEN_FILTER = "Sequences (*.gb *.gbk *.gbff *.genbank *.ape *.embl *.dna *.fa *.fasta *.fna *.fas);;All files (*)"


def _stored(key):
    value = recent_store().value(key, [])
    return [value] if isinstance(value, str) else list(value or [])


def shown_name(path):
    """The file's name as a list shows it: with "(not found)" when it cannot be reached now (deleted, or on a drive that is not
    connected). Such a file stays in the lists until it is removed by hand."""
    return Path(path).name + ("" if Path(path).exists() else " (not found)")


def reachable(parent, path):
    """True when the file is there. Else asks whether to take it off the lists (it may only be on a drive that is not connected),
    and returns False."""
    if Path(path).exists():
        return True
    if QMessageBox.question(parent, "File Not Found", f"{path}\n\nThis file was not found. Remove it from the list?") == QMessageBox.Yes:
        remove_recent(path)
    return False


def recent_files():
    """Paths opened lately, newest first (one that is gone or out of reach is kept: see `shown_name`)."""
    return _stored(KEY)


def add_recent(path):
    path = str(Path(path).resolve())
    paths = [path] + [p for p in recent_files() if p != path]
    recent_store().setValue(KEY, paths[:MAX_RECENT])


def pinned_files():
    """Paths pinned on the start page (kept on top, never pushed out by newer files)."""
    return _stored(PIN_KEY)


def set_pinned(path, pinned):
    paths = [p for p in pinned_files() if p != path]
    recent_store().setValue(PIN_KEY, paths + [path] if pinned else paths)


def remove_recent(path):
    """Off the start page: out of the recent list and unpinned (the file itself is not touched)."""
    set_pinned(path, False)
    recent_store().setValue(KEY, [p for p in recent_files() if p != path])


def read_document(parent, path):
    """The Document of a GenBank / .dna / FASTA file (a multi-sequence FASTA asks which one),
    or None after telling the user why not."""
    path = Path(path)
    try:
        if path.suffix.lower() in FASTA_EXT:
            names = [n for n, _ in Fasta(str(path)).sequences()]
            if not names:
                raise OSError("no sequence in this FASTA file")
            name = names[0]
            if len(names) > 1:
                name, ok = QInputDialog.getItem(parent, "Which Sequence?", f"{path.name} holds {len(names)} sequences:",
                                                names, 0, False)
                if not ok:
                    return None
            return Document.from_fasta(str(path), name)
        return Document(str(path))
    except (OSError, ValueError) as e:
        QMessageBox.warning(parent, "Cannot Open File", f"{path}\n\n{e}")
        return None
