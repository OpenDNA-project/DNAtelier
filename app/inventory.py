"""The restriction enzymes the user has in the freezer (the Owned box of the Digest's enzyme list). Kept in the data
folder (enzyme_inventory.json), the same for every sequence; the display filter can show only these (enzymes.EnzymeFilter)."""
import json

from PySide6.QtCore import QObject, Signal

import fileio
from storage import data_dir


class _Notifier(QObject):
    changed = Signal()


notifier = _Notifier()
_owned = None


def _file():
    return data_dir() / "enzyme_inventory.json"


def owned():
    """The names of the enzymes in the inventory."""
    global _owned
    if _owned is None:
        try:
            _owned = set(json.loads(_file().read_text(encoding="utf-8")))
        except (OSError, ValueError, TypeError):
            _owned = set()
    return _owned


def set_owned(name, on):
    """Put an enzyme in / take it out of the inventory."""
    if on == (name in owned()):
        return
    (owned().add if on else owned().discard)(name)
    tmp = _file().with_name(_file().name + ".saving")   # then renamed over the file: a stop in the middle never leaves half a list
    try:
        tmp.write_text(json.dumps(sorted(owned())), encoding="utf-8")
        fileio.replace(tmp, _file())
    except OSError:
        pass   # shortcut: not saved this time; the tag still holds until the app closes
    finally:
        tmp.unlink(missing_ok=True)
    notifier.changed.emit()
