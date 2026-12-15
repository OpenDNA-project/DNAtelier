"""Where the program keeps what it saves between sessions, all in one place. The folders are named after project.NAME, so a
rename of the program changes them here and nowhere else; copy_previous brings the data of the previous name along.

data_dir()   (Windows: %APPDATA%\\<NAME>, roams with the user's profile)
    settings.ini     the user's choices: tool_settings, one Param each
    window.ini       what the interface remembers (window size, column widths, last choices of dialogs): window_state("<group>")
    recent.ini       history (recent files, background genomes, the Terminal's commands): recent_store()
    primers.tsv, parts.tsv, enzyme_inventory.json, codon_usage/, genetic_codes/, autosave/      the user's own data
local_dir()  (Windows: %LOCALAPPDATA%\\<NAME>, stays on this computer; elsewhere the same folder as data_dir())
    genomes/, ncbi/, structures/, domains/     downloads, fetched again when missing (domains/: UniProt and InterPro answers, kept 30 days)
    update/, logs/, vendor/          the updater's downloads, the log, tools installed beside the program (ViennaRNA)
Secrets (API keys, logins) are in the system's keyring (secret_store), never here. DNATELIER_DATA_DIR puts all of it in one folder
(tests, a portable copy).
"""
import os
import shutil
from pathlib import Path

from PySide6.QtCore import QSettings, QStandardPaths

import project

ENV = "DNATELIER_DATA_DIR"
LOCAL = ("genomes", "ncbi", "structures", "domains", "update", "logs", "vendor")   # the folders of local_dir(); older versions kept them in data_dir()


def _folder(location):
    path = Path(os.environ.get(ENV) or QStandardPaths.writableLocation(location))
    path.mkdir(parents=True, exist_ok=True)
    return path


def data_dir():
    """The folder of the settings and the user's data (roaming on Windows)."""
    return _folder(QStandardPaths.AppDataLocation)


def local_dir():
    """The folder of downloads, logs and installed tools: large or of this computer only (not roaming on Windows)."""
    return _folder(QStandardPaths.AppLocalDataLocation)


def _ini(name):
    return QSettings(str(data_dir() / name), QSettings.IniFormat)


def settings_store():
    """settings.ini: the user's choices (read through tool_settings, never directly)."""
    return _ini("settings.ini")


def window_state(group=None):
    """window.ini: what the interface remembers between sessions that is not a choice (window size, column widths, the search
    bar's and dialogs' last choices, the updater's and the start page's dates), one group per part."""
    state = _ini("window.ini")
    if group:
        state.beginGroup(group)
    return state


def recent_store():
    """recent.ini: history (recent files, recent background genomes, the Terminal's commands)."""
    return _ini("recent.ini")


def copy_previous(new, previous, move=False):
    """Bring the folder of the program's previous name (beside `new`) to `new`, once: only while `new` does not exist. Copied (the
    old version keeps working) or, with `move`, moved (downloads: no second copy of a genome). Returns True when it did."""
    old = Path(new).with_name(previous)
    if Path(new).exists() or not old.is_dir():
        return False
    try:
        shutil.move(old, new) if move else shutil.copytree(old, new)
    except OSError:   # a half copy: the program starts with what arrived, and the old folder still holds the rest
        return False
    return True


def prepare():
    """At start, before anything reads or makes the folders: the previous name's folders come along (project.PREVIOUS_NAME), and
    the downloads, logs and tools an older version kept in data_dir() move to local_dir(). Nothing with DNATELIER_DATA_DIR."""
    if os.environ.get(ENV):
        return
    roaming = Path(QStandardPaths.writableLocation(QStandardPaths.AppDataLocation))
    local = Path(QStandardPaths.writableLocation(QStandardPaths.AppLocalDataLocation))
    if project.PREVIOUS_NAME:
        copy_previous(roaming, project.PREVIOUS_NAME)
        if local != roaming:
            copy_previous(local, project.PREVIOUS_NAME, move=True)
    if local == roaming:   # (macOS, Linux: one folder)
        return
    for name in LOCAL:
        if (roaming / name).is_dir() and not (local / name).exists():
            local.mkdir(parents=True, exist_ok=True)
            try:
                shutil.move(roaming / name, local / name)
            except OSError:   # in use (another copy running): it moves at a later start; meanwhile it is fetched again
                pass
