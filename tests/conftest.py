"""Shared test hooks."""
import os
import shutil
import sys
import tempfile
from pathlib import Path

import pytest

# Never the user's own settings folder, also when one test file is run alone: this run's settings go in a folder of its own.
# Each pytest-xdist worker too: they inherit the folder the main process made, and one worker's delete of window.ini while
# another has it open fails on Windows (the tests that failed only under `-n`).
_data = None
if "DNATELIER_DATA_DIR" not in os.environ or "PYTEST_XDIST_WORKER" in os.environ:
    _data = os.environ["DNATELIER_DATA_DIR"] = tempfile.mkdtemp(prefix="dnatelier_test_")

# The app modules the tests import (dnatelier_core, editor, search...) live in app/; every test folder shares this one entry.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "app"))

_status = 0


@pytest.fixture(autouse=True)
def _fresh_window_settings():
    """Each test starts with no remembered window size, View switches or column widths (window.ini): the windows remember
    those between sessions, and one test's choices must not become the next test's defaults."""
    try:
        from storage import data_dir
    except ImportError:   # a test that does not use the app
        yield
        return
    (data_dir() / "window.ini").unlink(missing_ok=True)
    import secret_store   # never the real keyring (the NCBI key...): this run's memory only
    keep, secret_store.keyring = secret_store.keyring, None
    secret_store._session.clear()
    yield
    secret_store.keyring = keep


def pytest_sessionfinish(session, exitstatus):
    """Let every background job finish before Python shuts down.

    Several tests leave work running in Qt's thread pool (primer matching on the 4.6 Mb genome, off-target searches, ...).
    A thread still inside the Rust core, or releasing Qt objects, while the interpreter tears down can crash the process.
    Waiting here (windows are left open on purpose: closing one can ask about unsaved changes) avoids that. (Neither gc.collect()
    nor processEvents() here: both run the destructors of the abandoned windows, which is what crashes, see pytest_unconfigure.)
    """
    global _status
    _status = int(exitstatus)
    try:
        from PySide6.QtCore import QThreadPool
    except ImportError:   # a machine without Qt: nothing to wait for
        return
    pool = QThreadPool.globalInstance()
    pool.waitForDone(60_000)   # at most a minute: a hung job must not hang the run for ever
    _remove_temporary_folders()


def _remove_temporary_folders():
    """This run's settings folder and its copies of the demo files (40 MB): `pytest_unconfigure` ends the process before any
    exit hook could."""
    samples = getattr(sys.modules.get("sample_files"), "_folder", None)
    for folder in (_data, samples):
        if folder:
            shutil.rmtree(folder, ignore_errors=True)


def pytest_unconfigure(config):
    """End the process by hand once pytest has printed its summary, keeping its exit status.

    The tests build many windows and never delete them. When the process then shuts down, Qt's teardown (in Python's
    finalisation, or in the DLL detach code at ExitProcess) ends in an access violation (exit code 0xC0000005 /
    0xC0000409) AFTER every test has passed, which fails a CI job with no traceback. Nothing the tests check
    happens during that teardown, so skipping it changes no result; it only stops a crash that is not a test failure from
    being reported as one. Only done when a Qt application was created.
    """
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        return
    if QApplication.instance() is None:
        return
    sys.stdout.flush()
    sys.stderr.flush()
    if sys.platform == "win32":
        # os._exit() still runs the DLLs' detach code (ExitProcess), which is where Qt crashes; TerminateProcess does not.
        import ctypes
        kernel32 = ctypes.windll.kernel32
        kernel32.GetCurrentProcess.restype = ctypes.c_void_p
        kernel32.TerminateProcess.argtypes = [ctypes.c_void_p, ctypes.c_uint]
        kernel32.TerminateProcess(kernel32.GetCurrentProcess(), _status)
    os._exit(_status)
