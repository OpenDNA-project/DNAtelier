"""Every test of this folder runs in a process of its own, offscreen.

A widget is built, shown and left behind; the rest of the suite leaves windows and background jobs of its own open (see tests/conftest.py,
`pytest_sessionfinish`), and showing one more window while those are still around crashes Qt. So the parent run only starts a child run of
the one test (the child has DNATELIER_WIDGET_CHILD set and runs it for real) and passes or fails with it."""
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


@pytest.hookimpl(tryfirst=True)
def pytest_pyfunc_call(pyfuncitem):
    if os.environ.get("DNATELIER_WIDGET_CHILD"):
        return None
    env = {**os.environ, "DNATELIER_WIDGET_CHILD": "1", "QT_QPA_PLATFORM": "offscreen"}
    run = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", pyfuncitem.nodeid],
                         cwd=ROOT, env=env, capture_output=True, text=True, timeout=170)
    if run.returncode:
        pytest.fail(run.stdout[-3000:] + run.stderr[-1000:], pytrace=False)
    return True
