"""The registry of background processes (uikit.Process): what the status bar's pills are drawn from. No widget is built here: the
registry holds callbacks and a state, and says by a signal when anything moved."""
import pytest
import shiboken6
from PySide6.QtCore import QObject

import uikit
from uikit import Process


def _clear():
    for p in uikit.processes(after=-1):
        p.drop()


@pytest.fixture(autouse=True)
def _no_processes():
    """Each test starts, and leaves the registry, with no process listed."""
    _clear()
    yield
    _clear()


def _watch():
    count = []
    uikit.process_changes.changed.connect(lambda: count.append(1))
    return count


def test_15_46_a_process_is_listed_while_it_runs_and_reports_its_progress():
    count = _watch()
    p = Process("Match to UniProt")
    assert uikit.processes() == [p] and p.state == "running" and p.progress_text() == ""   # (no total: a busy bar)
    p.progress(3, 12)
    assert p.progress_text() == "3 of 12"
    p.progress(50, 200, percent=True)
    assert p.progress_text() == "25 %"
    p.drop()
    assert uikit.processes() == [] and len(count) >= 4   # (came, two moves, went)
    p.drop()   # (twice is harmless)


def test_15_47_cancel_calls_the_owners_callback_once_and_only_while_running():
    calls = []
    p = Process("Domains", cancel=lambda: calls.append("cancel"))
    p.cancel()
    p.cancel()
    assert calls == ["cancel"] and p.cancelled and p.state == "running"   # (it ends when the work stops, not when asked to)
    p.drop()
    assert Process("Align Folder").can_cancel is False   # (no callback: the pill has no Cancel)


def test_15_48_an_outcome_while_the_window_is_shown_runs_at_once_while_hidden_it_waits_for_a_click():
    shown = []
    p = Process("Find Similar Proteins", show=lambda: shown.append("show"), hide=lambda: shown.append("hide"))
    ran = []
    p.finish("choose", lambda: ran.append("now"))   # never hidden: as it was before the status bar had pills
    assert ran == ["now"] and uikit.processes() == []
    q = Process("Find Similar Proteins", show=lambda: shown.append("show"), hide=lambda: shown.append("hide"))
    q.hide()
    q.finish("choose", lambda: ran.append("click"))
    assert ran == ["now"] and q.state == "choose" and uikit.processes() == [q]   # (nothing popped up)
    q.show()   # a click: the stored outcome runs, once
    q.open()
    assert ran == ["now", "click"] and uikit.processes() == [] and shown == ["hide"]


def test_15_49_dismissing_a_finished_process_drops_its_outcome_and_a_cancelled_hidden_one_leaves_none():
    ran = []
    p = Process("Domains", hide=lambda: None, close=lambda: ran.append("window closed"))
    p.hide()
    p.finish("failed", lambda: ran.append("error text"))
    assert p.state == "failed" and Process.WAITING["failed"] == "Failed, click to see"
    p.dismiss()
    p.open()
    assert ran == ["window closed"] and uikit.processes() == []   # (the hidden window goes with it)
    ran.clear()
    q = Process("Domains", hide=lambda: None, cancel=lambda: None)
    q.hide()
    q.cancel()
    q.finish("done", lambda: ran.append("never"))   # (the user cancelled it from the pill: nothing to see)
    assert ran == [] and uikit.processes() == []


def test_15_50_closing_the_owner_cancels_its_processes_quietly_and_leaves_the_others():
    log = []
    tab, other = QObject(), QObject()
    mine = Process("Match to UniProt", tab, cancel=lambda: log.append("cancel"), close=lambda: log.append("window closed"))
    kept = Process("Update download", cancel=lambda: log.append("not this one"))
    theirs = Process("Domains", other)
    shiboken6.delete(tab)   # (the Protein tab closes)
    assert log == ["cancel", "window closed"] and mine.removed and uikit.processes() == [kept, theirs]
    mine.finish("done", lambda: log.append("late result"))   # the worker ends afterwards: nothing lands in a tab that is gone
    assert "late result" not in log


def test_15_51_a_job_with_no_window_shows_after_a_second_and_has_no_buttons():
    done = []
    uikit.in_background("Autosave", lambda: 1, done.append).join()
    assert uikit.processes(after=-1) == []
    p = Process("Optional tools check", plain=True)
    assert uikit.processes() == [] and uikit.processes(after=-1) == [p]   # (younger than a second: not shown yet)
    p.started -= uikit.SHOW_AFTER + 0.1
    assert uikit.processes() == [p] and not p.can_show and not p.can_cancel
    assert uikit.find_process("nothing") is None
    p.drop()


def test_15_52_a_tool_opened_again_finds_the_process_it_registered():
    p = Process("3D Structure: pUC19", key=("structure", "pUC19", "MKV"))
    assert uikit.find_process(("structure", "pUC19", "MKV")) is p
    assert uikit.find_process(("structure", "other", "MKV")) is None
    p.drop()
    assert uikit.find_process(("structure", "pUC19", "MKV")) is None
