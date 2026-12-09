"""File tabs without a window: the bookkeeping of the files of one window, and that two open files share nothing."""

import os
import sys
import json
import subprocess
import time
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
APP = Path(__file__).resolve().parents[2] / "app"
sys.path.insert(0, str(APP))

from dnatelier_core import Document
from editor import Editor
from file_tabs import FileSet, file_rows
from single_instance import Listener, send_to_running
import sourcefiles


def page(path=None, unsaved=False):
    return SimpleNamespace(file_path=lambda: path, has_unsaved=lambda: unsaved)


def test_15_10_file_set_keeps_order_dedupes_and_picks_the_next_page_on_close(tmp_path):
    a, b, c = (tmp_path / n for n in ("a.gb", "b.gb", "c.gb"))
    for f in (a, b, c):
        f.write_text("")
    pa, pb, pc, untitled = page(a), page(b, unsaved=True), page(c), page(None, unsaved=True)
    files = FileSet()
    for p in (pa, pb, pc, untitled):
        files.add(p)
    assert files.current is untitled                                  # the last added is shown
    assert files.find(b) is pb and files.find(tmp_path / "x.gb") is None
    assert files.find(tmp_path / "sub" / ".." / "a.gb") is pa         # the same file, spelled another way
    assert files.find(str(c).upper()) is (pc if os.name == "nt" else None)   # case only matters on Windows
    assert files.unsaved() == [pb, untitled]
    files.move(0, 2)                                                  # drag a.gb to the third place
    assert files.pages == [pb, pc, pa, untitled]
    assert files.step(1) is pb and files.step(-1) is pa               # from the shown last page: round the end, and back one
    files.move(2, 0)
    assert files.close(untitled) is pc                                # the shown (last) page closes: the one to its left
    files.current = pb
    assert files.close(pb) is pc                                      # the shown page closes: the one that took its place
    assert files.close(pa) is pc                                      # another page closes: the shown one stays
    assert files.close(pc) is None and files.pages == []


def test_15_40_file_rows_filter_by_name_or_folder_sort_by_folder_and_give_sizes():
    """The lines of the Files panel and of the ▾ list: the files in tab order with their folder and size, or grouped by folder."""
    def p(path, title, lengths):
        return SimpleNamespace(file_path=lambda: path and Path(path), tab_title=lambda: title, record_lengths=lambda: lengths)
    b, a, u, c = (p("/lab/plasmids/pB.gb", "pB.gb", [5_386]), p("/lab/genomes/genome.fa", "genome.fa", [4_600_000, 2_100_000, 300]),
                  p(None, "● Untitled", [12]), p("/lab/plasmids/Alpha.dna", "● Alpha.dna", []))
    pages = [b, a, u, c]
    files = [line for line in file_rows(pages) if line[0] == "file"]
    assert [(x[1], x[2], x[3], x[4]) for x in files] == [
        (b, "pB.gb", str(Path("/lab/plasmids")), "5,386 bp"),
        (a, "genome.fa", str(Path("/lab/genomes")), "3 sequences · 6.7 Mb"),
        (u, "● Untitled", "", "12 bp"),
        (c, "● Alpha.dna", str(Path("/lab/plasmids")), "")]                   # (an empty page: no size)
    assert file_rows(pages)[0][0] == "file", "tab order has no headings"
    assert [x[1] for x in file_rows(pages, "PLASMIDS")] == [b, c], "in the folder"
    assert [x[1] for x in file_rows(pages, "LAB OME.F")] == [a], "every word, in the name or the folder, any case"
    assert [(x[0], x[1] if x[0] == "group" else x[2]) for x in file_rows(pages, sort="folder")] == [
        ("group", str(Path("/lab/genomes"))), ("file", "genome.fa"),
        ("group", str(Path("/lab/plasmids"))), ("file", "● Alpha.dna"), ("file", "pB.gb"),   # A to Z, the unsaved mark aside
        ("group", "Unsaved"), ("file", "● Untitled")]
    assert [x[0] for x in file_rows(pages, "pB", sort="folder")] == ["group", "file"], "a folder with no match has no heading"


def test_15_11_two_open_files_share_no_editor_state():
    one = Editor(Document.new_sequence("one", "ACGT" * 50, False), Path("one.gb"))
    two = Editor(Document.new_sequence("two", "TTTT" * 50, False), Path("two.gb"))
    before = two.version
    one.set_cursor(0)
    one.type_bases("GGGG")
    assert one.version > before and two.version == before
    assert one.length == 204 and two.length == 200
    assert (one.start, one.end) == (4, 4) and (two.start, two.end) == (0, 0)
    assert two.doc.sequence() == "TTTT" * 50


def test_15_12_a_second_launch_hands_its_files_to_the_running_program(tmp_path):
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    assert send_to_running(["x.gb"], timeout=200) is False, "nothing is running: the launch goes on to start the program"
    listener = Listener()
    assert listener.listening
    got = []
    listener.files.connect(got.append)
    files = [str(tmp_path / "a.gb"), str(tmp_path / "b c.gb"), "ünï.gb"]
    # the second launch is a process of its own, as in life (it waits for the answer, which this process's loop gives)
    code = ("import json, sys; sys.path.insert(0, sys.argv[1]); from PySide6.QtWidgets import QApplication; app = QApplication([]); "
            "import single_instance; sys.exit(0 if single_instance.send_to_running(json.loads(sys.argv[2]), 2000, 8000) else 1)")
    sender = subprocess.Popen([sys.executable, "-c", code, str(APP), json.dumps(files)])
    for _ in range(1000):
        app.processEvents()
        if sender.poll() is not None:
            break
        time.sleep(0.01)
    assert sender.wait(10) == 0
    assert got == [files], "every file arrives, in order, whatever the characters in the names"
    listener.server.close()


def test_15_29_a_recent_file_that_is_not_found_stays_listed_until_it_is_removed(tmp_path, monkeypatch):
    """A recent or pinned file that cannot be reached (deleted, or on a drive that is not connected) stays in the lists, shown
    with "(not found)"; opening it asks whether to remove it, and only Yes takes it off; a file that is there is not asked about."""
    here, gone = str(tmp_path / "here.gb"), str(tmp_path / "gone.gb")
    for f in (here, gone):
        Path(f).write_text("")
        sourcefiles.add_recent(f)
    sourcefiles.set_pinned(gone, True)
    Path(gone).unlink()
    assert sourcefiles.recent_files() == [gone, here] and sourcefiles.pinned_files() == [gone]
    assert [sourcefiles.shown_name(f) for f in (here, gone)] == ["here.gb", "gone.gb (not found)"]
    asked = []
    answer = sourcefiles.QMessageBox.No
    monkeypatch.setattr(sourcefiles.QMessageBox, "question", lambda parent, title, text: asked.append(text) or answer)
    assert sourcefiles.reachable(None, here) and not asked
    assert not sourcefiles.reachable(None, gone) and gone in asked[0]
    assert sourcefiles.recent_files() == [gone, here] and sourcefiles.pinned_files() == [gone]   # No: it stays
    answer = sourcefiles.QMessageBox.Yes
    assert not sourcefiles.reachable(None, gone)
    assert sourcefiles.recent_files() == [here] and sourcefiles.pinned_files() == []
