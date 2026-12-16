"""DNAtelier main window: one file per window, shown in tabs of split panes where any
view or tool can go (see workspace.py).

Run:  python app/main.py [file.gb | file.dna | genome.fa]
"""
import os
import re
import sys
import time
from pathlib import Path

from PySide6 import __version__ as pyside_version
from PySide6.QtCore import QEvent, Qt, QTimer, QUrl, qVersion
from PySide6.QtGui import QAction, QActionGroup, QDesktopServices, QGuiApplication, QIcon, QKeySequence
from PySide6.QtWidgets import (
    QApplication, QCheckBox, QDialogButtonBox, QDockWidget, QFileDialog, QFormLayout, QFrame, QHBoxLayout, QInputDialog, QLabel,
    QLineEdit, QMainWindow, QMenu, QMessageBox, QPlainTextEdit, QDialog, QSizePolicy, QToolButton, QVBoxLayout, QWidget,
)

from dnatelier_core import Document, Fasta

from display_panel import DisplayPanel
from history_panel import HistoryPanel, side_panel_width
from editor import Editor, _PasteCleaner, clean_pasted, file_primer_features, stored_primers
from shortcuts import ShortcutsDialog
from sponsors import SponsorsDialog, show_at_startup, tip_of_the_day
from feature_dialog import edit_feature
from feature_table import FeatureTable, reverse_primer_dialog
from map_view import MapView
from primer_db import add_primers, db
from process_bar import ProcessBar
from perf import PerfWindow
from primer_panel import PrimerDialog, PrimerPanel, export_file, export_for_ordering, import_file, melting_temp
from assembly_panel import AssemblyPanel, RecombineeringPanel
from citations import CitationsDialog
from sourcefiles import add_recent, pinned_files, reachable, recent_files, shown_name
from codon_tools import RecodeDialog
import system_certs
import updater
import button_style
import exports
import icons
import image_export
import ncbi
from ncbi_dialog import GenomeDialog, NcbiDialog
import structure
from structure_dialog import StructureDialog
from structure_window import StructureTab
from search_bar import SearchBar
from range_boxes import RangeBoxes
import single_instance
import storage
from file_tabs import (UNSAVED, FileHost, FilesPanel, FileStrip, all_pages, files_mode, find_open, last_host, mode, open_in_tabs, set_files_mode,
                       show_page, usable_page, window_settings)
from genome_view import GenomeView
from uikit import InfoLabel
import feedback
import file_assoc
import tutorial
import setup_again
import project
import runner
import wip
import annotation
import color_dialog
import colors
import db_tabs
import go_to_sequence
import reference_picker
import records_list
from reference import is_fasta_file
import theme
import track_files
import track_hub
import track_import
import track_panel
from sequence_view import SequenceView
from terminal import Terminal
from checkup_panel import CANCEL_QUESTION, CheckupPanel
from workspace import DEFAULT as DEFAULT_LAYOUT, Workspace
from cas9 import Cas9Dialog
import tool_settings
import codon_dialog
from code_switch import CodeSwitch, shown as code_switch_shown
from tool_settings import SettingsDialog

import genetic_code
import fileio
import shutil
from file_history import FileHistory
import add_record
import autosave
from autosave import autosave_path
from add_record import AddRecordsDialog
import msa
import multigb
from uikit import ask, in_background, limit_tall_boxes, plural, run_busy, show_running

tool_settings.register_page(genetic_code.TOOL, codon_dialog.UsageBox)   # the codon usage line of the Genetic code page
tool_settings.register_page(colors.TOOL, color_dialog.KindList)   # the standard colour of each annotation type
tool_settings.register_page(annotation.TOOL, db_tabs.SourcesBox)   # the Features Database sources it searches


def show_theme(key):
    """Every window's Theme menu and panel icons show the theme `key`."""
    for w in all_pages():
        w.theme_actions[key].setChecked(True)
        w._paint_panel_icons()


def _follow_settings(tool):
    """A choice that is both on a Settings page and in a menu, changed on the page: the program and every window's menu follow."""
    if tool == tool_settings.VIEW:
        show_theme(theme.apply(theme.saved(), remember=False))
        mode.changed.emit()
    elif tool == genetic_code.FEATURES:
        for w in all_pages():
            w.keep_translation_action.setChecked(genetic_code.keep_translation())


tool_settings.notifier.changed.connect(_follow_settings)

OPEN_FILTER = ("Sequence files (*.gb *.gbk *.gbff *.genbank *.ape *.embl *.dna *.fa *.fasta *.fna *.fas *.dnatelier *.oDNA *.odp);;"
               "DNAtelier Project (*.dnatelier *.oDNA *.odp);;All files (*)")
TRACK_FILTER = ("Tracks (*.gff *.gff3 *.gtf *.bed *.bb *.bigbed *.bw *.bigwig *.bedgraph *.bg *.bdg *.wig *.vcf *.vcf.gz *.bam);;"
                "Alignments (*.bam);;Variants (*.vcf *.vcf.gz);;All files (*)")
# Formats the program reads and cannot write (a document is always written as GenBank): saving one goes through
# "Save As GenBank", so a file is never left holding a record its own format cannot describe.
READ_ONLY_EXT = {".dna", ".embl"}
AUTOSAVE_MS = 60_000
TIP_MS = 300_000   # the status bar shows another tip every 5 minutes


def parse_range(text, length, circular):
    """'101..200', '101-200', '101 to 200', '1,000..2,000' (1-based, both ends included) -> (start, end) for Editor.select;
    on a circular sequence an end below the start runs through the origin; one number N -> the cursor after base N.
    Raises ValueError with a sentence to show."""
    words = re.sub(r"(?<=\d),(?=\d{3}\b)", "", text.strip())   # thousands separators
    numbers = [int(n) for n in re.findall(r"\d+", words)]
    if not numbers or len(numbers) > 2 or re.search(r"[^\d\s.\-–—to]", words, re.I):
        raise ValueError(f"Type a stretch as 101..200 (or one base number), from 1 to {length:,}.")
    if any(n < 1 or n > length for n in numbers) and not (len(numbers) == 1 and numbers[0] == 0):
        raise ValueError(f"The sequence has {length:,} bp: use numbers from 1 to {length:,}.")
    if len(numbers) == 1:
        return numbers[0], numbers[0]
    a, b = numbers
    if b < a and circular:
        return a - 1, b + length   # through the origin
    a, b = sorted((a, b))
    return a - 1, b


def selection_range(start, end, length):
    """What the From / To boxes show for the selection [start, end): (first base, last base), 1-based and included; a selection
    through the origin of a circular sequence (end > length) has a last base below the first. (None, None): nothing selected."""
    if end <= start:
        return None, None
    return start + 1, end - length if end > length else end


def selection_name(name, start, end, length):
    """'name:101-200' for an exported selection, 1-based and included; through the origin the last base is below the first."""
    first, last = selection_range(start, end, length)
    return f"{name}:{first}-{last}"


def other_records_note(editor, picker_count):
    """' (only chr3: the other 23 sequences of genome.fa are not included)' when a one-sequence copy leaves records behind."""
    if editor.fasta_record and picker_count > 1:
        return (f" (only {editor.fasta_record}: the other {plural(picker_count - 1, 'sequence')} of {editor.path.name} "
                "are not included)")
    return ""


# One line for the menu items whose name does not say what they do (see MainWindow.__init__).
MENU_TIPS = {
    "Recombineering": "Design the primers and the fragment to edit a genome by lambda Red recombination",
    "Align Clipboard": "Align the sequence on the clipboard against the open file",
    "Recode CDS…": "Rewrite a CDS for a genetic code and the codons a host prefers, keeping the protein, and see it before and after",
    "Settings…": "Every tool's parameters, and the program's options",
    "Remove Tracks…": "Unload the tracks (annotations, signals, reads) loaded on this sequence",
    "Sequence File as New Chromosome…": "Add a file's sequence as another chromosome of the open file",
    "Background Genome from NCBI…": "Download a genome to check primers and guides against",
    "Track Hub (UCSC)…": "Load the tracks of a UCSC track hub",
    "Set Origin to Selection Start": "Rotate a circular sequence so that position 1 is the first selected base",
    "Copy Reverse Complement": "Copy the other strand of the selected bases",
    "Recolor Annotations by Type": "Give every feature the colour of its type",
    "Update /translation Now": "Recompute the /translation of every CDS from its own bases",
    "Reset View Tabs": "Put the tabs and panes back as a file first opens",
    "Display Filter (Side Panel)": "Choose which feature types the views draw",
    "Citations…": "The papers and tools DNAtelier relies on, to cite",
    "Run Setup Again…": "Redo the first-start choices",
    "File Associations…": "Choose which file types open with DNAtelier",
    "Self-Test…": "Check that the program's calculations still give the expected answers",
    "Performance Timings…": "How long the slow steps took in this session",
    "Copy Diagnostics": "Copy the versions and the last log lines, to paste in a bug report",
    "NCBI Submission (.fsa + .tbl for table2asn)…": "The two files NCBI's table2asn needs to submit this sequence",
    "For Ordering (IDT Plate, CSV)…": "The primers as a plate sheet to upload to IDT",
    "Image of the Current Tab (SVG, PNG, TIFF)…": "Save what the current tab shows as a picture",
}


class MainWindow(QMainWindow):
    """One file's page: everything of one open file, in a window (a FileHost) of its own or shared with other pages. Nothing here
    is shared with another page."""
    is_file_page = True   # (file_tabs.page_of finds the page a widget is in by this)

    def __init__(self):
        super().__init__()
        self._typing_range = False
        self.host = None   # the FileHost this page is in (set by FileHost.add_page)
        self.editor = None
        self.workspace = None
        self.file_history = FileHistory()   # the order of the edits across the records of a multi-record file
        self.record_docs = {}        # records of the open multi-record file that are not shown, kept in memory with their edits
        self.record_views = {}       # and where each was: record name -> (selection start, end, the map's zoom), put back on returning to it
        self.autosave_file = None    # recovery copy we wrote (deleted after save/close)
        self.autosaved_version = None
        self._autosaving = None      # the thread writing a recovery copy, if one is
        self._autosave_gen = 0       # counts _drop_autosave: a copy whose writing began before one is not wanted
        self.hint = QLabel("Open a GenBank or .dna file (Ctrl+O)", alignment=Qt.AlignCenter)
        self.setCentralWidget(self.hint)
        # The Assembly panel is a tab (opened from Tools > Assembly only); `tool_host` holds it while no file is open.
        self.assembly, self.recombineering, self.tool_host = None, None, None
        self.tool_tabs = {}   # title -> widget of the tabs that are tools (Assembly, the databases): kept when their tab closes
        self.status = QLabel()
        # The background processes (uikit.Process: lookups, downloads, the analyses running for over a second) as pills at the right end,
        # before the selection readout; the grey tip at the left gives way while any shows.
        self.process_bar = ProcessBar()
        self.statusBar().addPermanentWidget(self.process_bar)
        # permanent: the selection readout stays while a message (saved, searched...) is shown, instead of being hidden by it
        self.statusBar().addPermanentWidget(self.status)
        # A tip in grey at the left of the status bar (hidden while a message is shown), a new one every TIP_MS. It takes the room
        # the selection readout leaves and is cut short with "…" there (the whole tip in its tooltip), never pushing the readout off.
        self.tip_n = 0
        self.tip_label = InfoLabel()
        self.tip_label.setStyleSheet("color: gray")
        self.statusBar().addWidget(self.tip_label, 1)
        # Qt hides the tip under a message only when the tip is visible: a message that reached a file tab in the background left
        # both drawn on top of each other once that tab was shown. Follow the message itself (and the pills) instead.
        self.statusBar().messageChanged.connect(self._place_tip)
        self.process_bar.shown.connect(self._place_tip)
        self._place_tip()
        self.next_tip()
        self.tip_timer = QTimer(self, interval=TIP_MS, timeout=self.next_tip)
        self.tip_timer.start()
        # Display filter in a side panel (its content is made per document, in show_document).
        self.display_dock = QDockWidget("Display", self, objectName="display")
        self.display_dock.setWidget(QLabel())
        self._fix_to_the_right(self.display_dock)
        self.addDockWidget(Qt.RightDockWidgetArea, self.display_dock)
        self.display_dock.hide()  # folded away until the Filters button opens it
        # History of changes: same place as the filters, one or the other.
        self.history_dock = QDockWidget("History", self, objectName="history")
        self.history_dock.setWidget(QLabel())
        self._fix_to_the_right(self.history_dock)
        self.addDockWidget(Qt.RightDockWidgetArea, self.history_dock)
        self.history_dock.hide()
        # The files of the window (View > Open Files > In a Side Panel), same place again: open or closed for the window (FileHost.files_open).
        self.files_dock = QDockWidget("Files", self, objectName="files")
        self.files_panel = FilesPanel(self)
        self.files_dock.setWidget(self.files_panel)
        self._fix_to_the_right(self.files_dock)
        self.addDockWidget(Qt.RightDockWidgetArea, self.files_dock)
        self.files_dock.hide()
        self.display_dock.visibilityChanged.connect(lambda on: on and self._side_panel_opened(self.history_dock))
        self.history_dock.visibilityChanged.connect(lambda on: on and self._side_panel_opened(self.display_dock))
        self._menus()
        self._order_menus()
        for menu in self.menuBar().findChildren(QMenu):   # the tooltips written on menu items (what an item does) are shown
            menu.setToolTipsVisible(True)
            for a in menu.actions():   # (a tip written where the item is made wins; the Assembly methods are left as they are)
                if a.toolTip() == a.text().replace("&", "") and not menu.title().endswith("Assembly"):
                    a.setToolTip(MENU_TIPS.get(a.text().replace("&", ""), a.toolTip()))
        self.setAcceptDrops(True)
        self._update_title()
        self._restore_view_switches()
        self.autosave_timer = QTimer(self, interval=AUTOSAVE_MS, timeout=self.autosave)
        self.autosave_timer.start()

    # ---- what the program remembers between sessions: the window's size and place (file_tabs.FileHost), the View switches. Not the
    # tabs (a file always opens with the standard ones, unless it is a project), not which side panel was open, and no side panel
    # width (fixed).
    VIEW_SWITCHES = ("enzymes_action", "translation_action", "complement_action", "cds_only_action")

    def _restore_view_switches(self):
        s = window_settings()
        for name in self.VIEW_SWITCHES:
            a = getattr(self, name)
            saved = s.value(f"view/{name}")
            if saved is not None:
                a.setChecked(str(saved).lower() == "true")
            a.toggled.connect(lambda on, name=name: window_settings().setValue(f"view/{name}", on))

    def _side_panel_opened(self, other):
        """Filters or History opened: the other one and the Files panel close (one side panel at a time)."""
        other.hide()
        if self.host is not None and self.isVisible():
            self.host.set_files_open(False)

    def show_files_panel(self, on, count, panel):
        """FileHost.sync: the Files panel open or closed, its button "Files (n)", shown only when the files are in the side panel."""
        if on:
            self.display_dock.hide()
            self.history_dock.hide()
        self.files_dock.setVisible(on)
        self.files_action.setChecked(on)
        self.files_action.setEnabled(panel)
        self.files_action.setIconText(f"Files ({count})")
        self.files_button.setVisible(panel)

    @staticmethod
    def _fix_to_the_right(dock):
        """A side panel that is always on the right: no title bar (no heading, no float / close buttons) and it cannot be moved; the
        toolbar's button (or its shortcut) opens and closes it. (Closable stays: with no feature at all Qt's toggle action cannot
        show the panel.) Every side panel has the same fixed width, the History panel's (side_panel_width): it cannot be dragged
        wider, and no content (the enzyme criteria unfolded, a long feature type...) can push it to half the window."""
        dock.setFeatures(QDockWidget.DockWidgetClosable)
        dock.setTitleBarWidget(QWidget())
        dock.setFixedWidth(side_panel_width())

    MENU_ORDER = ("&File", "&Edit", "&View", "&Import", "E&xport", "Fea&ture", "&Primers", "Data&bases", "T&ools", "&Help")

    def _order_menus(self):
        """The menu bar in the usual order: File, Edit, View first (where every program has them), then this program's own
        menus, Help last. The menus are built in the order their code needs; they are only moved here."""
        bar = self.menuBar()
        by_text = {a.text(): a for a in bar.actions()}
        for text in self.MENU_ORDER:
            a = by_text.pop(text, None)
            if a is not None:
                bar.removeAction(a)
                bar.addAction(a)
        help_action = bar.actions()[-1]
        for a in by_text.values():   # (a menu not named above goes just before Help)
            bar.removeAction(a)
            bar.insertAction(help_action, a)

    def _menus(self):
        self.doc_actions = []  # enabled once a document is open

        self.hidden_actions = []   # in no menu, only on a key (the shortcuts dialog lists them)

        def action(menu, text, shortcut, slot, checkable=False, checked=False):
            """An action of `menu`; with menu None, one that is only on its key."""
            a = QAction(text, self, shortcut=shortcut or QKeySequence(), triggered=slot,
                        checkable=checkable, checked=checked)
            if menu is None:
                self.addAction(a)
                self.hidden_actions.append(a)
            else:
                menu.addAction(a)
            self.doc_actions.append(a)
            return a

        file = self.menuBar().addMenu("&File")
        file.addAction(QAction("&New…", self, shortcut=QKeySequence.New, triggered=self.new_file))
        file.addAction(QAction("&Open…", self, shortcut=QKeySequence.Open, triggered=self.choose_file))
        file.aboutToShow.connect(lambda: self.remove_tracks_action.setEnabled(
            self.editor is not None and bool(self.editor.loaded())))   # greyed with nothing loaded
        self.recent_menu = file.addMenu("Open &Recent")   # the start page's list: pinned first, then newest; filled when opened
        self.recent_menu.aboutToShow.connect(self._fill_recent_menu)
        self._fill_recent_menu()
        action(file, "&Save", QKeySequence.Save, self.save)
        save_as = action(file, "Save &as…", None, self.save_as)
        action(file, "Save as &Project (.dnatelier)…", None, self.save_project_as)
        # QKeySequence.SaveAs has no key on Windows: Ctrl+Shift+S everywhere (once, where the platform's own is the same)
        save_as.setShortcuts(list(dict.fromkeys([*QKeySequence.keyBindings(QKeySequence.SaveAs), QKeySequence("Ctrl+Shift+S")])))
        file.addSeparator()
        self.remove_tracks_action = action(file, "Remove &Tracks…", None, self.remove_tracks)
        file.addSeparator()
        # Files in tabs: Ctrl+W closes the tab and Ctrl+Shift+W the window; else Ctrl+W closes the window (see file_mode_changed)
        self.close_tab_action = QAction("Close &Tab", self, triggered=lambda: self.host.close_page(self))
        file.addAction(self.close_tab_action)
        self.close_window_action = QAction("&Close Window", self, triggered=lambda: self.window().close())   # (the window is the host: closing the page alone would only hide it)
        file.addAction(self.close_window_action)
        file.addAction(QAction("&Quit", self, shortcut=QKeySequence.Quit, triggered=QApplication.closeAllWindows))   # every window, each asking about its own unsaved changes

        # Import: by what the file holds. Tracks (annotations, signals, variants, reads) need an open sequence (greyed until then).
        imp = self.menuBar().addMenu("&Import")
        dna = imp.addMenu("&DNA")
        dna.addAction(QAction("&Sequence File (GenBank, .dna, FASTA, Project)…", self, triggered=self.choose_file))
        action(dna, "Sequence File as New &Chromosome…", None, lambda: self.import_as_chromosome())
        dna.addAction(QAction("From &NCBI (Nucleotide)…", self, triggered=self.import_ncbi))
        dna.addAction(QAction("&Background Genome from NCBI…", self, triggered=self.import_genome))
        tracks = imp.addMenu("&Tracks")
        action(tracks, "&Track File (GFF, GTF, BED, bigWig, bedGraph, VCF, BAM)…", None, lambda: self.load_tracks(TRACK_FILTER))
        action(tracks, "Track &Hub (UCSC)…", None, self.import_hub)
        proteins = imp.addMenu("&Proteins")
        proteins.addAction(wip.mark_action(QAction("Protein &FASTA (3D Structure)…", self, triggered=self.import_protein), "protein"))
        proteins.addAction(wip.mark_action(QAction("From &NCBI (Protein)…", self, triggered=lambda: self.import_ncbi("Protein")),
                                           "protein"))
        proteins.addAction(QAction("&Structure File (PDB, mmCIF)…", self, triggered=self.import_structure))
        primer_import = imp.addMenu("P&rimers")
        primer_import.addAction(QAction("Primer &List (TSV, CSV, FASTA)…", self, triggered=lambda: import_file(self, self.editor)))

        # Export: each kind greyed while there is nothing of it (see _update_export_menu).
        exp = self.menuBar().addMenu("E&xport")
        self.export_whole = exp.addMenu("&Whole File")
        self.export_whole.addAction(QAction("&GenBank (.gb)…", self, triggered=lambda: self.export_text(
            "Export GenBank", "gb", "GenBank (*.gb *.gbk)", "genbank")))
        self.export_whole.addAction(QAction("DNAtelier &Project (.dnatelier: Tracks, Alignments, Display)…", self,
                                            triggered=self.export_project))
        self.export_whole.addAction(QAction("NCBI &Submission (.fsa + .tbl for table2asn)…", self,
                                            triggered=self.export_submission))
        self.export_dna = exp.addMenu("&DNA")
        self.export_dna.addAction(QAction("&FASTA…", self, triggered=lambda: self.export_text(
            "Export FASTA", "fasta", "FASTA (*.fasta *.fa *.fna)", "fasta")))
        self.export_selection = QAction("FASTA of the &Selection…", self, triggered=self.export_selected)
        self.export_dna.addAction(self.export_selection)
        self.export_dna.addAction(QAction("&Plain Text (Bases Only)…", self, triggered=self.export_plain))
        self.export_features = exp.addMenu("&Features")
        self.export_features.addAction(QAction("&GFF3…", self, triggered=lambda: self.export_text(
            "Export features", "gff3", "GFF3 (*.gff3 *.gff)", "gff3")))
        self.export_features.addAction(QAction("&BED…", self, triggered=lambda: self.export_text(
            "Export features", "bed", "BED (*.bed)", "bed")))
        self.export_features.addAction(QAction("NCBI Feature &Table (.tbl)…", self, triggered=lambda: self.export_text(
            "Export feature table", "tbl", "NCBI feature table (*.tbl)", "tbl")))
        self.export_protein = exp.addMenu("&Protein")
        self.export_cds = QAction("&CDS Translations (FASTA)…", self, triggered=lambda: self.export_text(
            "Export proteins", "faa", "Protein FASTA (*.faa *.fasta)", "proteins"))
        self.export_protein.addAction(self.export_cds)
        self.export_translation = QAction("&Translation of the Selection (FASTA)…", self, triggered=self.export_translated)
        self.export_protein.addAction(self.export_translation)
        self.export_alignments = exp.addMenu("&Alignments (SAM)")   # one entry per loaded BAM, made when shown
        self.export_primers = exp.addMenu("P&rimers")
        self.export_primers.addAction(QAction("Primer &Database (TSV, CSV, FASTA)…", self, triggered=self.export_primer_db))
        self.export_primers.addAction(QAction("For &Ordering (IDT Plate, CSV)…", self, triggered=self.export_primers_for_ordering))
        exp.addSeparator()
        self.export_image = QAction("&Image of the Current Tab (SVG, PNG, TIFF)…", self, triggered=self.export_tab_image)
        exp.addAction(self.export_image)
        exp.aboutToShow.connect(self._update_export_menu)

        edit = self.menuBar().addMenu("&Edit")
        self.undo_action = action(edit, "&Undo", QKeySequence.Undo, self.undo)
        self.redo_action = action(edit, "&Redo", QKeySequence.Redo, self.redo)
        edit.addSeparator()
        # Cut / Copy / Paste / Select All act on whatever has the keyboard focus (a text field, a table, the sequence). Their keys
        # are only shown here (menu-wide shortcut context): the focused widget keeps handling them itself, as before.
        for text, key, verb in (("Cu&t", QKeySequence.Cut, "cut"), ("&Copy", QKeySequence.Copy, "copy"),
                                ("&Paste", QKeySequence.Paste, "paste"), ("Select &All", QKeySequence.SelectAll, "select_all")):
            a = QAction(text, self, shortcut=key, triggered=lambda _=False, verb=verb: self.clipboard_action(verb))
            a.setShortcutContext(Qt.WidgetShortcut)
            edit.addAction(a)
        action(edit, "Copy Re&verse Complement", "Ctrl+Shift+C", self.copy_reverse_complement)
        self.circular_action = action(edit, "C&ircular Sequence", None, self.set_circular, True)
        action(edit, "Set &Origin to Selection Start", None, self.set_origin_to_selection)
        # The toolbar has the padlock (Lock DNA), the search box (Find) and the range box (Go to); their keys stay.
        self.lock_action = action(None, "Lock DNA", "Ctrl+Shift+L", self.set_dna_locked, True)
        action(None, "Find", QKeySequence.Find, self.focus_find)
        # F3 / Shift+F3 on every platform: the standard Find Next of macOS and GNOME is Ctrl+G, which is Go to Position here
        # (and Find Previous would be Ctrl+Shift+G, the Alignment view): two actions on one key, neither would fire
        action(None, "Find Next", "F3", self.find_next)
        action(None, "Find Previous", "Shift+F3", self.find_previous)
        action(None, "Go to Position", "Ctrl+G", self.go_to)

        feature = self.menuBar().addMenu("Fea&ture")
        action(feature, "&New Feature from Selection…", "Ctrl+T", lambda: edit_feature(self, self.editor))
        action(None, "Edit Feature", "Ctrl+E", self.edit_current_feature)   # (also on the right-click menu of a feature)
        action(feature, "&Detect Common Features", "Ctrl+Shift+A", lambda: self.open_pane("Detect Features"))
        feature.addSeparator()
        action(feature, "&Recolor Annotations by Type", None, lambda: self.statusBar().showMessage(
            f"{plural(self.editor.recolor_by_type(), 'annotation')} recolored (Ctrl+Z undoes it).", 5000))
        feature.addSeparator()
        # The /translation qualifier of CDSs: refreshed when a GenBank file is saved (never by autosave), or on demand.
        # The switch is not a document action: it is a persistent preference and can be changed with no file open.
        self.keep_translation_action = QAction("&Keep /translation Up to Date", self, checkable=True,
                                               checked=genetic_code.keep_translation(), triggered=genetic_code.set_keep_translation)
        self.keep_translation_action.setToolTip("When a GenBank file is saved, recompute the /translation of every CDS that has one "
                                                "from its own bases, /codon_start and /transl_table.")
        feature.addAction(self.keep_translation_action)
        action(feature, "Update /&translation Now", None, self.update_translations)

        primers = self.menuBar().addMenu("&Primers")
        action(primers, "&New Primer…", "Ctrl+Shift+P", lambda: PrimerDialog(self, self.editor).exec())
        # the two of the right-click menu on selected bases (Add Primer F / R), on keys
        action(primers, "New Primer (&Forward) from Selection", "Ctrl+R", lambda: PrimerDialog(self, self.editor).exec())
        action(primers, "New Primer (&Reverse) from Selection", "Ctrl+Shift+R", lambda: reverse_primer_dialog(self, self.editor).exec())
        primers.addAction(QAction("Primer &Database…", self, triggered=lambda: db_tabs.open_tab(self, db_tabs.PRIMERS)))
        action(primers, "&Options…", None, self.primer_options)

        # Each database opens as a tab of this window (db_tabs.py); none needs an open file.
        databases = self.menuBar().addMenu("Data&bases")
        for label, key in db_tabs.MENU:
            databases.addAction(QAction(label, self, shortcut="Ctrl+Shift+D" if key == db_tabs.PRIMERS else QKeySequence(),
                                        triggered=lambda _=False, key=key: db_tabs.open_tab(self, key)))

        # Tools, by job: design, analyse, codons; Settings last. The tools of a pane's picker (Spacer Finder, Local Align, Digest,
        # Detect Features, Detect ORFs, Plasmid Checkup) open from there only; two keep their keys, opening them in a pane.
        tools = self.menuBar().addMenu("T&ools")
        assembly = tools.addMenu("&Assembly")   # needs no open file; hovering lists the methods
        for m in AssemblyPanel.METHODS:
            assembly.addAction(QAction(m, self, triggered=lambda _=False, m=m: self.show_assembly(m)))
        tools.addAction(QAction("&Recombineering", self, triggered=self.show_recombineering))
        tools.addSeparator()
        action(tools, "Align &Clipboard", None, self.align_clipboard)
        action(None, "Local Align", "Ctrl+Shift+B", lambda: self.open_pane("Local Align"))
        tools.addSeparator()
        action(tools, "Recode C&DS…", None, lambda: RecodeDialog(self, self.editor).exec())
        tools.addSeparator()
        tools.addAction(QAction("&Settings…", self, triggered=lambda: self.open_settings()))

        view = self.menuBar().addMenu("&View")
        # Restriction sites, the 3-frame translation and the Alignment view are not in the menu (the display filter and the view
        # tabs have them); the switches stay as actions that carry the state, and two keep their keys.
        self.enzymes_action = action(None, "Restriction Sites", None,
                                     lambda on: self.editor.set_display(enzymes=on), True, False)  # off by default
        self.translation_action = action(None, "3-Frame Translation", "Ctrl+Shift+T",
                                         lambda on: self.editor.set_display(translation=on), True)
        self.genome_action = action(None, "Alignment View", "Ctrl+Shift+G", self.set_genome_visible, True)
        action(None, "Next Sequence of the File", "Alt+Down", lambda: self.step_sequence(1))
        action(None, "Previous Sequence of the File", "Alt+Up", lambda: self.step_sequence(-1))
        action(None, "Go to Sequence…", "Ctrl+K", self.go_to_sequence)
        self.complement_action = action(view, "&Complementary Strand", None,
                                        lambda on: self.editor.set_display(complement=on), True, True)   # off: the top strand alone
        filter_action = self.display_dock.toggleViewAction()  # checked while the panel is shown
        filter_action.setText("&Display Filter (Side Panel)")
        filter_action.setShortcut("Ctrl+Shift+F")
        view.addAction(filter_action)
        view.addSeparator()
        self.cds_only_action = action(view, "Hide Gene Arrow When Its CDS Is A&lone", None,
                                      lambda on: self.editor.set_display(cds_only=on), True, True)
        self.cds_only_action.setToolTip("A gene at exactly the bases of a CDS (the usual NCBI gene + CDS pair) is hidden: the CDS is shown alone, in every view")
        view.addSeparator()
        themes = QActionGroup(self)
        self.theme_menu = theme_menu = view.addMenu("Th&eme")
        self.theme_actions = {}
        for key, (label, _) in theme.THEMES.items():
            a = QAction(label, self, checkable=True, checked=key == theme.saved())
            a.triggered.connect(lambda _checked=False, key=key: self.set_theme(key))
            themes.addAction(a)
            theme_menu.addAction(a)
            self.theme_actions[key] = a
        action(view, "Reset &View Tabs", None, self.reset_layout)
        view.addSeparator()
        # One choice for the program: a file opens as a tab of the window, in the window listed in the Files side panel, or in a
        # window of its own (also on Settings > Interface).
        open_files = view.addMenu("&Open Files")
        group = QActionGroup(self)
        self.files_mode_actions = {}
        for key, text in (("tabs", "In &Tabs"), ("panel", "In a &Side Panel"), ("windows", "In &Windows of Their Own")):
            a = QAction(text, self, checkable=True, checked=files_mode() == key, triggered=lambda on, key=key: set_files_mode(key))
            group.addAction(a)
            open_files.addAction(a)
            self.files_mode_actions[key] = a
        mode.changed.connect(self._show_files_mode)   # a bound method, never a lambda: dropped when this page is deleted
        # Between the file tabs: Ctrl+Tab / Ctrl+Shift+Tab and Ctrl+1..9 (only while there are two or more, so with one file Ctrl+Tab
        # still goes to the view tabs as before).
        self.file_tab_keys = []
        moves = [("Ctrl+Tab", lambda: self.host.cycle(1)), ("Ctrl+Shift+Tab", lambda: self.host.cycle(-1))]
        moves += [(f"Ctrl+{n}", lambda _=False, n=n: self.host.jump(n)) for n in range(1, 10)]
        for key, move in moves:
            a = QAction(self, shortcut=key, triggered=move)
            self.addAction(a)
            self.file_tab_keys.append(a)

        help_menu = self.menuBar().addMenu("&Help")
        help_menu.addAction(QAction("&Keyboard Shortcuts…", self, shortcut="F1",
                                    triggered=lambda: ShortcutsDialog(self).exec()))
        help_menu.addAction(QAction("&Citations…", self, triggered=lambda: CitationsDialog(self).exec()))
        help_menu.addAction(QAction("&About and Licence…", self, triggered=self.about))
        help_menu.addAction(QAction("&Tutorial", self, triggered=lambda: tutorial.open_tutorial(self)))
        help_menu.addAction(QAction("&Welcome…", self, triggered=lambda: SponsorsDialog(self).exec()))
        help_menu.addAction(QAction("&Website", self, triggered=lambda: QDesktopServices.openUrl(QUrl(project.WEBSITE_URL))))
        help_menu.addSeparator()
        help_menu.addAction(QAction("&Report a Problem…", self, triggered=lambda: feedback.open_report("bug")))
        help_menu.addAction(QAction("Request a &Feature…", self, triggered=lambda: feedback.open_feature()))
        # what helps find a problem, together and out of the way: the log, the diagnostics, the self-test, the timings
        trouble = help_menu.addMenu("&Troubleshooting")
        trouble.addAction(QAction("Open &Log Folder", self, triggered=lambda: feedback.open_log_folder()))
        trouble.addAction(QAction("Copy &Diagnostics", self, triggered=self.copy_diagnostics))
        trouble.addSeparator()
        trouble.addAction(QAction("&Self-Test…", self, triggered=self.show_self_test))
        trouble.addAction(QAction("&Performance Timings…", self, triggered=self.show_timings))
        help_menu.addSeparator()
        help_menu.addAction(QAction("Check for &Updates…", self, triggered=lambda: updater.check_now(self, **self.update_hooks())))
        help_menu.addAction(QAction("File Ass&ociations…", self, triggered=lambda: file_assoc.show_manage_dialog(self)))
        help_menu.addAction(QAction("Run &Setup Again…", self, triggered=lambda: setup_again.run(self)))

        self.search_bar = SearchBar(self)
        self.find_box = self.search_bar.box
        toolbar = self.addToolBar("Find")
        toolbar.setMovable(False)
        # First, so it never falls into the overflow (») of a narrow window. Pressed: the bases cannot change (typing, paste,
        # delete, undo of a base edit...); features and the rest still can.
        self.lock_action.setToolTip("Lock the DNA: the bases cannot be changed (features, primers and the rest still can)")
        self.lock_action.setIconText("DNA")
        self._show_lock(False)
        toolbar.addAction(self.lock_action)
        toolbar.widgetForAction(self.lock_action).setToolButtonStyle(Qt.ToolButtonTextBesideIcon)   # a padlock, then "DNA"
        # The sequence's own two switches side by side, first: locked or not, circular or linear. (Anything that has to fall
        # into the overflow (») of a narrow window comes from the end: the side panels, which also have their shortcuts.)
        self.circular_action.setIconText("Circular")  # pressed = circular; unpress to make linear
        self.circular_action.setToolTip("Circular sequence (unpress to make it linear at a chosen base)")
        toolbar.addAction(self.circular_action)
        toolbar.addSeparator()
        # The file tabs take the room that is left, which keeps the search box at the right; with files in windows of their own
        # the strip is hidden and the room stays (the search box does not move).
        self.file_strip = FileStrip(self)
        strip_area = QWidget()
        QHBoxLayout(strip_area).addWidget(self.file_strip)
        strip_area.layout().setContentsMargins(6, 0, 6, 0)
        strip_area.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Preferred)
        toolbar.addWidget(strip_area)
        self.file_strip.hide()
        toolbar.addWidget(self.search_bar)
        self.doc_actions.append(self.search_bar)
        # One box selects a stretch: "101..200" (1-based, both included; on a circular sequence "3700..50" runs through the
        # origin), or one number for the cursor after that base. It takes the room two number boxes and a button took.
        self.range_box = RangeBoxes()
        self.range_box.edited.connect(self._range_edited)
        self.range_box.submitted.connect(self.select_range)
        toolbar.addWidget(self.range_box)
        self.doc_actions.append(self.range_box)
        # Everything else is in the second row, at the right end of the view tabs (the Workspace's corner, left of the quick
        # filters): the genetic code in use, the background genome the primers (and spacers) are checked against, the side panels
        # (Filters, History: flat one-colour icons, icons.py) and, for a multi-sequence FASTA, which sequence is open.
        self.row2 = QWidget()
        self.row2.setAutoFillBackground(True)   # else a white patch (a stale paint behind the transparent Filters button) shows on screen
        row2 = QHBoxLayout(self.row2)
        row2.setContentsMargins(0, 0, 0, 0)
        row2.setSpacing(6)
        def labelled(text, *widgets):
            """A label then its widgets, in one box (so they show and hide together)."""
            box = QWidget()
            lay = QHBoxLayout(box)
            lay.setContentsMargins(0, 0, 0, 0)
            lay.setSpacing(4)
            for w in (QLabel(text), *widgets):
                lay.addWidget(w)
            return box

        def line():
            return QFrame(frameShape=QFrame.VLine, frameShadow=QFrame.Sunken)

        # The genetic code in use, a click away (hidden by Tools > Settings > General > Genetic code).
        self.code_switch = CodeSwitch(self)
        self.code_switch.manage.connect(lambda: codon_dialog.CodonDialog(self).exec())
        self.code_group = labelled("Genetic code:", self.code_switch, line())
        row2.addWidget(self.code_group)
        self._show_code_switch()
        tool_settings.notifier.changed.connect(self._code_setting_changed)   # (bound method: see _show_files_mode)
        self.reference_picker = reference_picker.ReferencePicker(self)
        self.reference_picker.changed.connect(lambda: self.editor is not None and self.primer_options_changed())
        row2.addWidget(labelled("Background genome:", self.reference_picker, line()))
        # The side panel folds away to the window's edge; these buttons (or Ctrl+Shift+F, Ctrl+H) open it.
        filters = self.display_dock.toggleViewAction()
        filters.setIconText("Filters")
        filters.setToolTip("Display filter: what the views show (Ctrl+Shift+F)")
        history = self.history_dock.toggleViewAction()
        history.setText("&History (Side Panel)")
        history.setIconText("History")
        history.setToolTip("History of the changes (Ctrl+H)")
        history.setShortcut("Ctrl+H")
        view.addAction(history)
        self.files_action = QAction("&Files (Side Panel)", self, checkable=True, shortcut="Ctrl+Shift+E", iconText="Files (1)",
                                    toolTip="The files of this window (Ctrl+Shift+E)", enabled=False,
                                    triggered=lambda on: self.host is not None and self.host.set_files_open(on))
        view.addAction(self.files_action)
        for panel in (filters, history, self.files_action):   # (the side panels side by side, one group)
            button = QToolButton(autoRaise=True, toolButtonStyle=Qt.ToolButtonTextBesideIcon)   # the icon, then "Filters" / "History"
            button.setDefaultAction(panel)
            row2.addWidget(button)
            if panel is self.files_action:
                self.files_button = button
                button.setVisible(False)   # (only when the files are in the side panel: FileHost.sync)
        # (Light / Dark / System is View > Theme: chosen once, it does not need room in the toolbar)
        self.panel_actions = (filters, history)
        self._paint_panel_icons()
        for a in self.doc_actions:
            a.setEnabled(False)

    # ---- files ---------------------------------------------------------------------
    def new_file(self):
        """File → New: a name, optionally pasted bases, circular or not. Opens here if this
        window is empty, else in a new window. Save asks where to write it."""
        dialog = QDialog(self)
        dialog.setWindowTitle("New Sequence")
        name = QLineEdit("New sequence", maxLength=100)
        bases = QPlainTextEdit(placeholderText="Paste bases here (optional; numbers, spaces and FASTA headers are removed)")
        _PasteCleaner(bases, clean_pasted)
        circular = QCheckBox("Circular (plasmid)", checked=True)
        problem = QLabel(wordWrap=True)   # what is wrong with the bases, shown without closing the dialog
        buttons = button_style.dialog(QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel))

        def build():
            text = clean_pasted(bases.toPlainText()) if bases.toPlainText().strip() else ""
            return Document.new_sequence(name.text().strip() or "New sequence", text, circular.isChecked())

        def accept():
            """OK: check the bases here, so a mistake keeps the dialog (and what was pasted) open."""
            try:
                build()
            except (OSError, ValueError) as e:
                button_style.set_status(problem, str(e), "bad")
                bases.setFocus()
                return
            dialog.accept()

        buttons.accepted.connect(accept)
        buttons.rejected.connect(dialog.reject)
        form = QFormLayout(dialog)
        form.addRow("Name", name)
        form.addRow("Sequence", bases)
        form.addRow("", problem)
        form.addRow("", circular)
        form.addRow(buttons)
        if dialog.exec() != QDialog.Accepted:
            return None
        try:
            doc = build()
        except (OSError, ValueError) as e:   # not reached through OK (which checks first), but never a traceback
            QMessageBox.warning(self, "New Sequence", str(e))
            return None
        return self.open_untitled(doc, Path(runner.safe_name(doc.name) + ".gb"))

    def open_untitled(self, doc, path):
        """Show a document made elsewhere (a new sequence, an NCBI record): in this window if it is empty, else in a new tab or
        window, so nothing open is touched. Save asks where to write it."""
        if self.editor is None:
            self.show_document(doc, path, untitled=True)
            return self
        return self._open_new(doc, path)

    def _open_new(self, doc, path):
        page = self.new_page()
        page.show_document(doc, path, untitled=True)
        return page

    def import_ncbi(self, database=None):
        dialog = NcbiDialog(self)
        if database:
            dialog.database.setCurrentText(next(k for k in ncbi.DATABASES if k.startswith(database)))
        dialog.exec()

    def import_genome(self):
        if not show_running(GenomeDialog.KEY):   # a download under way (or waiting behind its pill): its window, not a second one
            GenomeDialog(self).show()

    def import_as_chromosome(self, path=None):
        """Import > DNA > Sequence File as New Chromosome: the sequences of another file become new records of the open file. A
        GenBank file with one record becomes a multi-record file (the map then lists the records, one is open at a time); a FASTA
        file gets more sequences. The file is written now (see add_record), then the first added record is shown. True if
        something was added."""
        ed = self.editor
        if ed is None:
            return False
        title = "Import as New Chromosome"
        # A file we only read (.dna, EMBL) is never changed, and an unsaved sequence or a project has no GenBank file to add to: save one first.
        ext = ed.path.suffix.lower()
        if ed.untitled or (ext in READ_ONLY_EXT or exports.is_project(ed.path)):
            why = ("is not saved yet" if ed.untitled else
                   f"is a {ext} file, which DNAtelier never changes" if ext in READ_ONLY_EXT else "is a project")
            if QMessageBox.question(self, title, f"{ed.path.name} {why}. Save it as a GenBank file first? The new chromosome is "
                                    "then added to that file.", QMessageBox.Save | QMessageBox.Cancel) != QMessageBox.Save:
                return False
            target, _ = QFileDialog.getSaveFileName(self, "Save as GenBank", str(ed.path.with_suffix(".gb")), "GenBank (*.gb *.gbk)")
            if not target or (Path(target).suffix.lower() in READ_ONLY_EXT or exports.is_project(target)) or not self._write(Path(target)):
                return False
        fasta = bool(ed.fasta_record) and not ed.multi_genbank
        if path is None:
            path, _ = QFileDialog.getOpenFileName(self, "Import Sequence File as New Chromosome", "", OPEN_FILTER)
            if not path:
                return False
        try:
            records = run_busy(self, f"Reading {Path(path).name}…", lambda: add_record.source_records(path))
        except (OSError, ValueError) as e:
            QMessageBox.critical(self, "Cannot Open File", f"{path}\n\n{e}")
            return False
        dialog = AddRecordsDialog(self, ed.path, fasta, records, add_record.current_names(ed))
        if dialog.exec() != QDialog.Accepted:
            return False
        chosen = dialog.chosen()
        current = ed.fasta_record or add_record.current_names(ed)[0]   # a one-record GenBank file: the record open now

        try:
            docs = run_busy(self, f"Reading {Path(path).name}…", lambda: [(r.load(), name) for r, name in chosen])
            # primers of a .dna file (its primer list) are written as primer_bind features, as Save As GenBank does; read here,
            # in the window's thread (an Editor is a Qt object)
            primers = None if fasta else [file_primer_features(doc) for doc, _ in docs]
            run_busy(self, f"Adding to {ed.path.name}…", lambda: multigb.append_records(ed.path, [(name, doc) for doc, name in docs], fasta, primers))
        except (OSError, ValueError) as e:
            QMessageBox.critical(self, title, f"{ed.path}\n\n{e}")
            return False
        names = [name for _, name in chosen]
        # The open record stays in memory with its edits (load keeps it, like switching records); the file is now read as one of
        # several records.
        ed.fasta_record, ed.multi_genbank = current, not fasta
        multigb.forget_siblings(ed)
        if self.load(str(ed.path), names[0], reread=True):
            self.statusBar().showMessage(
                f"Added {', '.join(names)} to {self.editor.path.name}: {plural(len(self.editor.fasta_records), 'sequence')} "
                "in the file.", 8000)
        return True

    # Files dropped on the window open like File > Open: here if the window is empty, else each in a window of its own.
    def dragEnterEvent(self, event):
        if any(u.isLocalFile() for u in event.mimeData().urls()):
            event.acceptProposedAction()

    def dropEvent(self, event):
        paths = [u.toLocalFile() for u in event.mimeData().urls() if u.isLocalFile() and Path(u.toLocalFile()).is_file()]
        if paths:
            event.acceptProposedAction()
            for path in paths:
                self.open_path(path)

    def new_page(self):
        """An empty page for another file: a tab of this window when files open in tabs, else a window of its own."""
        return self.host.new_page() if self.host is not None and open_in_tabs() else new_window()

    def open_path(self, path):
        """Open a file in this window if it is empty, else as a new tab (or in a new window, see View > Open Files). A
        file that is already open (tabs) is shown instead of opened twice. The page, or None if it could not be read."""
        if open_in_tabs() and (found := find_open(path)) is not None:
            show_page(found)
            return found
        if self.editor is None:
            return self if self.load(path) else None
        try:   # a FASTA with gaps is an alignment: shown beside the open file, not opened as sequences
            if runner.open_kind(path) == "msa":
                self.statusBar().showMessage(self.show_alignment_file(path), 8000)
                return self
        except (OSError, ValueError):
            pass   # (not readable as one: opened the usual way, which says why if it cannot be)
        page = self.new_page()
        if page.load(path):
            return page
        page.host.close_page(page, ask=False) if page.host.files.pages[1:] else page.window().close()   # (it was the only page of a new window)
        return None

    def show_alignment_file(self, path):
        """An aligned FASTA file in the Local Align pane, Multiple alignment tab; returns the sentence that says so (with the
        alignment's notes: rows that had to be padded). OSError / ValueError when it cannot be read."""
        alignment = msa.read_aligned(fileio.read_text(path))
        self.open_pane("Local Align").show_alignment(alignment)
        return " ".join([f"{len(alignment.names)} sequences of {Path(path).name} shown in Local Align, Multiple alignment tab.", *alignment.notes])

    def import_protein(self):
        """Import > Proteins > Protein FASTA: its first protein in the 3D structure window."""
        path, _ = QFileDialog.getOpenFileName(self, "Import Protein FASTA", "", "Protein FASTA (*.fa *.faa *.fasta *.txt);;All files (*)")
        if not path:
            return None
        try:
            name, protein = ncbi.protein_of(Path(path))
        except (OSError, UnicodeDecodeError, IndexError) as e:
            QMessageBox.warning(self, "Protein FASTA", f"{path}\n\n{e or 'empty file'}")
            return None
        self.structure_window = StructureDialog(self, name, protein, "")
        self.structure_window.show()
        return self.structure_window

    def import_structure(self):
        """Import > Proteins > Structure File: a PDB or mmCIF file, as a tab of this window (to look at: it is matched to no protein)."""
        path, _ = QFileDialog.getOpenFileName(self, "Import Structure File", "", "Structure files (*.pdb *.ent *.cif *.mmcif);;All files (*)")
        if not path:
            return None
        error = None
        QApplication.setOverrideCursor(Qt.WaitCursor)   # (a big file is read and drawn here: seconds)
        try:
            return self.show_structure_tab(structure.from_file(path), Path(path).name)
        except structure.StructureError as e:
            error = e
        finally:
            QApplication.restoreOverrideCursor()
        QMessageBox.warning(self, "Structure File", f"{path}\n\n{error}")
        return None

    def show_structure_tab(self, found, name):
        """The structure `found` (a structure.Structure) as a tab called `name`, a new one for each file."""
        title, n = name, 1
        while title in self.tool_tabs:
            n += 1
            title = f"{name} ({n})"
        return self.show_tool_tab(title, lambda: StructureTab(found, name))

    def _fill_recent_menu(self):
        """File > Open Recent: the files of the start page's list (pinned ones first), each opened here or in a new window."""
        menu = self.recent_menu
        menu.clear()
        pinned = pinned_files()
        paths = pinned + [p for p in recent_files() if p not in pinned]
        for i, path in enumerate(paths):
            a = menu.addAction(f"{'&' + str(i + 1) + ' ' if i < 9 else ''}{shown_name(path).replace('&', '&&')}",
                               lambda _=False, path=path: reachable(self, path) and self.open_path(path))
            a.setToolTip(path)
            a.setStatusTip(path)
            if path in pinned:
                f = a.font()
                f.setBold(True)
                a.setFont(f)
        if not paths:
            menu.addAction("No Recent Files").setEnabled(False)
        menu.setToolTipsVisible(True)

    def choose_file(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open Sequence", "", OPEN_FILTER)
        if path:
            self.open_path(path) if open_in_tabs() else self.load(path)

    def load(self, path, record=None, reread=False):
        """Open a GenBank/.dna file, or one sequence (`record`, default the first) of
        a FASTA file. Big files load in the background behind a busy dialog. Another record of the file that is open keeps the
        list of records the window has (the file is not read through again for it: seconds on a genome of gigabytes), unless
        `reread` (records were just added to the file)."""
        old = self.editor
        # Another record of the file that is open: the tabs stay as they are, the sequence in them is switched, and the
        # record that was shown stays in memory (with its unsaved edits) until the file is closed or another one opened.
        same_file = bool(record) and old is not None and bool(old.fasta_record) and Path(old.path) == Path(path)
        if same_file and record == old.fasta_record:
            return True
        if not same_file and not self.confirm_discard():   # (before the checkup question: a No here must not lose the checkup's copy)
            return False
        if not self.confirm_cancel_checkup():
            return False
        if not same_file:
            self.record_docs.clear()
            self.record_views.clear()
            self.file_history.reset()
        self._drop_autosave()
        cached = self.record_docs.get(record) if same_file else None
        names, lengths, meta, gb_record = [], [], None, False
        project = exports.is_project(path)
        try:
            if same_file and not reread and record in dict(old.fasta_records):
                lengths = list(old.fasta_records)
                names, gb_record = [n for n, _ in lengths], old.multi_genbank
            elif is_fasta_file(path):
                fasta = run_busy(self, f"Indexing {Path(path).name}…", lambda: Fasta(str(path)))
                lengths = [(n, int(l)) for n, l in fasta.sequences()]   # in file order (the map's list can reorder the file)
                names = [n for n, _ in lengths]
                if not names:
                    raise OSError("no sequence in this FASTA file")
                record = record if record in names else names[0]
            elif not project and multigb.is_multi_genbank(path):   # treated like a multi-FASTA: one record open, the map lists them all
                lengths = [(n, int(l)) for n, l, _ in multigb.records(path)]
                names, gb_record = [n for n, _ in lengths], True
                record = record if record in names else names[0]
            else:
                record = None
            recovery = autosave_path(path, record)
            recovered = False
            if cached is None and recovery.exists() and recovery.stat().st_mtime > Path(path).stat().st_mtime and \
                    self._ask_recover(path, recovery):
                doc = Document(str(recovery))
                doc.modified = True  # not saved to the real file yet
                recovered = True
                if project:
                    meta = exports.open_project(path)[1]
            elif cached is not None:
                doc = cached
            else:
                autosave.drop(recovery)  # declined or stale
                label = f"Loading {record or Path(path).name}…"
                if project:
                    doc, meta = run_busy(self, label, lambda: exports.open_project(path))
                else:
                    doc = run_busy(self, label, (lambda: multigb.read_record(path, record)) if gb_record
                                   else (lambda: Document.from_fasta(str(path), record)) if record
                                   else (lambda: Document(str(path))))
        except OSError as e:
            QMessageBox.critical(self, "Cannot Open File", f"{path}\n\n{e}")
            return False
        if recovered:
            self.autosave_file = recovery
        add_recent(path)
        # Another sequence of the FASTA file that is open: its tracks (GFF, BAM...) follow, each on the sequence of the same name.
        carry = ([e for e in old.loaded() if getattr(e, "path", None)]
                 if old is not None and record and old.fasta_record and Path(old.path) == Path(path) else [])
        keep_tabs = same_file and meta is None
        shown = self.workspace.views(SequenceView) if same_file else []
        letters = shown[0].size if shown else None
        if same_file:
            self.record_docs[old.fasta_record] = old.doc
            self.record_docs.pop(record, None)
            maps = self.workspace.views(MapView)
            self.record_views[old.fasta_record] = (old.start, old.end, maps[0].view if maps else None)
        # Another record of the same file: nothing is painted until the new record is ready, so the old one stays on screen
        # and then the new one replaces it in one go (the tabs are built again: painted as they were made, a window showed
        # half-built or black panes for a moment on a big record).
        frozen = same_file and self.updatesEnabled()
        if frozen:
            self.setUpdatesEnabled(False)
        try:
            self.show_document(doc, path, record=record, sequences=names, lengths=lengths, genbank=gb_record,
                               layout=self.workspace.dump() if keep_tabs else (meta or {}).get("layout"),
                               current=self.workspace.currentIndex() if keep_tabs else 0,   # a project opens with the tabs it was saved with
                               display=not same_file)   # (the record switched to takes the file's display settings: below)
            if same_file:
                self._carry_settings(old, letters)
                self._restore_view(record)
            if frozen:
                self._settle_layout()
        finally:
            if frozen:
                self.setUpdatesEnabled(True)
        if doc.notes:
            # (not only parts that were not read: a file that is not UTF-8 says so here too)
            QMessageBox.warning(self, "About This File", f"{path}\n\n" + "\n".join(doc.notes))
        if carry:
            # (each with the types and fields chosen when it was imported)
            skipped = [Path(e.path).name for e in carry
                       if self.load_track(e.path, quiet=True, types=getattr(e, "types", None), fields=getattr(e, "fields", None),
                                          name=e.name) is None]
            if skipped:
                self.statusBar().showMessage(f"No data for {record} in: {', '.join(skipped)}", 8000)
            carried = old.track_layout.to_json()
            carried.pop("regions", None)   # (positions on the other record)
            self.editor.track_layout.load_json(carried, self.editor.row_keys())   # their order, groups and look too
        if meta is not None:
            self._apply_project(meta, path)
        return True

    def _settle_layout(self):
        """Show and lay the new tabs out now, while nothing is painted: Qt shows a new central widget from a posted call, then come
        the layouts, the sizes they give (the sequence view lays its bases out for its width), the panes built when first shown,
        all of which otherwise ran after painting was back on. On Windows the window was then painted at once with the new tabs
        not shown or sized yet, showing only its dark background for the second that work took. (Fitting table columns is left
        for after: it only adjusts widths, and took half a second on a genome.)"""
        for _ in range(3):   # the new tabs are shown by a posted call (Qt's own), then laid out; a size change can ask for one more pass
            QApplication.sendPostedEvents()

    def _restore_view(self, record):
        """Back on a record of the file: its selection and the map's zoom as they were left."""
        start, end, zoom = self.record_views.get(record, (0, 0, None))
        ed = self.editor
        if start or end:
            ed.select(start, end)
            ed.reveal.emit(start)
        if zoom is not None:
            for view in self.workspace.views(MapView):
                view._set_view(*zoom)

    def _carry_settings(self, old, letters):
        """Switching to another record of the file: the display settings, the lock and the letter size are the file's, not the
        record's, so they stay as they were."""
        ed = self.editor
        ed.untranslated, ed.hidden_features = set(old.untranslated), set(old.hidden_features) | ed.hidden_features   # (+ the record's own)
        ed.set_display(enzymes=old.show_enzymes, enzyme_filter=old.enzyme_filter, translation=old.show_translation,
                       hidden_kinds=old.hidden_kinds, primers=old.show_primers,
                       cds_translation=old.show_cds_translation, file_primers=old.show_file_primers,
                       db_primers=old.show_db_primers, units=old.show_units, cds_only=old.cds_only, complement=old.show_complement)
        temporary =[(n, s) for n, s in old.extra if (n, s.upper()) in old.temporary_primers]
        ed.set_extra([p for p in old.extra if p not in temporary], temporary)
        self.set_dna_locked(old.dna_locked)
        if letters:
            for view in self.workspace.views(SequenceView, build=True)[:1]:
                view.set_size(letters)

    def _apply_project(self, meta, path):
        """What a DNAtelier Project holds besides the GenBank part (exports.apply_project, with the window's questions and
        messages for its tracks), and the DNA lock."""
        missing, _, said = exports.apply_project(self.editor, meta, path, lambda found, **kw: (self.load_track(found, **kw), []))
        self.set_dna_locked(bool(meta.get("dna_locked")))
        if said:
            self.statusBar().showMessage(" ".join(said), 8000)
        if missing:
            QMessageBox.warning(self, "Project", "These files of the project were not found (moved or deleted):\n\n" + "\n".join(missing))

    def _observe_history(self):
        ed = self.editor
        undo, redo = ed.doc.history()
        self.file_history.observe(ed.fasta_record, len(undo), len(redo))

    def _ask_recover(self, path, recovery):
        """Recover the autosaved changes? Buttons that say what happens: declining deletes the recovery copy for good."""
        box = QMessageBox(QMessageBox.Question, "Recover Unsaved Changes",
                          f"{Path(path).name} has unsaved changes from an earlier session (autosaved "
                          f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(recovery.stat().st_mtime))}).", parent=self)
        box.setInformativeText("Discarding deletes the recovery copy; the file itself is not changed either way.")
        recover = box.addButton("&Recover Changes", QMessageBox.AcceptRole)
        box.addButton("&Discard Changes", QMessageBox.DestructiveRole)
        button_style.dialog(box)
        box.setDefaultButton(recover)
        box.exec()
        return box.clickedButton() is recover

    def _file_histories(self):
        """{record: Document.history()} of every record held in memory, the open one included."""
        out = {name: doc.history() for name, doc in self.record_docs.items()}
        out[self.editor.fasta_record] = self.editor.doc.history()
        return out

    def undo(self):
        """Edit > Undo: the last edit of the file, in whichever record it was (that record is then shown)."""
        self._step_file(self.file_history.next_undo, lambda: self.editor.undo())

    def redo(self):
        self._step_file(self.file_history.next_redo, lambda: self.editor.redo())

    def _step_file(self, which, step):
        ed = self.editor
        record = which() if ed.fasta_record else None
        if record and record != ed.fasta_record and not self.load(ed.path, record):
            return
        step()

    def undo_file_steps(self, count):
        """History panel: `count` steps back through the whole file (forward when negative)."""
        for _ in range(abs(count)):
            (self.undo if count > 0 else self.redo)()

    def switch_sequence(self, name):
        """Open another record of the same file (the Map list, Alt+Up / Alt+Down, Ctrl+K)."""
        ed = self.editor
        if name != ed.fasta_record:
            self.load(ed.path, name)

    def step_sequence(self, step):
        """Alt+Down / Alt+Up: the next / previous record of the file in the Map list's order (wrapping round)."""
        ed = self.editor
        name = records_list.neighbour(ed.fasta_records, ed.fasta_record, step)
        if name:
            self.switch_sequence(name)

    def go_to_sequence(self):
        """Ctrl+K: choose a record of the file from a filtered list with sizes."""
        ed = self.editor
        if len(ed.fasta_records) > 1 and (name := go_to_sequence.choose(self, list(ed.fasta_records), ed.fasta_record)):
            self.switch_sequence(name)

    # ---- the records of a file of several (the map's chromosome list) ------------------------------------------------------------
    def _set_record_list(self, lengths):
        """The file's records are now `lengths` [(name, length)] (reordered or one removed): the map's list and the picker follow."""
        ed = self.editor
        ed.fasta_records = list(lengths)
        multigb.forget_siblings(ed)
        ed.match_elsewhere()
        ed.display_changed.emit()

    def reorder_records(self, names):
        """Map's list, a line dragged (or Move Up / Down): the records are written into the file in this order, each unchanged.
        The edits not saved yet stay in memory (records are found by name)."""
        ed = self.editor
        lengths = dict(ed.fasta_records)
        if sorted(names) != sorted(lengths) or list(names) == list(lengths):
            return False
        try:
            run_busy(self, f"Reordering {ed.path.name}…", lambda: multigb.rewrite_records(ed.path, list(names)))
        except OSError as e:
            QMessageBox.critical(self, "Reorder Sequences", f"{ed.path}\n\n{e}")
            return False
        self._set_record_list([(n, lengths[n]) for n in names])
        self.statusBar().showMessage(f"Sequences of {ed.path.name} reordered: {', '.join(names[:6])}{'…' if len(names) > 6 else ''}", 5000)
        return True

    def remove_record(self, name):
        """Map's list, right-click > Remove from File: the record is deleted from the file (after a question; there is no undo).
        The open record is first switched to the next one."""
        ed = self.editor
        names = [n for n, _ in ed.fasta_records]
        if name not in names or len(names) < 2:
            return False
        edited = (ed.doc.modified if name == ed.fasta_record else
                  bool(self.record_docs.get(name) is not None and self.record_docs[name].modified))
        if not self._confirm_remove(name, edited):
            return False
        if name == ed.fasta_record:   # show another record first (the open one stays in memory, then is dropped below)
            i = names.index(name)
            if not self.load(str(ed.path), names[i + 1] if i + 1 < len(names) else names[i - 1]):
                return False
            ed = self.editor
        keep = [n for n in names if n != name]
        try:
            run_busy(self, f"Removing {name}…", lambda: multigb.rewrite_records(ed.path, keep))
        except OSError as e:
            QMessageBox.critical(self, "Remove from File", f"{ed.path}\n\n{e}")
            return False
        self.record_docs.pop(name, None)
        self.file_history.forget(name)
        autosave.drop_all(ed.path, name)
        lengths = dict(ed.fasta_records)
        self._set_record_list([(n, lengths[n]) for n in keep])
        self._update_undo_actions()
        self.statusBar().showMessage(f"Removed {name} from {ed.path.name}: {plural(len(keep), 'sequence')} left.", 5000)
        return True

    def _confirm_remove(self, name, edited):
        """Remove the record? Cancel is the default: nothing written can be undone."""
        box = QMessageBox(QMessageBox.Warning, "Remove from File", f"Remove {name} from {self.editor.path.name}?", parent=self)
        box.setInformativeText("The file is written now and this cannot be undone"
                               + (f": the unsaved edits of {name} are lost too." if edited else "."))
        remove = box.addButton("&Remove", QMessageBox.DestructiveRole)
        box.addButton(QMessageBox.Cancel)
        button_style.dialog(box)
        box.setDefaultButton(QMessageBox.Cancel)
        box.exec()
        return box.clickedButton() is remove

    def export_record(self, name, target=None):
        """Map's list, right-click > Export as GenBank: one record of the file as a GenBank file of its own, with its unsaved
        edits (the file itself is not changed)."""
        ed = self.editor
        if target is None:
            suggested = ed.path.with_name(fileio.file_stem(name) + ".gb")   # (as the `split` command names it)
            target, _ = QFileDialog.getSaveFileName(self, f"Export {name} as GenBank", str(suggested), "GenBank (*.gb *.gbk)")
            if not target:
                return False
        target = Path(target)
        if target.exists() and target.resolve() == ed.path.resolve():
            QMessageBox.warning(self, "Export as GenBank", "Choose another file: this one holds every record of the file.")
            return False
        try:
            if name == ed.fasta_record:
                doc, primers = ed.doc, ed.file_primer_features()
            elif self.record_docs.get(name) is not None:
                doc, primers = self.record_docs[name], None
            else:
                doc = run_busy(self, f"Reading {name}…", (lambda: multigb.read_record(ed.path, name)) if ed.multi_genbank
                               else (lambda: Document.from_fasta(str(ed.path), name)))
                primers = None
            run_busy(self, f"Exporting {name}…", lambda: doc.write_genbank(str(target), primers))
        except OSError as e:
            QMessageBox.critical(self, "Export as GenBank", f"{target}\n\n{e}")
            return False
        self.statusBar().showMessage(f"Exported {name} to {target}", 5000)
        return True

    def show_document(self, doc, path, untitled=False, record=None, sequences=(), layout=None, lengths=(), genbank=False, current=0,
                      display=True):
        """Put a Document in this window. `untitled`: made in memory (e.g. a PCR product);
        `path` is only the suggested file name, Save asks where to save. `record`: the
        sequence of the FASTA file `path` that `doc` holds. `layout`: the tabs to open with
        (a DNAtelier Project's own); everything else opens with the standard ones. `display` False: the caller sets the display
        options itself (another record of the file keeps the file's: laying a genome out twice took most of the switch)."""
        if display:
            genetic_code.reset()   # a file opens with the standard code; a project then adopts its own (load)
        if display and reference_picker.current():   # a file opens with no background genome (pick one in the box)
            reference_picker.use(None)
        self.editor = ed = Editor(doc, path)
        ed.untitled = untitled
        ed.fasta_record = record
        ed.fasta_records = list(lengths)
        ed.multi_genbank = genbank
        ed.record_requested.connect(self.switch_sequence)
        ed.records_order_requested.connect(self.reorder_records)
        ed.record_remove_requested.connect(self.remove_record)
        ed.record_export_requested.connect(self.export_record)
        ed.record_hit_requested.connect(self.go_to_hit)
        self.autosaved_version = ed.version
        ed.match_elsewhere()   # a multi-record file: where the primers bind on the other records
        ed.changed.connect(self._update_title)
        ed.modified_changed.connect(self._update_title)
        if record:   # a file of several records has one history: Undo goes back through all of them
            ed.file_history, ed.file_histories, ed.file_undo_steps = self.file_history, self._file_histories, self.undo_file_steps
            ed.changed.connect(lambda: ed is self.editor and self._observe_history())
            self._observe_history()
        ed.selection_changed.connect(self._update_status)
        ed.selection_changed.connect(self._show_range)
        ed.error.connect(lambda msg: self.statusBar().showMessage(msg, 5000))
        ed.edit_feature_requested.connect(lambda i: edit_feature(self, ed, i))
        ed.edit_primer_requested.connect(lambda name: PrimerDialog(self, ed, name).exec())
        if display:
            ed.set_display(enzymes=self.enzymes_action.isChecked(), translation=self.translation_action.isChecked(),
                           complement=self.complement_action.isChecked(),
                           cds_only=self.cds_only_action.isChecked())
        ed.display_changed.connect(self._sync_display_actions)
        self._show_lock(ed.dna_locked)
        self.search_bar.attach(ed)
        self.display_dock.setWidget(DisplayPanel(ed))
        self.history_dock.setWidget(HistoryPanel(ed))
        self._show_range()

        # Always the standard tabs (see workspace.DEFAULT); only a project carries its own layout.
        self._build_workspace(layout or DEFAULT_LAYOUT, current)
        for a in self.doc_actions:
            a.setEnabled(True)
        ed.changed.connect(lambda: ed is self.editor and self._update_undo_actions())
        self._update_undo_actions()
        for view in self.workspace.views(SequenceView, build=True)[:1]:   # (a saved layout may have none: add nothing)
            view.setFocus()
        self._update_title()
        self._update_status()
        self._collect_primers()

    # The first view of each kind (current tab first), for menus and tests. Built on
    # demand if its pane was never shown.
    sequence_view = property(lambda self: self.workspace.ensure(SequenceView))
    map_view = property(lambda self: self.workspace.ensure(MapView))
    genome_view = property(lambda self: self.workspace.ensure(GenomeView))
    feature_table = property(lambda self: self.workspace.ensure(FeatureTable))
    primer_panel = property(lambda self: self.workspace.ensure(PrimerPanel))

    def set_genome_visible(self, on):
        """View → Alignment View: show/hide every genome pane (adding one if there is none). Switching it off never
        builds a view: an alignment view that was never shown stays unbuilt."""
        self.genome_action.setChecked(on)
        views = self.workspace.views(GenomeView, build="all" if on else False)
        if on and not views:
            views = [self.workspace.ensure(GenomeView)]
        for g in views:
            g.setVisible(on)
            g.parentWidget().setVisible(on)  # its pane, header included
        if views:
            self.workspace.refresh_names()   # the tab is named after the panes you can see

    def open_product(self, doc):
        """Open an assembled sequence in a new unsaved window."""
        folder = self.editor.path.parent if self.editor else Path.cwd()
        return self._open_new(doc, folder / f"{doc.name}.gb")

    def about(self):
        """Help > About: the notices the AGPL asks an interactive program to show (copyright, no warranty, the licence)."""
        QMessageBox.about(
            self, f"About {project.NAME}",
            f"<b>{project.NAME}</b> {project.VERSION}<br>A local, offline DNA editor.<br><br>"
            f"Developed by {project.AUTHOR}. Copyright © 2026 {project.AUTHOR}.<br>"
            f"{project.NAME} is free software. The official download is "
            f"<a href='{project.WEBSITE_URL}'>{project.WEBSITE_URL.split('//')[1].rstrip('/')}</a> "
            f"(source: <a href='{project.REPO_URL}'>github.com/{project.REPO}</a>). Forks are welcome under a name of their own "
            "(TRADEMARKS.md).<br><br>"
            "This program is free software: you can redistribute it and/or modify it under the terms of the "
            "<b>GNU Affero General Public License</b> version 3 (see the LICENSE file).<br><br>"
            "It comes with <b>NO WARRANTY</b>, to the extent permitted by law. Always keep a copy of your original files.<br><br>"
            f"Built with Qt {qVersion()} (PySide6 {pyside_version}), under the LGPL-3.0; see THIRD_PARTY_NOTICES.md. "
            "The installed folder keeps Qt as plain files, so you can replace it.")

    def update_hooks(self):
        """What the updater needs from the window: how to quit, and a chance to refuse while there are unsaved changes."""
        return {"quit": self.close_for_update, "confirm": self.confirm_all_saved}

    def confirm_all_saved(self):
        """False if the user cancels while any open window has unsaved changes (each one asks)."""
        return all(w.confirm_discard() for w in self.open_windows())

    def close_for_update(self):
        """The new version is in place and started: close this window and the others without asking again."""
        for w in self.open_windows():
            w.editor.doc.modified = False
        QApplication.quit()

    def open_pcr_product(self, dialog):
        try:
            doc = dialog.product()
        except (OSError, ValueError) as e:
            QMessageBox.warning(self, "PCR Product", str(e))
            return None
        return self._open_new(doc, self.editor.path.with_name(f"{doc.name}.gb"))

    def open_windows(self):
        """Every file page of this program with a file open (in any window), this one first."""
        return [w for w in sorted(all_pages(), key=lambda w: w is not self) if w.editor is not None]

    def open_documents(self):
        """[(file name, Document)] of every file open in a window of this program (for the Assembly panel)."""
        return [(w.editor.path.name, w.editor.doc) for w in self.open_windows()]

    def show_assembly(self, method=None):
        """Tools > Assembly: the Assembly panel as a tab, on the method named `method` (one of AssemblyPanel.METHODS) when given."""
        self.assembly = self.show_tool_tab("Assembly", lambda: AssemblyPanel(self))
        if method:
            self.assembly.method.setCurrentIndex(AssemblyPanel.METHODS.index(method))

    def show_recombineering(self):
        """Tools > Recombineering: a genome and a cassette, as a tab."""
        self.recombineering = self.show_tool_tab("Recombineering", lambda: RecombineeringPanel(self))

    def show_synthesis(self, sequence=None):
        """The Synthesis tab (a pane's picker > Tools > Synthesis, or right-click > Test Synthesis…); `sequence` (the bases selected when it was asked for on right-click) is put in its box, nothing is run."""
        def make():
            from synthesis_panel import SynthesisPanel   # (keyring, IDT and the calculator load when the tab is first opened, not at start-up)
            return SynthesisPanel(self)
        panel = self.show_tool_tab("Synthesis", make)
        if sequence:
            panel.set_sequence(sequence)
        return panel

    def show_terminal(self, pipeline=None):
        """The Terminal view (bash session and pipelines; any pane's picker → Terminal), added if missing (`pipeline`: the one to show)."""
        terminal = self.workspace.ensure(Terminal)
        if pipeline:
            terminal.select(pipeline)
        return terminal

    def show_tool_tab(self, title, make):
        """A tool as a tab (of the workspace, or on its own while no file is open): made by `make()` the first time, the same
        widget (as it was left) after. Returns the widget."""
        widget = self.tool_tabs.get(title)
        if widget is None:
            widget = self.tool_tabs[title] = make()
        host = self.workspace
        if host is None:
            if self.tool_host is None:
                self.tool_host = Workspace(self, tool_only=True)
                self.tool_host.tool_closed.connect(self._tool_closed)
                self.tool_host.tool_closed.connect(self._tool_host_emptied)
                self.setCentralWidget(self.tool_host)
            host = self.tool_host
        host.show_tool(widget, title)
        return widget

    def _tool_closed(self, widget):
        """A tool tab was closed: the tools (Assembly, the databases) are kept as they were for the next time; a structure file's tab is deleted
        and forgotten."""
        title = next((t for t, w in self.tool_tabs.items() if w is widget), None)
        if isinstance(widget, StructureTab) and title is not None:
            del self.tool_tabs[title]
            widget.deleteLater()

    def _tool_host_emptied(self, _widget=None):
        if self.tool_host is not None and self.tool_host.count() == 0:
            self.tool_host = None
            self.setCentralWidget(QLabel("Open a GenBank or .dna file (Ctrl+O)", alignment=Qt.AlignCenter))

    def _show_files_mode(self):
        self.files_mode_actions[files_mode()].setChecked(True)

    def _code_setting_changed(self, tool):
        if tool == genetic_code.TOOL:
            self._show_code_switch()

    def _show_code_switch(self):
        self.code_group.setVisible(code_switch_shown())

    def primer_options(self):
        self.open_settings("Primers")

    def open_settings(self, page=None):
        """Tools > Settings, on `page` (a view or tool name) when given; the primer lists redo their matching after OK."""
        if SettingsDialog(self, page).exec() == QDialog.Accepted and self.editor is not None:
            self.primer_options_changed()

    def primer_options_changed(self):
        """The primer options (and the background genome they hold, shared with the Cas9 tool) changed."""
        for panel in self.workspace.views(PrimerPanel):
            panel.reload()
        for tool in self.workspace.views(Cas9Dialog):
            tool.update_genome_label()
        self.editor.selection_changed.emit()  # status bar Tm

    def _build_workspace(self, layout=None, current=0):
        self.row2.setParent(None)   # (the old workspace is deleted, its corner with it: the new one takes row2 in)
        # The tool tabs that are open (Assembly, the databases) move to the new workspace, as they were.
        tools, shown = [], None
        for host in (self.workspace, self.tool_host):
            for title, widget in self.tool_tabs.items():
                if host is not None and host.indexOf(widget) >= 0:
                    tools.append((title, widget))
                    if host.currentWidget() is widget:
                        shown = widget
                    host.take_tool(widget)
        self.workspace = Workspace(self, layout)
        self.workspace.tool_closed.connect(self._tool_closed)
        self.workspace.setCurrentIndex(min(current, self.workspace.count() - 1))
        self.setCentralWidget(self.workspace)  # the old one (if any) is deleted by Qt
        self.tool_host = None
        layouts = self.workspace.count()
        for title, widget in tools:
            self.workspace.addTab(widget, title)
        if shown is not None:
            self.workspace.setCurrentWidget(shown)
        else:
            self.workspace.setCurrentIndex(min(current, layouts - 1))
        self.genome_action.setChecked(bool(self.workspace.views(GenomeView)))

    def reset_layout(self):
        """View → Reset View Tabs: the default tabs, same document, undo history kept (a Plasmid Checkup in progress is asked about first)."""
        if self.confirm_cancel_checkup():
            self._build_workspace(DEFAULT_LAYOUT)

    def _collect_primers(self):
        """Every primer in an opened file goes into the primer database (by name)."""
        found = {}
        for name, seq in stored_primers(self.editor.doc):   # the .dna file's primer list (unbound ones too), then the primer_bind features
            found.setdefault(name, seq)
        report = add_primers(None, list(found.items()), in_file=False)   # no history step: opening a file is not an edit
        if report["added"] or report["conflict"] or report["invalid"]:
            msg = f"{plural(report['added'], 'primer')} from this file added to the primer database."
            if report["conflict"]:
                msg += f" Not added, name used for another sequence: {', '.join(report['conflict'])}"
            if report["invalid"]:
                msg += " Not added, not a valid primer: " + "; ".join(f"{n} ({why})" for n, why in report["invalid"][:5])
            self.statusBar().showMessage(msg, 8000)

    def save(self):
        ed = self.editor
        if ed.path.suffix.lower() in READ_ONLY_EXT or ed.untitled:
            return self.save_as()
        if ed.fasta_record and ed.multi_genbank:
            return self._write_record()
        if ed.fasta_record:
            if ed.features:
                QMessageBox.information(self, "Save as GenBank",
                                        "FASTA files cannot store features: save as GenBank to keep them."
                                        + other_records_note(ed, len(ed.fasta_records)))
                return self.save_as()
            return self._write_fasta()
        return self._write(ed.path)

    def _write_record(self):
        """Save the open record back into its multi-record GenBank file, the other records unchanged."""
        ed = self.editor
        refreshed = self._refresh_before_save()
        try:
            run_busy(self, f"Saving {ed.path.name}…", lambda: multigb.save_record_of(ed))
            multigb.forget_siblings(ed)
            for name, doc in self.record_docs.items():   # records edited, then switched away from: saved with it
                if doc.modified:
                    multigb.save_document(ed.path, name, doc)
        except OSError as e:
            QMessageBox.critical(self, "Save Failed", f"{ed.path}\n\n{e}")
            return False
        ed.changed.emit()
        self._drop_autosave()
        add_recent(ed.path)
        self.statusBar().showMessage(f"Saved {ed.fasta_record} in {ed.path}" + (f" · {refreshed}" if refreshed else ""), 3000)
        return True

    def _write_fasta(self):
        """Write the edited sequence back into its FASTA file (other sequences streamed
        through unchanged)."""
        ed = self.editor
        try:
            def work():
                ed.doc.write_fasta(str(ed.path), str(ed.path))
                for doc in self.record_docs.values():   # records edited, then switched away from: saved with it
                    if doc.modified:
                        doc.write_fasta(str(ed.path), str(ed.path))
                        doc.modified = False
            run_busy(self, f"Saving {ed.path.name}…", work)
        except OSError as e:
            QMessageBox.critical(self, "Save Failed", f"{ed.path}\n\n{e}")
            return False
        ed.doc.modified = False
        ed.changed.emit()  # title: no longer modified
        self._drop_autosave()
        add_recent(ed.path)
        self.statusBar().showMessage(f"Saved {ed.fasta_record} in {ed.path}", 3000)
        return True

    def _save_file_as(self):
        """Save As on a file of several records: the whole file is copied, with the edits of every record in it."""
        ed = self.editor
        path, _ = QFileDialog.getSaveFileName(self, "Save as", str(ed.path), "GenBank (*.gb *.gbk)")
        if not path:
            return False
        new = Path(path)
        if new.resolve() == ed.path.resolve():
            return self.save()
        refreshed = self._refresh_before_save()

        def work():
            shutil.copyfile(ed.path, new)
            multigb.save_document(new, ed.fasta_record, ed.doc, ed.file_primer_features())
            for name, doc in self.record_docs.items():
                if doc.modified:
                    multigb.save_document(new, name, doc)
        try:
            run_busy(self, f"Saving {new.name}…", work)
        except OSError as e:
            QMessageBox.critical(self, "Save Failed", f"{new}\n\n{e}")
            return False
        ed.path = new
        multigb.forget_siblings(ed)
        add_recent(new)
        self._drop_autosave()
        ed.changed.emit()
        self.statusBar().showMessage(f"Saved {new}" + (f" · {refreshed}" if refreshed else ""), 3000)
        return True

    def save_as(self):
        ed = self.editor
        if ed.multi_genbank:
            return self._save_file_as()
        project = exports.is_project(ed.path)
        suggested = str(ed.path.with_suffix(exports.PROJECT_EXT if project else ".gb"))
        filters = ["GenBank (*.gb *.gbk)", "DNAtelier Project, GenBank + tracks and display (*.dnatelier)"]
        path, _ = QFileDialog.getSaveFileName(self, "Save as", suggested, ";;".join(filters[::-1] if project else filters))
        return self._write(Path(path)) if path else False

    def save_project_as(self):
        """File > Save as Project: the file with its tracks, their order and looks, the highlights and the display, as .dnatelier."""
        ed = self.editor
        if ed.multi_genbank:
            return self._save_file_as()
        suggested = str(ed.path.with_suffix(exports.PROJECT_EXT))
        path, _ = QFileDialog.getSaveFileName(self, "Save as Project", suggested, "DNAtelier Project (*.dnatelier)")
        if not path:
            return False
        return self._write(Path(path) if exports.is_project(path) else Path(path + exports.PROJECT_EXT))

    def _write(self, path):
        ed = self.editor
        refreshed = self._refresh_before_save()
        try:
            if exports.is_project(path):
                run_busy(self, f"Saving {Path(path).name}…", lambda: exports.save_project(ed, path, self.workspace.dump()))
                ed.doc.modified = False
                ed.untitled, ed.path = False, Path(path)
                ed.changed.emit()
            else:
                ed.save(path)
        except OSError as e:
            QMessageBox.critical(self, "Save Failed", f"{path}\n\n{e}")
            return False
        self._drop_autosave()
        add_recent(path)
        note = other_records_note(self.editor, len(self.editor.fasta_records))
        if self.editor.fasta_record:  # now a GenBank document
            self.record_docs.clear()
            self.editor.fasta_record, self.editor.multi_genbank, self.editor.fasta_records = None, False, []
            self.editor.display_changed.emit()
        self.statusBar().showMessage(f"Saved {path}{note}" + (f" · {refreshed}" if refreshed else ""), 8000 if note or refreshed else 3000)
        return True

    def _refresh_before_save(self):
        """Feature > Keep /translation up to Date: before a GenBank file is written, recompute the /translation of its CDSs.
        Only an explicit save comes here: autosave (`autosave`) writes the document as it is and never edits it. The refresh is
        one undo step, so Ctrl+Z after saving undoes it (and the file then counts as modified); when every /translation is
        already right nothing is pushed, so saving twice changes nothing and there is no loop. Returns the status text, or ''
        when nothing was updated or skipped."""
        if not genetic_code.keep_translation():
            return ""
        report = self.editor.refresh_translations()
        if all(status == "unchanged" for _, status, _ in report):
            return ""
        return genetic_code.summarize(report)

    def update_translations(self):
        """Feature > Update /translation Now: the selected CDS, or every CDS when none is selected (one undo step)."""
        ed = self.editor
        f = ed.by_index.get(ed.current_feature) if ed.current_feature is not None else None
        report = ed.refresh_translations([f.index] if f is not None and f.kind == "CDS" else None)
        if not report:
            self.statusBar().showMessage("No CDS with a /translation qualifier to update.", 5000)
        else:
            self.statusBar().showMessage(genetic_code.summarize(report) + (" (Ctrl+Z undoes it)." if any(s == "updated" for _, s, _ in report) else "."), 8000)

    def next_tip(self):
        self.tip_label.setText("Tip: " + tip_of_the_day(self.tip_n))
        self.tip_n += 1

    def open_pane(self, name):
        """A tool of the panes' picker opened by its key or a menu: the tab already holding it is shown, else a new tab of it, beside the views it
        is read beside (workspace.COMPANIONS: the checkup's map and sequence, which then draw what it found). Returns the tool."""
        return self.workspace.show_view(name)

    def align_clipboard(self):
        """Tools > Align Clipboard: the Local Align pane, the clipboard as its query, aligned."""
        tool = self.open_pane("Local Align")
        tool.paired.setChecked(False)   # a pane reused as it was left (comparing two boxes, a folder): back to this sequence
        tool.scope_this.setChecked(True)
        if tool.paste_clipboard():
            tool.run()

    def _paint_panel_icons(self):
        filters, history = self.panel_actions
        filters.setIcon(icons.filter_icon(self.palette()))
        self.lock_action.setIcon(icons.lock_icon(self.palette()))
        history.setIcon(icons.history_icon(self.palette()))
        self.files_action.setIcon(icons.files_icon(self.palette()))
        for key, a in self.theme_actions.items():
            a.setIcon(icons.theme_icon(key, self.palette()))

    def set_theme(self, key):
        """View > Theme or the sun button: every window of the program follows (theme.apply repaints all the views)."""
        show_theme(theme.apply(key))   # the other windows' menus and sun buttons show the new choice too

    def changeEvent(self, event):
        # A theme switch changes the palette: the one-colour icons follow (black on light, white on dark).
        if event.type() == QEvent.PaletteChange and hasattr(self, "panel_actions"):
            self._paint_panel_icons()
        super().changeEvent(event)

    # ---- export ----------------------------------------------------------------------------------------------------------
    def _update_export_menu(self):
        """Grey each kind of export while there is nothing of it; one SAM entry per loaded BAM."""
        ed = self.editor
        has = ed is not None
        selected = has and ed.end > ed.start
        for menu, on in ((self.export_whole, has), (self.export_dna, has), (self.export_features, has and bool(ed.features)),
                         (self.export_protein, has and (bool(exports.cds_features(ed)) or selected)),
                         (self.export_alignments, has and bool(ed.alignments)), (self.export_primers, bool(db().rows))):
            menu.menuAction().setEnabled(on)
        self.export_selection.setEnabled(selected)
        self.export_image.setEnabled(self.workspace is not None and self.workspace.currentWidget() is not None)
        self.export_cds.setEnabled(has and bool(exports.cds_features(ed)))
        self.export_translation.setEnabled(selected and ed.end - ed.start >= 3)
        self.export_alignments.clear()
        for a in ed.alignments if has else []:
            self.export_alignments.addAction(QAction(f"{a.name} as SAM…", self, triggered=lambda _=False, a=a: self.export_sam(a)))

    def _export_path(self, title, suffix, filters, name=None):
        """Ask where to export: next to the open file, named after the sequence (or `name`)."""
        ed = self.editor
        folder = ed.path.parent if ed is not None and not ed.untitled else Path.cwd()
        name = name or (exports.seq_id(ed) if ed is not None else "export")
        path, _ = QFileDialog.getSaveFileName(self, title, str(folder / f"{name}.{suffix}"), filters)
        return Path(path) if path else None

    def _export(self, path, work):
        try:
            run_busy(self, f"Writing {path.name}…", work)
        except OSError as e:
            QMessageBox.critical(self, "Export Failed", f"{path}\n\n{e}")
            return None
        self.statusBar().showMessage(f"Exported {path}", 5000)
        return path

    def export_text(self, title, suffix, filters, fmt):
        """Export > the whole sequence as `fmt` (exports.FORMATS: what the `export` command writes too)."""
        path = self._export_path(title, suffix, filters)
        done = path and self._export(path, lambda: exports.write(self.editor, fmt, path))
        if done and (left := exports.left_out(self.editor, exports.TEXT_FORMATS.get(fmt))):
            self.statusBar().showMessage(f"Exported {path} without " + "; ".join(left), 10000)
        return done

    def export_tab_image(self):
        """Export > Image of the Current Tab: every pane of the tab shown, laid out as on screen."""
        root = self.workspace.currentWidget() if self.workspace is not None else None
        if root is None:
            return None
        dialog = image_export.ImageExportDialog(self, root)
        if not dialog.exec():
            return None
        fmt, scale, dpi, headers = dialog.options()
        name = exports.seq_id(self.editor) if self.editor is not None else "export"
        tab = re.sub(r"[^A-Za-z0-9_.-]+", "_", self.workspace.tabText(self.workspace.currentIndex())).strip("_")
        path = self._export_path("Export image", fmt, f"{fmt.upper()} image (*.{fmt}{' *.tif' if fmt == 'tiff' else ''})",
                                 name=f"{name}_{tab}" if tab else name)
        if not path:
            return None
        views = None if headers else self.workspace.tab_views(root)
        try:  # painting must happen on the GUI thread: no run_busy here
            image_export.write(root, path, fmt, scale, dpi, views)
        except OSError as e:
            QMessageBox.critical(self, "Export Failed", f"{path}\n\n{e}")
            return None
        self.statusBar().showMessage(f"Exported {path}", 5000)
        return path

    def export_project(self):
        path = self._export_path("Export DNAtelier Project", "dnatelier", "DNAtelier Project (*.dnatelier)")
        return path and self._export(path, lambda: exports.save_project(self.editor, path, self.workspace.dump()))

    def export_submission(self):
        path = self._export_path("Export for NCBI submission (table2asn)", "tbl", "NCBI feature table + FASTA (*.tbl)")
        return path and self._export(path, lambda: exports.write_submission(self.editor, path))

    def export_selected(self):
        """Export > DNA > FASTA of the Selection (the whole sequence: export_text)."""
        ed = self.editor
        path = self._export_path("Export FASTA", "fasta", "FASTA (*.fasta *.fa *.fna)")
        if not path:
            return None
        name, seq = selection_name(exports.seq_id(ed), ed.start, ed.end, ed.length), ed.selected_sequence()
        return self._export(path, lambda: path.write_text(exports.fasta_text(name, seq), encoding="utf-8"))

    def export_plain(self):
        path = self._export_path("Export bases", "txt", "Text (*.txt *.seq)")
        return path and self._export(path, lambda: path.write_text(self.editor.doc.sequence() + "\n", encoding="utf-8"))

    def export_translated(self):
        ed = self.editor
        path = self._export_path("Export translation", "faa", "Protein FASTA (*.faa *.fasta)")
        name = selection_name(exports.seq_id(ed), ed.start, ed.end, ed.length)
        return path and self._export(path, lambda: path.write_text(
            exports.fasta_text(name, exports.translate(ed.selected_sequence())), encoding="utf-8"))

    def export_sam(self, a):
        path = self._export_path(f"Export {a.name} as SAM", "sam", "SAM (*.sam)", Path(a.name).stem)
        return path and self._export(path, lambda: a.bam.write_sam(str(path)))

    def export_primer_db(self):
        path = export_file(self)
        if path:
            self.statusBar().showMessage(f"Exported {path}", 5000)
        return path

    def export_primers_for_ordering(self):
        """The primers selected in the Primer Database tab when it is on view, else all of them."""
        tab = self.tool_tabs.get(db_tabs.TITLES[db_tabs.PRIMERS])
        export_for_ordering(self, tab.table.chosen() if tab is not None and tab.isVisible() and tab.table is not None else None)

    # ---- DNA lock --------------------------------------------------------------------------------------------------------
    def set_dna_locked(self, on):
        """Lock button / Edit > Lock DNA."""
        if self.editor is not None:
            self.editor.dna_locked = on
        self._show_lock(on)

    def _show_lock(self, on):
        self.lock_action.setChecked(on)   # the padlock icon shows the state (shut when pressed), the text stays "DNA"

    def set_circular(self, circular):
        """Circular button / Edit → Circular Sequence. Making a plasmid linear asks where to
        break it (that base becomes base 1) and warns about features the break cuts."""
        ed = self.editor
        if circular or not ed.circular:
            ed.set_circular(circular)
            return True
        if not ed.dna_editable():   # making it linear moves base 1: a change of the bases
            self.circular_action.setChecked(True)
            return False
        n = ed.length
        base, ok = QInputDialog.getInt(
            self, "Make Linear", f"Break the circle just before base (1–{n:,}):\n"
            "this base becomes base 1 (1 = keep the numbering).", ed.start + 1 if ed.start < n else 1, 1, n)
        cut = ed.features_cut_at(base - 1) if ok else []
        if ok and cut:
            names = ", ".join(f.label for f in cut[:8]) + ("…" if len(cut) > 8 else "")
            ok = QMessageBox.question(self, "Make Linear", f"Breaking before base {base:,} cuts through: {names}.\n\n"
                                      "They stay as two-part features. Break there anyway?") == QMessageBox.Yes
        if not ok:
            self.circular_action.setChecked(True)  # still circular
            return False
        ed.linearize(base - 1)
        return True

    def edit_current_feature(self):
        if self.editor.current_feature is None:
            self.statusBar().showMessage("Click a feature first.", 3000)
        else:
            edit_feature(self, self.editor, self.editor.current_feature)

    def set_origin_to_selection(self):
        """Edit → Set Origin to Selection Start: the first selected base (else the cursor) becomes base 1."""
        ed = self.editor
        if not ed.circular:
            self.statusBar().showMessage("Only a circular sequence has an origin to move.", 4000)
        elif not ed.set_origin(ed.start):
            self.statusBar().showMessage("The origin is already there, or the DNA is locked.", 4000)

    def _sync_display_actions(self):
        """The View menu ticks follow changes made in the display panel (and back)."""
        ed = self.editor
        self.enzymes_action.setChecked(ed.show_enzymes)
        self.translation_action.setChecked(ed.show_translation)
        self.complement_action.setChecked(ed.show_complement)
        self.cds_only_action.setChecked(ed.cds_only)

    def _show_range(self):
        """The From / To boxes follow the selection (not while their own typing is what changed it)."""
        if self.editor is not None:
            self.range_box.length = self.editor.length
        if self.editor is not None and not self._typing_range:
            self.range_box.show_range(*selection_range(self.editor.start, self.editor.end, self.editor.length))

    def _range_edited(self):
        """Typing in From / To changes the selection as it goes; text that is not yet a stretch (half typed, out of range) is left
        alone, without a message."""
        ed = self.editor
        if ed is None:
            return
        try:
            start, end = parse_range(self.range_box.text(), ed.length, ed.circular)
        except ValueError:
            return
        self._typing_range = True
        try:
            ed.select(start, end)
            ed.reveal.emit(ed.start)
        finally:
            self._typing_range = False

    def select_range(self, text=None):
        """The toolbar's range box (or `text`): select that stretch, or put the cursor after one base. A typing mistake is said
        in the status bar and the box keeps the text, to correct."""
        ed = self.editor
        if ed is None:
            return
        try:
            start, end = parse_range(self.range_box.text() if text is None else text, ed.length, ed.circular)
        except ValueError as e:
            self.statusBar().showMessage(str(e), 6000)
            return
        ed.select(start, end)
        ed.reveal.emit(ed.start)

    def copy_diagnostics(self):
        feedback.copy_diagnostics()
        self.statusBar().showMessage("Diagnostics copied to the clipboard (version, system, last log lines; no sequences).", 5000)

    def show_self_test(self):
        """Help > Troubleshooting > Self-Test: the checks that the editing, annotation and primer code is right."""
        from selftest import SelfTestPanel   # (imported here: it imports the tools)
        dialog = QDialog(self)
        dialog.setWindowTitle("Self-Test")
        dialog.resize(760, 520)
        layout = QVBoxLayout(dialog)
        layout.addWidget(SelfTestPanel())
        buttons = QDialogButtonBox(QDialogButtonBox.Close, rejected=dialog.reject)
        layout.addWidget(buttons)
        dialog.exec()

    def show_timings(self):
        """Help > Troubleshooting > Performance Timings: how long each step of drawing / editing takes."""
        if getattr(self, "timings", None) is None:
            self.timings = PerfWindow(self)
        self.timings.show()
        self.timings.raise_()

    def load_tracks(self, filters=TRACK_FILTER):
        """Import → tracks / reads: one or several files at once (Shift/Ctrl-click in the dialog). Several files form a group named
        after their folder."""
        paths, _ = QFileDialog.getOpenFileNames(self, "Load Tracks", "", filters)
        if len(paths) < 2:
            return [entry for entry in map(self.load_track, paths) if entry is not None]
        group = Path(paths[0]).parent.name or "Tracks"
        return [e for e in self.load_many([(p, group, None) for p in paths], "Load tracks") if e is not None]

    def load_many(self, files, title, said=None):
        """Load [(path, group, name or None)]: the loaded track of each file, or None. The Alignment views are drawn once at the end,
        not after each file (200 tracks redrawn 200 times took most of a minute; the rest of the window still paints under the
        questions a file may ask), and what goes wrong is said in one message at the end (`said`: what to say there already)."""
        said = [] if said is None else said
        self.set_genome_visible(True)
        views = self.workspace.views(GenomeView)
        for v in views:
            v.setUpdatesEnabled(False)
        # Several files: all opened at once in a thread pool, then taken in turn (the questions a file asks stay one at a time).
        paths = [path for path, _, _ in files]
        read = run_busy(self, f"Reading {len(paths)} files…", lambda: track_files.read_many(paths)) if len(paths) > 2 else {}
        try:
            loaded = [self.load_track(path, group=group, said=said, name=name, read=read) for path, group, name in files]
        finally:
            for v in views:
                v.setUpdatesEnabled(True)
        if said:
            shown = said[:30] + ([f"… and {len(said) - 30} more."] if len(said) > 30 else [])
            count = sum(e is not None for e in loaded)
            QMessageBox.warning(self, title, f"{plural(count, 'track')} of {len(files)} loaded.\n\n" + "\n\n".join(shown))
        return loaded

    def import_hub(self):
        """Import > Track Hub: pick a UCSC track hub and its tracks (hub_dialog), which copies their files (a hub on the internet:
        into the folder chosen, several at once; one on this computer: read where they are); then load them in the hub's groups,
        with its short labels and colours, those it hides at first hidden."""
        from hub_dialog import HubDialog
        if show_running(HubDialog.KEY):   # copies under way (or waiting behind their pill): their window, not a second one
            return
        dialog = HubDialog(self.window(), self.editor)
        dialog.accepted.connect(lambda: self._hub_copied(dialog))
        dialog.show()

    def _hub_copied(self, dialog):
        """The hub dialog is accepted (its copies are over, or none were needed): load the tracks. The file it was for may be closed by
        now: the genome goes to a new tab of the window in front, the tracks only on their file."""
        said = track_hub.unread(dialog.tracks)   # (listed in the dialog, not loaded: said again here)
        page = usable_page(self)
        if page is None:   # (no window is left)
            return
        if dialog.with_genome.isChecked():
            page._import_hub_genome(dialog.hub, dialog.genome.currentText(), dialog.genome_got, dialog.copied, said)
        elif page is self:
            self._load_hub_tracks(dialog.hub, dialog.copied, said)
        else:
            page.statusBar().showMessage(f"{dialog.hub.label}: the tracks were copied but not loaded, the file they were for is closed.", 10000)

    def _import_hub_genome(self, hub, genome, got, copied, said):
        """The hub's genome (`got`: the FASTA file the dialog wrote and its sequences) opened in a new tab, the tracks loaded on it,
        and the whole saved as a new .dnatelier project (File > Save as Project asks where)."""
        fasta, lengths = got
        page = self.open_path(str(fasta))
        if page is None:
            return
        page._load_hub_tracks(hub, copied, said)
        if len(lengths) > 1:
            QMessageBox.information(
                page, "Import a Track Hub",
                f"{genome} has {len(lengths)} sequences. A project keeps the one that is open ({lengths[0][0]}); the others stay in\n{fasta}")
        page.save_project_as()

    def _load_hub_tracks(self, hub, copied, said):
        """Load the tracks of `hub` that were copied (`copied`: [(track, path or None, why not)]) on the open sequence."""
        said += [f"{t.label}: not copied ({why})" for t, path, why in copied if path is None]
        files = [(t, path) for t, path, _ in copied if path is not None]
        names = track_hub.local_names([t for t, _ in files])
        entries = self.load_many([(path, t.group, names[t.name]) for t, path in files], "Import a track hub", said)
        # Their look as the hub gives it: its short label, shown or hidden, its colour (a bigBed with itemRgb keeps its items' own).
        looks = {e.name: {"label": t.label, "shown": not t.hidden, **({"color": t.color} if t.color and not t.item_rgb else {})}
                 for (t, _), e in zip(files, entries) if e is not None}
        if looks:
            self.editor.track_layout.restyle_each(looks)
            for view in self.workspace.views(GenomeView):
                view.tracks_button.setChecked(True)   # (the panel lists them: many start hidden)
            hidden = sum(not look["shown"] for look in looks.values())
            self.statusBar().showMessage(f"{plural(len(looks), 'track')} loaded from {hub.label}"
                                         + (f"; {hidden} hidden, as the hub has them: tick them in the Tracks panel" if hidden else ""), 10000)

    def load_track(self, path, seqid=None, quiet=False, types=None, fields=None, group=None, said=None, name=None, read=None):
        """Add a GFF3/GTF/BED/bigBed/VCF file as a track of the genome view (and to Find), a bigWig/bedGraph/wig file as a
        signal track, or a BAM file as coverage + reads (track_files.load, with the window's questions). `quiet`: no questions:
        None when the track has nothing for this sequence. `types`, `fields`: the feature types and extra fields to keep (a
        project's; track_import.ALL: everything); None: asked for a GFF/GTF file. `group`: the group of the Alignment view it
        goes in. `said`: a list that collects the warnings (one message for many files: load_tracks) instead of a message each.
        `name`: the track's name (a project's, so its rows keep their place and look), else the file's. `read`: files already
        opened ({path: reader or OSError}: track_files.read_many)."""
        ed = self.editor
        file_name = Path(path).name

        def warn(title, text):
            if said is not None:
                said.append(f"{file_name}: {text}")
            elif quiet:
                if title != "Empty track":   # (a reload on another record: the status bar lists the tracks with no data)
                    ed.error.emit(f"{file_name}: {text}")
            else:
                QMessageBox.warning(self, title, f"{path}\n\n{text}")

        def pick_seq(seqs):   # no sequence of the file is named like this one: the only one (warned if it differs), or ask
            if quiet or len(seqs) == 1:
                return None if quiet else seqs[0]
            seqid, ok = QInputDialog.getItem(self, "Track Sequence", f"Which sequence of {file_name} is {ed.doc.name}?", seqs, 0, False)
            return seqid if ok else None

        def pick_types(track):   # every type with its number of lines
            dialog = track_import.TrackImportDialog(self, file_name, track.types(), track_import.detected_fields(track))
            return dialog.choice() if dialog.exec() == QDialog.Accepted else None

        def circularize(text):
            return ask(self, "Features across the origin", text, [("circular", "Make Circular and Re-import"), ("as_is", "Import as Is")],
                       "circular", "Import as Is leaves them out.") == "circular" and self.set_circular(True)

        track = (read or {}).pop(path, None)
        if track is None:
            try:
                track = run_busy(self, f"Reading {file_name}…", lambda: track_files.read(path, track_files.track_kind(path)))
            except OSError as e:
                track = e
        entry, _ = track_files.load(ed, path, name, seqid, types, fields, group, track, warn, pick_seq,
                                    None if quiet else pick_types, None if quiet else circularize)
        if entry is not None:
            self.set_genome_visible(True)
        return entry

    def remove_tracks(self):
        """File > Remove Tracks: every annotation / variant track and read alignment loaded on this sequence (the files are not
        touched; it cannot be undone, so it asks first)."""
        ed = self.editor
        if ed.loaded():
            track_panel.confirm_remove(self, ed, ed.loaded())

    def go_to_hit(self, record, start, end):
        """Genome-wide search result: open its sequence if needed, then select it."""
        ed = self.editor
        if record and record != ed.fasta_record and not self.load(ed.path, record):
            return
        self.editor.select(start, end)
        self.editor.reveal.emit(start)

    def _place_tip(self):
        """The grey tip shows when no message and no process pill takes the status bar."""
        self.tip_label.setVisible(not self.statusBar().currentMessage() and not self.process_bar.has_pills)

    def autosave(self):
        """Write a recovery copy if there are changes since the last one. Never touches
        the user's file: that only happens on Save."""
        ed = self.editor
        if ed is None or not ed.doc.modified or ed.version == self.autosaved_version:
            return
        if self._autosaving is not None:   # the last one is still being written
            return
        target, version, gen = autosave_path(ed.path, ed.fasta_record), ed.version, self._autosave_gen
        ed._write_display()   # (here, on the GUI thread: the document is not written to from the autosave's thread)

        def write():
            try:
                ed.doc.write_genbank(str(target), ed.file_primer_features())
            except OSError as e:   # a full disk...: said in the status bar
                return e

        def done(error):
            self._autosaving = None
            if gen != self._autosave_gen:   # saved, closed or another file opened meanwhile: this copy is not wanted
                autosave.drop(target)
                return
            if error is not None:
                if ed.version == version:   # (else an edit tore what was written: the next autosave writes it again, unannounced)
                    self.statusBar().showMessage(f"Autosave failed: {error}", 5000)
                return
            autosave.remember_source(target, ed.path)
            if self.autosave_file not in (None, target):
                self._drop_autosave()  # file was renamed by Save As
            self.autosave_file, self.autosaved_version = target, version

        # (in a thread, from a copy of the document taken there: the window goes on meanwhile, edits included)
        self._autosaving = in_background("Autosave", write, done)

    def _drop_autosave(self):
        if self._autosaving is not None:
            self._autosaving.join()   # a recovery copy being written must not land after it is dropped
        self._autosave_gen += 1
        self.autosaved_version = None   # no copy any more: if this document stays open and unsaved, the next autosave writes one
        if self.autosave_file is not None:
            autosave.drop(self.autosave_file)
            self.autosave_file = None

    def tab_title(self):
        """Its file tab: the file name, with a dot before it while there are unsaved changes."""
        if self.editor is None:
            return "Empty"
        return (UNSAVED if self.has_unsaved() else "") + self.editor.path.name

    def record_lengths(self):
        """The length of each sequence of the file (one for most files; none while the page is empty): the Files panel's size."""
        ed = self.editor
        if ed is None:
            return []
        return [n for _, n in ed.fasta_records] if len(ed.fasta_records) > 1 else [ed.length]

    def focus_view(self):
        if self.editor is not None:
            self.sequence_view.setFocus()

    def file_mode_changed(self):
        """The number of files in the window, or open_in_tabs(), changed: which close keys and tab keys work."""
        several = self.host is not None and len(self.host.files.pages) > 1
        tabs = open_in_tabs() or several
        self.close_tab_action.setVisible(tabs)
        self.close_tab_action.setShortcut(QKeySequence("Ctrl+W") if tabs else QKeySequence())
        self.close_window_action.setShortcut(QKeySequence("Ctrl+Shift+W") if tabs else QKeySequence.Close)
        for a in self.file_tab_keys:
            a.setEnabled(several)

    def move_to_new_window(self):
        """The file of this tab in a window of its own: saved first if it has changes or no file yet (the new window reads the
        file), then this tab closes."""
        ed = self.editor
        if ed is None:
            return
        if self.has_unsaved() or self.file_path() is None:
            if QMessageBox.question(self, "Move to New Window", f"{ed.path.name} must be saved first: the new window opens the "
                                    "saved file.", QMessageBox.Save | QMessageBox.Cancel) != QMessageBox.Save or not self.save():
                return
        path, record = self.file_path(), ed.fasta_record
        if path is None:
            return
        win = new_window()
        if not win.load(str(path), record):
            win.window().close()
            return
        self.host.close_page(self, ask=False)

    def file_path(self):
        """The file this page shows, None while it has none (nothing open, or not saved yet)."""
        return None if self.editor is None or self.editor.untitled else self.editor.path

    def has_unsaved(self):
        return self.editor is not None and (self.editor.doc.modified or any(d.modified for d in self.record_docs.values()))

    def confirm_cancel_checkup(self):
        """True when no Plasmid Checkup is in progress here, or the user cancels it: leaving the file (another file, another record, another tab of
        files) throws the checkup's working copy away, so it is asked first, No by default. The document was never changed by it."""
        running = [p.view for p in self.workspace.panes() if isinstance(p.view, CheckupPanel) and p.view.in_progress] if self.workspace else []   # (an empty page has no panes)
        if running and QMessageBox.question(self, "Plasmid Checkup", CANCEL_QUESTION, QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes:
            return False
        for panel in running:
            panel.cancel()
        return True

    def confirm_discard(self):
        """True if it is OK to drop the current document (saved, or user agreed)."""
        if not self.has_unsaved():
            return True
        away = [n for n, d in self.record_docs.items() if d.modified]   # other records of the file, edited earlier
        answer = QMessageBox.question(
            self, "Unsaved Changes", f"Save changes to {self.editor.path.name}?"
            + (f"\n\nAlso edited: {', '.join(away)}." if away else ""),
            QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel)
        if answer == QMessageBox.Save:
            return self.save()
        return answer == QMessageBox.Discard

    def shut_down(self):
        """The window is closing (confirm_discard said yes): the recovery copy goes, the terminals end."""
        self.autosave_timer.stop()   # (else a discarded file's changes are autosaved again, and offered back at its next opening)
        self._drop_autosave()
        for terminal in self.workspace.views(Terminal) if self.workspace is not None else []:
            terminal.close_session()

    # ---- editing commands ----------------------------------------------------------
    def _update_undo_actions(self):
        """Edit > Undo / Redo say what they will undo or redo ("Undo Inserted 5 bp at 301"), greyed when there is nothing."""
        from history_panel import describe
        ed = self.editor
        if getattr(ed, "file_history", None) is not None:
            undo, redo = ed.file_history.steps(ed.file_histories())
            undo, redo = [step for _, step in undo], [step for _, step in redo]
        else:
            undo, redo = ed.doc.history()
        for a, verb, steps, step in ((self.undo_action, "&Undo", undo, undo[-1] if undo else None),
                                     (self.redo_action, "&Redo", redo, redo[0] if redo else None)):
            words = describe(step) if step is not None else ""
            words = words if len(words) <= 40 else words[:39] + "…"
            a.setText(f"{verb} {words.replace('&', '&&')}" if words else verb)   # (a "&" of the words is not a mnemonic)
            a.setEnabled(bool(steps))

    def clipboard_action(self, verb):
        """Edit > Cut / Copy / Paste / Select All on what has the keyboard focus: a text field or table its own way, the sequence
        (or any view of the document) through the editor, as its keys do."""
        w = self.focusWidget()
        own = {"cut": "cut", "copy": "copy", "paste": "paste", "select_all": "selectAll"}[verb]
        if w is not None and not isinstance(w, SequenceView):
            target = w.lineEdit() if hasattr(w, "lineEdit") and callable(w.lineEdit) and w.lineEdit() is not None else w
            if callable(getattr(target, own, None)):
                cleaner = getattr(target, "_paste_cleaner", None)
                (cleaner.paste if verb == "paste" and cleaner else getattr(target, own))()
                return
        ed = self.editor
        if ed is None:
            return
        clipboard = QGuiApplication.clipboard()
        if verb == "copy":
            clipboard.setMimeData(ed.copy_mime())
        elif verb == "cut" and ed.end > ed.start:
            clipboard.setMimeData(ed.copy_mime())
            ed.backspace()
        elif verb == "paste":
            ed.paste_mime(clipboard.mimeData())
        elif verb == "select_all":
            ed.select(0, ed.length)

    def copy_reverse_complement(self):
        QGuiApplication.clipboard().setMimeData(self.editor.copy_reverse_complement_mime())

    def focus_find(self):
        self.search_bar.focus()

    def find_next(self):
        self.search_bar.step(1)

    def find_previous(self):
        self.search_bar.step(-1)

    def go_to(self):
        ed = self.editor
        pos, ok = QInputDialog.getInt(self, "Go to Position", f"Cursor after base (0–{ed.length:,}):", ed.start, 0, ed.length)
        if ok:
            self.select_range(str(pos))   # the same reading as the toolbar's box: one number N -> the cursor after base N
            self.sequence_view.setFocus()

    # ---- status --------------------------------------------------------------------
    def _update_title(self):
        if self.editor is None:
            self.setWindowTitle(project.NAME)
            return
        star = "*" if self.editor.doc.modified else ""
        self.circular_action.setChecked(self.editor.doc.circular)
        self.setWindowTitle(f"{star}{self.editor.path.name} ({self.editor.length:,} bp) — {project.NAME}")
        self._update_status()

    def _update_status(self):
        ed = self.editor
        if ed.end > ed.start:
            gc = ed.gc_percent()
            end = ed.end - ed.length if ed.wraps else ed.end
            text = f"{ed.start + 1:,}–{end:,}  ({ed.end - ed.start:,} bp{' across the origin' if ed.wraps else ''}, GC {gc:.1f}%"
            t = melting_temp(ed.selected_sequence()) if ed.end - ed.start <= 60 else None
            self.status.setText(text + (f", Tm {t:.1f} °C)" if t is not None else ")"))
        else:
            where = "Cursor at start" if ed.start == 0 else f"Cursor after base {ed.start:,}"
            self.status.setText(f"{where}  ·  {ed.length:,} bp")


def new_window():
    """A window (a FileHost) with one empty page, shown. Returns the page."""
    host = FileHost(MainWindow)
    page = host.new_page()
    host.show()
    return page


WELCOME_FLAG = "--welcome"


def open_handed_over(files):
    """Files another launch of the program handed to this running one: opened as View > Open Files in Tabs says (tabs of the window
    last used, or a window each), and that window shown in front."""
    host = last_host()
    target = host.files.current if host is not None else new_window()
    shown = target
    for path in files:
        shown = target.open_path(path) or shown
    window = shown.window()
    window.setWindowState(window.windowState() & ~Qt.WindowMinimized)
    window.show()
    window.raise_()
    window.activateWindow()


def start_up_questions(win, force_welcome=False):
    """Over the open window, one after the other (never three dialogs at once): the welcome page (always with force_welcome, the
    --welcome option), then the question about opening sequence files with this program, then (when updates are switched on) the
    silent update check."""
    def then_associations(*_):
        question = file_assoc.ask_at_startup(win)
        if question is not None:
            question.finished.connect(then_updates)
        else:
            then_updates()

    def then_updates(*_):
        updater.startup_check(win, **win.update_hooks())

    welcome = show_at_startup(win, force=force_welcome)
    if welcome is not None:
        welcome.finished.connect(then_associations)
    else:
        then_associations()


# Files the program reads from its own folder at run time (the DATA of packaging/DNAtelier.spec): a build that misses one fails on that
# feature only, so the smoke test asks the program itself whether it finds them.
BUNDLED_FILES = ("parts/ncbi_vectors.tsv", "parts/engineering_proteins.tsv", "tools.toml", "sponsors.json", "vendor/3Dmol-min.js",
                 "vendor/3Dmol.LICENSE", "logo/icon_256.png", "logo/wordmark.png", "logo/wordmark_dark.png")


def write_smoke_report(win, path):
    """For the smoke test of a build: the window's title, the file and sequence it shows, and the bundled files it cannot find, as
    JSON in `path`. (Only when DNATELIER_SMOKE_REPORT is set: nothing is written otherwise.)"""
    import json
    here = Path(__file__).parent
    ed = win.editor
    report = {"title": win.windowTitle(), "file": str(ed.path) if ed is not None else None,
              "sequence": ed.doc.name if ed is not None else None, "length": ed.length if ed is not None else 0,
              "missing": [f for f in BUNDLED_FILES if not (here / f).exists()], "frozen": bool(getattr(sys, "frozen", False)),
              "platform": sys.platform, "qt": qVersion()}
    fileio.write_text(path, json.dumps(report, indent=1))


def app_icon():
    """The window and taskbar icon: one picture per size (packaging/make_icon.py makes app/logo/icon_*.png)."""
    icon = QIcon()
    for png in Path(__file__).with_name("logo").glob("icon_*.png"):
        icon.addFile(str(png))
    return icon


if __name__ == "__main__":
    if sys.argv[1:2] in (["--register-file-types"], ["--unregister-file-types"]):   # run by the installer (packaging/DNAtelier.iss): no window
        try:
            file_assoc.register() if sys.argv[1] == "--register-file-types" else file_assoc.unregister()
        except (OSError, RuntimeError):
            sys.exit(1)
        sys.exit(0)
    if sys.argv[1:2] == ["--set-cores"]:   # run by the installer's CPU cores page: saves the answer, no window
        from PySide6.QtCore import QCoreApplication
        QCoreApplication.setApplicationName(project.NAME)   # (the data folder, as below)
        storage.prepare()   # (the installer runs this first: a renamed program must still find the previous name's data)
        try:
            tool_settings.set_value(tool_settings.PERFORMANCE, "cores", max(1, min(int(sys.argv[2]), tool_settings.CPUS)))
        except (IndexError, ValueError):
            sys.exit(1)
        sys.exit(0)
    if sys.platform == "win32":   # own taskbar button and icon, also when run from source (otherwise it groups under python.exe)
        import ctypes
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(project.NAME)
    app = QApplication(sys.argv)
    app.setWindowIcon(app_icon())
    limit_tall_boxes(app)
    app.setApplicationName(project.NAME)   # the data folder is then %APPDATA%\DNAtelier whether run from source or as the exe
    storage.prepare()   # before anything reads (or makes) the data folders
    tool_settings.stamp_format()
    system_certs.use_system_certificates()   # before the first online request (see system_certs)
    # Already running: this launch only hands its files over (full paths: they are relative to where it was started) and ends.
    files = [os.path.abspath(a) for a in sys.argv[1:] if a != WELCOME_FLAG]
    if single_instance.send_to_running(files):
        sys.exit(0)
    listener = single_instance.Listener()
    feedback.setup_logging()
    QTimer.singleShot(3000, autosave.sweep)   # recovery copies of files that are gone (see autosave.py), once the window is up
    theme.apply(theme.saved(), remember=False)
    win = new_window()
    # Options: --welcome opens the start page even if it was shown today or turned off. Anything else is a file to open.
    listener.files.connect(open_handed_over)
    QTimer.singleShot(0, lambda: start_up_questions(win, force_welcome=WELCOME_FLAG in sys.argv[1:]))
    for path in files:   # the first into the empty window, the others as the tabs / windows setting says
        win.open_path(path)
    if os.environ.get("DNATELIER_SMOKE_REPORT"):   # the smoke test of a build (scripts/smoke_unix.py) reads what the program shows
        QTimer.singleShot(1500, lambda: write_smoke_report(win, os.environ["DNATELIER_SMOKE_REPORT"]))
    code = app.exec()
    feedback.teardown_logging()
    sys.exit(code)
