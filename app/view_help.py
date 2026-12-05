"""What the "?" and the cog next to a pane's view picker show, one entry per view of the picker (workspace.py: VIEWS and
TAB_TOOLS). Edit the texts here.

HELP[view]  - the quick guide: 6-9 bullet lines, plain language, taken from the guide (docs/guide/DNAtelier-guide.md).
GUIDE[view] - the anchor of that view's section in the guide, for the "Read more" link.
Every key gesture below is one the code handles (see also shortcuts.py, which lists them for Help > Keyboard Shortcuts).
"""
from html import escape

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QMessageBox

import project
import tool_settings

GUIDE_URL = f"{project.REPO_URL}/blob/main/docs/guide/DNAtelier-guide.md"
MORE = "More: Help > Keyboard Shortcuts (F1) and the guide."

HELP = {
    "Sequence": [
        "Both strands as letters, with features (coloured bars), primers (arrows), cut sites and, if switched on, CDS translations.",
        "Click to place the cursor; drag, Shift+click or Shift+arrows to select; Ctrl+A selects all.",
        "Type A C G T N to edit (R, Y... can only be pasted). Ctrl+C / X / V copy, cut, paste: features come along. Ctrl+Shift+C copies the reverse complement.",
        "Edits are marked until you save: new bases in blue, a small ^ where bases were deleted.",
        "Click a feature or primer to select it; double-click to edit it; hover for details.",
        "Right-click selected bases: add a feature or primers, Translate, Isolate as New Sequence, Test Synthesis.",
        "The DNA lock (toolbar) stops every change to the bases; the History (Ctrl+H) lists every change and goes back to before any of them.",
        "Ctrl+wheel (or Ctrl+= / Ctrl+-) changes the letter size; Ctrl+0 resets it.",
    ],
    "Map": [
        "The whole sequence as a circle (plasmid) or a line, with its features, the scale and the selection.",
        "Click a feature to select it (its name shows on hover); double-click to edit it.",
        "Click or drag the backbone to place the cursor or select bases.",
        "Right-click a feature to edit, delete, hide or show its translation.",
        "A file with several chromosomes lists them here: a click opens one.",
        "Linear map: the wheel zooms at the pointer (or use the slider); Shift+wheel or middle-drag pans. Its zoom is separate from the Sequence view's.",
        "The selection is shared with every other view.",
    ],
    "Alignment": [
        "A genome-browser view of the sequence: the bases, features and primers, then your tracks (reads, coverage, variants, annotations, signals).",
        "Wheel scrolls the tracks; Ctrl+wheel zooms at the pointer; drag, or Shift+wheel, pans; double-click zooms in; Shift+drag selects bases.",
        "Type a position, a range (12,000-15,000) or a name in the locus box and press Enter. Click the overview bar to jump.",
        "Import > Tracks loads BAM, BED, GFF/GTF, VCF, bigWig, bigBed, bedGraph or a UCSC hub. The Tracks panel (first button) shows, hides, reorders, groups and restyles them; Fit squeezes them into the pane.",
        "A BAM gives coverage, a variants row and the reads: mismatches in the base's colour, purple insertions, faded MAPQ 0. Click a read for its details.",
        "Right-click a variant: Change the Sequence to Match, or Annotate This Variant. Reads are drawn under 30 kb; the settings (cog) set the thresholds.",
        "Right-click a track for its display, scale, colour and group; a signal for Bars, Line or Heatmap and Regions Above Threshold; an item for Add as Feature; a track for Copy to Features.",
        "Right-click a selection or the ruler: highlight it, recap every track there, export it as an image. To hide a track use its eye in the Tracks panel.",
        "Tracks are not edited here and do not follow edits of the sequence; only a .dnatelier project keeps them.",
    ],
    "Features": [
        "Lists every feature: name, type, location, length, strand, and a box to show or hide it.",
        "Type in the filter box to narrow the list; right-click a column title to keep only some values; click a title to sort.",
        "Click a row to select the feature in every view (Ctrl/Shift+click for several); double-click to edit it.",
        "Delete removes the selected features (one undo step).",
        "Right-click: delete, hide, Add to Features Database, Show only Type = X. A CDS also has Copy Translation, Show Translation and Recode CDS.",
        "Hiding is a display choice: the feature stays in the file.",
    ],
    "Primers": [
        "Lists the primers that bind this sequence, one row per primer; open one (▸) to see each binding site.",
        "Click a row to select the primer on the sequence; double-click to edit it. The eye column draws or hides it.",
        "The columns give the sequence (a lower-case start is a tail), length, the Tm of the bases that anneal, how it matches here, and the worst hairpin or dimer.",
        "New… and Edit… open the primer dialog; Database… opens the full list.",
        "Right-click: Edit, Delete from Primer Database, Import to This Sequence, Hide in This File, Hide This Site.",
        "Options sets the PCR conditions and how a binding site is found; the background genome is picked in the Background genome box above the views.",
    ],
    "Protein": [
        "The amino acids of the selected CDS, or of the selected DNA in the frame you choose (+1 to −3). Click a CDS in any view to show it.",
        "Length, mass, isoelectric point and charge are shown below the letters (computed up to the first stop).",
        "Select letters to select their codons in the DNA; what you select in the DNA is marked here.",
        "The legend on the right switches the tracks under the letters: hydrophobicity, size, charge, property, and structure and confidence once you have a model.",
        "3D structure... finds a model (AlphaFold, PDB, ESMFold or your own command) and says which service gets the sequence before it asks; click a residue to select it.",
        "Right-click a CDS: Copy Translation. The genetic code is in the toolbar and in Settings; a CDS with /transl_table keeps its own.",
        "This view is work in progress.",
    ],
    "PCR": [
        "Left: the template, editable. Middle: the primers. Right: the product, read only.",
        "Pick a forward and a reverse primer that bind the template, or select a region on the left and press Design (Tm, length and search window above the button).",
        "Design lists the best 5 pairs with Tm, product size, penalty and notes; the checks of the chosen pair show below.",
        "The last choice (a primer in a list, or a designed pair) is the one shown on the right.",
        "Click a primer on the template (then Shift+click one on the other strand) to choose it in the lists.",
        "Open Product makes the product a new sequence; Save Pair to Primer Database keeps a designed pair.",
        "With a search window of 0 the product is exactly the region.",
    ],
    "Spacer Finder": [
        "Lists Cas9 / Cas12a guides (SpCas9 NGG, SaCas9 NNGRRT, Cas12a TTTV) with the PAM, on both strands, in the selection or the whole sequence.",
        "Choose the nuclease and Look in, then Find Guides. Both change the list by themselves.",
        "Score is a checklist (GC, TTTT, runs), not a prediction of cutting; 70 or more passes.",
        "Click a row to select the site and draw the cut on the sequence.",
        "Check Specificity counts other near-matches (up to the mismatches you set) here and in the background genome; the verdict is ✓, ? or ✗.",
        "Add Selected as Feature marks the guide, its PAM and the cut as one undo step. The background genome is the one picked in the Background genome box above the views.",
    ],
    "Local Align": [
        "Aligns a pasted sequence (plain bases or FASTA, up to 200,000 bp) to the open one, both strands.",
        "Paste from Clipboard, then Align. Align Clipboard in the Tools menu does both.",
        "Each matching piece is a row, in query order, with strand, identity, differences and how it follows the last piece (an inversion, a deletion...). At most 30 pieces.",
        "Click a row to select its span; the hits also appear as a Query hits row in the Alignment view.",
        "Compare with a second sequence gives a pairwise alignment and a dot plot of the stretches they share (the same sequence twice finds its repeats).",
        "Folder aligns the query against every sequence file in a folder.",
        "The Multiple alignment tab lines up several sequences (records of this file, files you pick, or the open sequence plus the selection): conservation colours, a consensus row, identity to the reference. Click a column to go there.",
        "The built-in aligner lays every sequence on the first one and finds moved, inverted and copied stretches at any distance (a strip under the row marks them); for MAFFT or Clustal Omega use the Terminal.",
    ],
    "Detect ORFs": [
        "Finds ATG-to-stop open reading frames on both strands, across the origin of a circle. After each stop only the longest is listed.",
        "Set the minimum length at the top (100 amino acids by default).",
        "A row is predicted, or annotated when a CDS on that strand has the same stop: click it to select the feature or the ORF.",
        "Add Selected as CDS Features annotates the ones you pick.",
        "Find in translations looks for a protein motif in every CDS and ORF.",
        "Options: the genetic code and whether GTG, TTG... can start an ORF. An ORF that runs off a linear end is not listed.",
    ],
    "Digest": [
        "Where restriction enzymes cut, and the fragments they give. The sequence is never changed.",
        "Tick enzymes (the filter box searches names, aliases and sites; the criteria are those of the Display panel).",
        "Click a fragment to select it in every view; hover a cut for its picture and overhang.",
        "The virtual gel shows each digest against a ladder: click the ladder to choose another.",
        "＋ adds another digest as a new lane to compare.",
        "Blocking by Dam, Dcm or CpG methylation is not modelled.",
    ],
    "Detect Features": [
        "Finds known parts (promoters, terminators, origins, tags, resistance genes...) from the built-in and your own library, both strands, offline.",
        "pLannotate (optional, installed once) adds its larger databases; the summary says which engine found what.",
        "Click a row to select the bases it would annotate. New hits are ticked; terminators, origins and misc types are listed but left unticked.",
        "Add Ticked Features adds them as one undo step, each with a note on where it came from.",
        "The cog sets the minimum identity and length. Sources chooses the libraries.",
    ],
    "Plasmid Checkup": [
        "Traces each transcription unit and says whether each CDS should be expressed, from annotated features, library parts and predicted promoters, RBS and terminators.",
        "Verdicts: Expressed, Likely, Unlikely or Not expressed, with the reason; the codon adaptation index uses the codon usage table you chose.",
        "Select a row to select it in the sequence. The drawn features are temporary.",
        "Add as features puts the units on the map.",
        "It checks the design, not expression levels. The cog tunes the motif prediction.",
    ],
    "Assembly": [
        "Plans a Gibson / HiFi, Golden Gate or restriction / ligation assembly of up to 12 fragments (KLD is on the same menu).",
        "Click a fragment box to take its DNA from an open or recent file: a copy, whole or a selected stretch, or the PCR product of two primers.",
        "Right-click a fragment: source, move, reverse complement, destination vector.",
        "Junction pills show whether the ends fit (✓ ? ✗); click one for the details.",
        "Design Primers adds the tails the method needs; Save Primers to Database keeps them.",
        "Perform Assembly (enabled when every junction fits) opens the product as a new unsaved sequence. Source files are never changed.",
        "Golden Gate and Recombineering are work in progress.",
    ],
    "Recombineering": [
        "Replaces or deletes a region of a circular genome with a cassette (λ Red).",
        "Cassette: click its box, choose the file, select the stretch to insert, press Use.",
        "Target (the genome): choose its file, select the region to replace (nothing selected inserts at the cursor), press Use.",
        "Design Primers gives the cassette the target's homologies (50 bp by default) as 5' tails.",
        "Right-click the cassette to reverse complement it. Perform Edition saves the primers and opens the edited genome.",
        "This tool is work in progress.",
    ],
    "Synthesis": [
        "Will a synthesis company make this DNA quickly? Paste bases, or use the selection or the whole sequence.",
        "The Synthesis Success Calculator (Salis lab model) runs on this computer and needs ViennaRNA (Install ViennaRNA…).",
        "Each measure in its table says what it counts: long repeats, hairpins, GC-poor or GC-rich stretches, extreme melting temperatures; hover a row to see where.",
        "It reads the sequence as a straight piece and takes about 10 s per 1,000 bases.",
        "IDT's own complexity screen sends the sequence and your login to idtdna.com, only when you press its button and confirm.",
    ],
}

# The section of the guide that recaps each view (anchors of docs/guide/DNAtelier-guide.md).
GUIDE = {
    "Sequence": "c6-s1", "Map": "c7-s1", "Alignment": "c8-s2", "Features": "c9-s4", "Primers": "c10-s3", "Protein": "c11-s2",
    "PCR": "c12-s1", "Spacer Finder": "c15-s1", "Local Align": "c16-s1", "Detect ORFs": "c17-s1", "Digest": "c14-s2",
    "Detect Features": "c18-s1", "Plasmid Checkup": "c18-s2", "Assembly": "c13-s2", "Recombineering": "c13-s3",
    "Synthesis": "c19-s1",
}
# Terminal has no entry yet: its guide section is c20-s2.


def help_text(view):
    """The guide of `view` as plain text, one bullet per line, then where to find more."""
    return "\n".join(f"• {line}" for line in HELP.get(view, [])) + f"\n\n{MORE}"


def help_html(view):
    """The same as a list, with a link to the view's section of the guide."""
    items = "".join(f"<li>{escape(line)}</li>" for line in HELP.get(view, []))
    link = f" <a href='{GUIDE_URL}#{GUIDE[view]}'>Read more in the guide</a>." if view in GUIDE else ""
    return f"<ul style='margin-left:-24px'>{items}</ul><p>{escape(MORE)}{link}</p>"


def options_tip(view):
    """Tooltip of the cog: what it opens."""
    return f"Options of this view (Tools > Settings > {tool_settings.LABELS.get(view, view)})"


def open_options(window, view):
    """Open the Settings page of `view` (it says so when the view has no options)."""
    window.open_settings(view)


def show_view_help(parent, view):
    """The "?" popup: the view's guide and a Close button (Enter / Esc close it)."""
    box = QMessageBox(QMessageBox.NoIcon, f"{view}: Quick Guide", help_html(view), QMessageBox.Close, parent)
    box.setTextFormat(Qt.RichText)
    box.setTextInteractionFlags(Qt.TextBrowserInteraction)
    box.setStyleSheet("QLabel { min-width: 640px; }")   # wide, so the longer guides are not a tall column
    box.exec()
