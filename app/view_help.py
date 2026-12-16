"""What the "?" and the cog next to a pane's view picker show: one entry per view of the picker (workspace.py: VIEWS and
TAB_TOOLS) and per database tab. Edit the texts here; `view_help_window.py` lays them out.

Each entry is a short version of that view's section of the guide (docs/guide/DNAtelier-guide.md), in four parts: what you
see, what you can do, what is good to know, and the controls. Every key gesture written below is one the code handles
(shortcuts.py lists them all for Help > Keyboard Shortcuts). `anchor` is where "Read the full section" opens the guide,
and a test checks that every view has an entry and that its anchor is in the guide.
"""
import re
from types import SimpleNamespace

import tool_settings


def section_of(anchor):
    """"chapter 6" from the anchor "c6-s1": what the footer button of the window says it opens."""
    chapter = re.match(r"c(\d+)-s\d+", anchor)
    return f"chapter {chapter.group(1)}" if chapter else "the guide"


def entry(one_line, see, do, good, controls, anchor):
    """One view's quick guide. `one_line`: what the view is, in a sentence. `see` / `do` / `good`: the lines of the three
    sections. `controls`: [(keys, what they do)]. `anchor`: that view's section of the guide."""
    return SimpleNamespace(one_line=one_line, see=list(see), do=list(do), good=list(good), controls=list(controls),
                           anchor=anchor, section=section_of(anchor))



# What every table of the program offers (data_table.py), written once and put at the end of the controls of each view that is
# mostly a table. Value filtering is offered on the columns that hold categories, not on names, positions or measured numbers.
TABLE = [("Click a column title", "Sort by it; click again to reverse"),
         ("Right-click a column title", "Show only some of its values (a filtered column ends with ▼)"),
         ("Ctrl+C, or Copy Rows", "Copy the selected rows, or all of them, with their titles")]
# The same, without Copy Rows: the Features and Primers views and the two databases have their own right-click menu instead.
SORT_AND_FILTER = TABLE[:2]


ENTRIES = {
    "Sequence": entry(
        "Both strands as letters, with everything that sits on them: features, primers, cut sites and translations.",
        ["Both strands, numbered, with the features as coloured bars, the primers as arrows and a cut where an enzyme cuts.",
         "The translation under a CDS when it is switched on, and the selection, which is the same in every view.",
         "Bases changed since the last save: blue letters, and a small <b>^</b> where bases were deleted."],
        ["Place the cursor, select bases, and type A C G T N to edit them (R, Y and the rest can only be pasted).",
         "Copy, cut and paste carry the features along; Ctrl+Shift+C copies the reverse complement.",
         "Click a feature or a primer to select it, double-click to edit it, hover it for its details.",
         "Right-click a selection to add a feature or primers, translate it, isolate it as a new sequence or test its synthesis."],
        ["The DNA lock in the toolbar stops every change to the bases.",
         "Editing moves the features with the bases, join and complement included; nothing reaches the file until you save.",
         "The History (Ctrl+H) names every change and goes back to before any of them."],
        [("Click, drag", "Place the cursor, or select bases"),
         ("Shift+click, Shift+arrows", "Take the selection further"),
         ("Ctrl+A", "Select everything"),
         ("Ctrl+C, Ctrl+X, Ctrl+V", "Copy, cut, paste, with the features"),
         ("Ctrl+Shift+C", "Copy the reverse complement"),
         ("Double-click", "Edit the feature or primer under the pointer"),
         ("Ctrl+H", "The History of every change"),
         ("Ctrl+wheel, Ctrl+= / Ctrl+-", "Letter size (Ctrl+0 puts it back)")],
        "c6-s1"),
    "Map": entry(
        "The whole sequence at once: a circle for a plasmid, a line for a chromosome, with its features and the selection.",
        ["Every feature as an arrow or a box with its name, the scale around it, and the selection drawn on the backbone.",
         "A file with several chromosomes lists them above the map: a click opens one."],
        ["Click a feature to select it everywhere, double-click to edit it, hover it for its name.",
         "Click or drag the backbone to place the cursor or to select bases.",
         "Right-click a feature to edit, delete or hide it, or to show its translation; a CDS also offers Show in Protein View."],
        ["The linear map's zoom is its own: the letters of the Sequence view do not follow it.",
         "A map of a whole genome leaves out the smallest features until you zoom in; it says so under the drawing."],
        [("Click, drag", "Place the cursor, or select bases on the backbone"),
         ("Wheel (linear map)", "Zoom at the pointer"),
         ("Shift+wheel, middle-drag", "Pan"),
         ("Double-click", "Edit the feature under the pointer")],
        "c7-s1"),
    "Alignment": entry(
        "A genome browser on this sequence: its bases, features and primers, and the tracks you load over them.",
        ["The sequence at the top, then your tracks: reads, coverage, variants, annotations and signals.",
         "A BAM gives three rows: coverage, the variants it finds, and the reads themselves, mismatches in the base's colour.",
         "The overview bar at the top says where you are in the whole sequence."],
        ["Load tracks with Import &gt; Tracks: BAM, BED, GFF/GTF, VCF, bigWig, bigBed, bedGraph or a UCSC hub.",
         "Type a position, a range (12,000-15,000) or a name in the locus box and press Enter.",
         "Right-click a variant to change the sequence to match it or to annotate it; right-click a track for its colour, "
         "scale and group, a signal for bars, line or heatmap.",
         "Show, hide, reorder, group and restyle many tracks at once in the Tracks panel (the first button)."],
        ["Reads are drawn under 30 kb; the cog sets that and the thresholds a variant must pass.",
         "Tracks are not edited here and do not follow edits of the bases; only a .dnatelier project keeps them with the file."],
        [("Wheel", "Scroll the tracks"),
         ("Ctrl+wheel, double-click", "Zoom at the pointer"),
         ("Drag, Shift+wheel", "Pan"),
         ("Shift+drag", "Select bases"),
         ("Click a read", "Its details")],
        "c8-s2"),
    "Features": entry(
        "Every feature of the file as a table: name, type, where it is, how long, which strand.",
        ["One row per feature, with a box that shows or hides it in the other views.",
         "A CDS whose domains were added to the file (Protein view) has a small arrow that folds and unfolds them, listed under it.",
         "The filter box above the list, and a ▼ on a column whose values you narrowed."],
        ["Click a row to select the feature everywhere (Ctrl or Shift+click for several); double-click to edit it.",
         "Delete removes the features you picked, as one undo step.",
         "Right-click for delete, hide, Add to Features Database, or Show only Type = X; a CDS also offers Show in Protein View, "
         "Copy Translation, Show Translation and Recode CDS.",
         "Type in the filter box to narrow the list to the names that match."],
        ["Hiding is a display choice: the feature stays in the file and in what you save.",
         "A feature with a fuzzy or joined location keeps it: editing the bases moves every piece."],
        [("Click, Ctrl+click, Shift+click", "Select one feature or several"),
         ("Double-click", "Edit the feature"),
         ("Delete", "Remove the selected features"),
         *SORT_AND_FILTER],
        "c9-s4"),
    "Primers": entry(
        "The primers that bind this sequence, with their checks and every place they land.",
        ["One row per primer: its sequence (a lower-case start is a tail), its length, the Tm of the bases that anneal, "
         "how well it matches here, and its worst hairpin or dimer.",
         "Open a row (▸) to see each binding site; the eye column draws or hides the primer."],
        ["Click a row to select the primer on the sequence, double-click to edit it.",
         "New… and Edit… open the primer dialog; Database… opens the full list.",
         "Right-click for Edit, Delete from Primer Database, Import to This Sequence, Hide in This File or Hide This Site."],
        ["Options sets the PCR conditions and what counts as a binding site; those limits are the ones every tool uses.",
         "The background genome, where specificity is checked, is picked in the Background genome box above the views."],
        [("Click", "Select the primer on the sequence"),
         ("Double-click", "Edit the primer"),
         ("▸", "Show every site it binds"),
         *SORT_AND_FILTER],
        "c10-s3"),
    "Protein": entry(
        "The protein of the selected CDS, or of the DNA you selected, in the frame you choose, and what is known about it online.",
        ["The amino acids in blocks of ten, numbered, written with one letter or three (the Letters box), with tracks under them: "
         "Domains, Structure and Confidence (when there is something to show), hydrophobicity, size, charge, property.",
         "Domains are labelled bars drawn as a dashed outline with no fill, in the colour of their source (UniProt or Pfam): "
         "hover one for its details, click it to select its codons.",
         "Length, mass, isoelectric point and charge under the letters, computed up to the first stop."],
        ["Click a CDS in any view to show it (or right-click it > Show in Protein View, which opens this view if it is not open), or select DNA and pick a frame (+1 to −3).",
         "Select letters to select their codons in the DNA; what you select in the DNA is marked here.",
         "<b>Match to UniProt ▾</b> finds the UniProt entry with exactly this sequence and stores it on the CDS as a db_xref "
         "(This Protein, or Every CDS of the File). With no exact match, <b>Find Similar Proteins…</b> lists the closest "
         "Swiss-Prot proteins; your pick is stored as a “similar to” note.",
         "<b>Domains…</b> fetches the domains of the protein from UniProt and Pfam; <b>Add Domains as Features</b> writes them to "
         "the file, and they are recognised again when it is reopened.",
         "<b>3D Structure…</b> finds a model (AlphaFold, PDB, ESMFold or your own command).",
         "A lookup's window has <b>Hide</b> (Esc too): it goes away, the work goes on, and its pill at the right of the status bar "
         "has <b>Show</b> and a cancelling ✕. A result that arrives meanwhile waits on the pill (“Done, click to see”, “Choose a match”). "
         "The Background Genome download, the Track Hub copy and the install of the Optional tools hide the same way."],
        ["Nothing is sent until you press a button, and no question comes first: the button's tooltip says what it sends. "
         "Match to UniProt sends only a checksum of the protein; Domains… only a UniProt accession (a checksum first, when "
         "the CDS has none); 3D Structure… says which service gets the sequence before you press Get Structure; "
         "Find Similar Proteins… sends the sequence and a contact email address to EMBL-EBI.",
         "The genetic code is the one in the toolbar; a CDS with its own /transl_table keeps it. "
         "The Letters choice, the domain sources and the contact email are in Settings &gt; Protein.",
         "This view is work in progress."],
        [("Click a CDS", "Show that protein"),
         ("Select letters", "Select their codons in the DNA"),
         ("Letters box", "Write the amino acids with one letter or three (Ala, Ter for a stop)"),
         ("Click a domain bar", "Select its codons in the DNA")],
        "c11-s2"),
    "PCR": entry(
        "A PCR in three panes: the template on the left, the primers in the middle, the product on the right.",
        ["The template, editable, with every primer that binds it drawn on the bases.",
         "The product, read only, and the checks of the chosen pair under the lists."],
        ["Pick a forward and a reverse primer, or select a region on the template and press Design.",
         "Design lists the best five pairs with their Tm, product size, penalty and notes.",
         "Open Product makes the product a new sequence; Save Pair to Primer Database keeps a designed pair."],
        ["The scoring is the one the Primers view uses: the same Tm, hairpin and dimer limits, all of them settings.",
         "With a search window of 0 the product is exactly the region you selected."],
        [("Click a primer on the template", "Choose it in the list"),
         ("Shift+click another", "Choose the one on the other strand")],
        "c12-s1"),
    "Spacer Finder": entry(
        "Cas9 and Cas12a guides in the selection or the whole sequence, with their cut, their score and their other matches.",
        ["One row per guide: the PAM, the protospacer, the strand, where it cuts, its GC and its score.",
         "The Genome column counts other near-matches in the background genome; the verdict is ✓, ? or ✗."],
        ["Choose the nuclease (SpCas9 NGG, SaCas9 NNGRRT, Cas12a TTTV) and where to look, then Find Guides.",
         "Click a row to select the site and draw the cut on the sequence.",
         "Check Specificity counts the near-matches of the guides further down the list.",
         "Add Selected as Feature marks the guide, its PAM and the cut, as one undo step."],
        ["The score is a checklist (GC, TTTT, runs), not a prediction of cutting: 70 or more passes.",
         "The background genome is the one picked in the Background genome box above the views; without one only this "
         "sequence is searched."],
        [("Click a row", "Select the site and show its cut"),
         ("Find Guides", "Search again after a change"),
         *TABLE],
        "c15-s1"),
    "Local Align": entry(
        "Where another sequence matches this one, piece by piece, on both strands.",
        ["One row per matching piece, in query order, with its strand, identity, differences and how it follows the piece "
         "before it (an inversion, a deletion, a jump).",
         "The same hits as a Query hits row in the Alignment view."],
        ["Paste bases or FASTA (up to 200,000 bp), then Align; Align Clipboard in the Tools menu does both at once.",
         "Click a row to select its span in every view.",
         "Compare with a second sequence gives a pairwise alignment and a dot plot (the same sequence twice finds its repeats).",
         "Folder aligns the query against every sequence file of a folder."],
        ["At most 30 pieces are listed; the aligner finds moved, inverted and copied stretches at any distance.",
         "The Multiple alignment tab lines up several sequences with a consensus row; for MAFFT or Clustal Omega use the "
         "Terminal."],
        [("Click a row", "Select that piece on the sequence"),
         ("Click a column", "In a multiple alignment, go to that position"),
         *TABLE],
        "c16-s1"),
    "Detect ORFs": entry(
        "The open reading frames of the sequence, on both strands, across the origin of a circle.",
        ["One row per ORF with its frame, its length and whether a CDS already annotates it.",
         "After each stop only the longest ORF is listed."],
        ["Set the minimum length at the top (100 amino acids by default).",
         "Click a row to select the ORF or the feature it matches.",
         "Add Selected as CDS Features annotates the ones you pick.",
         "Find in translations looks for a protein motif in every CDS and ORF."],
        ["Options hold the genetic code and whether GTG or TTG may start an ORF.",
         "An ORF that runs off the end of a linear sequence is not listed."],
        [("Click a row", "Select that ORF"),
         *TABLE],
        "c17-s1"),
    "Digest": entry(
        "Where restriction enzymes cut this sequence, the fragments they give, and the gel they would run.",
        ["The enzymes you ticked, their cuts on the sequence, and the fragments as a table.",
         "A virtual gel, one lane per digest, against a ladder you choose."],
        ["Tick enzymes in the list; the filter box searches names, aliases and sites.",
         "Click a fragment to select it in every view; hover a cut for its picture and its overhang.",
         "＋ adds another digest as a new lane, to compare."],
        ["The sequence is never changed here.",
         "Blocking by Dam, Dcm or CpG methylation is not modelled."],
        [("Click a fragment", "Select it on the sequence"),
         ("Hover a cut", "Its site and overhang"),
         *TABLE],
        "c14-s2"),
    "Detect Features": entry(
        "Known parts the file does not name yet: promoters, terminators, origins, tags, resistance genes.",
        ["One row per hit with what it is, where, on which strand, and how well it matches.",
         "New hits are ticked; terminators, origins and misc types are listed but left unticked."],
        ["Press Find to search the built-in library and your own, on both strands, offline.",
         "Click a row to select the bases it would annotate.",
         "Add Ticked Features adds them as one undo step, each with a note on where it came from."],
        ["pLannotate, installed once, adds its larger databases; the summary says which engine found what.",
         "The cog sets the least identity and length a hit must have; Sources chooses the libraries."],
        [("Click a row", "Select the bases of that hit"),
         ("Tick, untick", "Choose what Add will annotate"),
         *TABLE],
        "c18-s1"),
    "Plasmid Checkup": entry(
        "Whether each CDS of a construct should be expressed, and what would stop it.",
        ["Four phases: 1 Annotate (parts), 2 Find Elements (promoters, terminators, RBS), 3 Verdicts, 4 Plasmid checks.",
         "A verdict for each CDS — Expressed, Likely, Unlikely or Not expressed — with the reason; the Map and the Sequence beside it draw the working copy."],
        ["Press Run Checkup: it starts a temporary copy of the file, and nothing runs before.",
         "Tick the rows you accept in phases 1 and 2, then Apply Ticked and Continue.",
         "Add to Document writes what you accepted to the file as one undo step."],
        ["It checks the design, not how much protein you will get; the codon adaptation index uses the usage table you chose.",
         "The file is not changed until Add to Document. It opens in a tab of its own; the cog tunes the motif prediction and pLannotate."],
        [("Click a row", "Select it on the sequence"),
         ("Tick, untick", "Choose what a phase applies"),
         ("Run Checkup", "Start over from phase 1"),
         *TABLE],
        "c18-s2"),
    "Assembly": entry(
        "Plans a Gibson / HiFi, Golden Gate or restriction and ligation assembly of up to twelve fragments.",
        ["A box per fragment in order, with a junction pill between each pair saying whether the ends fit (✓ ? ✗).",
         "The primers designed for each fragment, drawn on its sequence with their tails."],
        ["Click a fragment box to take its DNA: a whole file, a selected stretch, or the PCR product of two primers.",
         "Right-click a fragment for its source, to move it, to reverse complement it or to make it the destination vector.",
         "Click a junction for the bases it joins, their length, Tm and GC, and every check.",
         "Design Primers adds the tails the method needs; Perform Assembly opens the product as a new unsaved sequence."],
        ["Source files are never changed.",
         "KLD is on the same menu: it changes a plasmid in place instead of joining fragments.",
         "Golden Gate is work in progress."],
        [("Click a fragment", "Choose where its DNA comes from"),
         ("Click a junction", "Its bases and its checks"),
         ("Drag a fragment", "Put it elsewhere in the order")],
        "c13-s2"),
    "Recombineering": entry(
        "Replaces or deletes a region of a circular genome with a cassette (λ Red).",
        ["Two boxes: the cassette to insert and the target genome, with the homology arms the primers will carry."],
        ["Cassette: choose its file, select the stretch to insert, press Use.",
         "Target: choose the genome, select the region to replace (nothing selected inserts at the cursor), press Use.",
         "Design Primers gives the cassette the target's homologies (50 bp by default) as 5′ tails.",
         "Perform Edition saves the primers and opens the edited genome."],
        ["The arms anneal to the chromosome, not to a neighbouring fragment, so they are not checked for hairpins.",
         "This tool is work in progress."],
        [("Right-click the cassette", "Reverse complement it")],
        "c13-s3"),
    "Synthesis": entry(
        "Whether a synthesis company will make this DNA quickly, and what in it is hard.",
        ["A table of measures — long repeats, hairpins, GC-poor and GC-rich stretches, extreme melting temperatures — each "
         "saying what it counts.",
         "The hard stretches highlighted on the sequence."],
        ["Paste bases, or use the selection or the whole sequence, then run the check.",
         "Hover a row to see where on the sequence it applies.",
         "IDT's own complexity screen can be run instead, when you press its button and confirm."],
        ["The Synthesis Success Calculator (Salis lab) runs on this computer and needs ViennaRNA; it takes about 10 s per "
         "1,000 bases and reads the sequence as a straight piece.",
         "The IDT screen sends the sequence and your login to idtdna.com; nothing is sent until you confirm."],
        [("Hover a row", "Where that measure applies")],
        "c19-s1"),
    "Terminal": entry(
        "A bash session with ready pipelines: map reads, assemble, align several sequences.",
        ["The pipelines on the left as forms, with a Preset for the common cases and the rest under Advanced.",
         "The session on the right, where every command it runs is shown, and the steps of the chosen pipeline under them."],
        ["Pick a pipeline (Align reads, Assemble, Multiple alignment), fill its form and press Run.",
         "Type commands yourself: <b>$REF</b> is this file as FASTA and <b>$DOC</b> is its file; + file inserts a quoted path.",
         "<b>open &lt;file&gt;</b> brings a result back: a BAM, VCF, GFF or BED becomes a track, a FASTA or GenBank file opens "
         "as a new file.",
         "Install Tools builds the conda environment the pipelines need, inside WSL on Windows; the banner at the top says what is "
         "still missing (WSL included) and has the button that fixes it."],
        ["A run leaves a folder beside its output with the inputs, command.txt, log.txt and the tools' reports.",
         "A grey line under the output counts while a command runs: a step that prints nothing for minutes is still alive.",
         "Each Terminal pane has its own session.",
         "This tool is work in progress."],
        [("Up, Down", "Earlier commands"),
         ("Stop", "End the running command and everything it started"),
         ("+ file", "Insert a quoted path")],
        "c20-s2"),
    "Features Database": entry(
        "Every known feature the program can look for: the published sources that ship with it, and your own.",
        ["One row per feature with its type, its source and, where a source measured it, its strength.",
         "The sequence of the feature you clicked, on the right."],
        ["Type in the box above the list to narrow it; Type, Strand and Source can also be filtered by value.",
         "Sources ticks the libraries Detect Features and Plasmid Checkup look in.",
         "Add your own with right-click &gt; Add to Features Database in a file, or Import the features of GenBank and .dna files.",
         "Delete removes a feature you added (only Local features can be deleted)."],
        ["Source is where a feature comes from: a publication or database, or Local for yours.",
         "The database is one file, kept with your settings; its state is below."],
        [("Click a feature", "See its sequence"),
         ("Right-click a column title", "Keep only some values"),
         *SORT_AND_FILTER],
        "c9-s5"),
    "Primer Database": entry(
        "Every primer you have made, designed or imported, the same in every file.",
        ["One row per primer with its checks; a primer that binds the open sequence is drawn there.",
         "Open a row (▸) to see where it binds the background genome, the bases that do not pair in red."],
        ["Match, Structure and Added are the columns that can be filtered by value.",
         "New, Edit and Delete change the database; double-click a primer to edit it.",
         "Import and Export read and write TSV, CSV and FASTA lists."],
        ["Structure is the hairpin and self-dimer check; Options holds the PCR conditions and the limits every tool uses.",
         "The database is one file, kept with your settings; its state is below."],
        [("Click a primer", "See its sequence"),
         ("▸", "Where it binds the background genome"),
         *SORT_AND_FILTER],
        "c10-s5"),
}


def options_tip(view):
    """Tooltip of the cog: what it opens."""
    return f"Options of this view (Tools > Settings > {tool_settings.LABELS.get(view, view)})"


def open_options(window, view):
    """Open the Settings page of `view` (it says so when the view has no options)."""
    window.open_settings(view)


def show_view_help(parent, view):
    """The "?" window: the quick guide of `view`, laid out by view_help_window."""
    from view_help_window import HelpWindow
    HelpWindow(parent, view, ENTRIES[view]).exec()
