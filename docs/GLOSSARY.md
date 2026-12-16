# DNAtelier

A desktop sequence editor and viewer for molecular biology: plasmids, genomes, reads and the
analyses run on them.

## Language

### File tabs

**File tab**:
The outer tab, one per open file, in a window that shows several files. A file tab holds that file's
view tabs, side panels and search; nothing is shared between two file tabs.
_Avoid_: document tab, window tab

**View tab**:
The inner tab of one file (Map, Sequence, Terminal, Assembly...), made of split panes where any view
or tool can go. Each file has its own set.
_Avoid_: tab (alone), page

**Page**:
The code object behind a file tab (`MainWindow` in `app/main.py`): one file with all its state, as
if it were a window of its own. In code, not on screen.

**Host window**:
The window (`FileHost` in `app/file_tabs.py`) that holds pages and remembers its size and place.
With one page it looks and works like the window-per-file mode.

### Terminal

**Terminal**:
The view where command-line programs run against the current document and other files, in one
persistent shell. Every external program DNAtelier runs goes through it; an analysis package is not one.
_Avoid_: console, shell tab

**Pipeline**:
A ready-to-run chain of command-line steps with a form of options (for example Align reads,
Assemble), listed on the left of the Terminal.
_Avoid_: recipe, tool, workflow, script

**Preset**:
A named set of option values for a pipeline, chosen for a common case so that a user need not
understand each option.
_Avoid_: profile, template, mode

**QC summary**:
The few lines a pipeline run ends with, saying how it went (reads kept, percent mapped, assembly
size and N50) and where the tools' full reports are.
_Avoid_: report, QC report

**Run folder**:
The folder a pipeline run leaves beside its output, holding the inputs, the exact commands and the
log, so the run can be repeated by hand.
_Avoid_: work dir, temp folder

**Optional tools**:
What DNAtelier uses beside itself but never ships: the analysis package pLannotate and the Terminal's
bioinformatics programs (mappers, assemblers, aligners). On Windows they run in WSL, elsewhere in bash;
the user installs them once, on request.
_Avoid_: WSL tools, external tools, extras, advanced tools

### Recombineering

**Cassette**:
The dsDNA piece that goes into the genome, usually a selection marker. It is a selection or feature
of an open document, amplified with primers whose 5' tails carry the homologies.
_Avoid_: insert, marker

**Homology**:
The stretch at each end of the amplified cassette that is identical to the genome beside the
replaced region: 50 nt by default, one per side. Exact by construction when designing; when
checking, a few mismatches are tolerated so that non-specific sites show up.
_Avoid_: homology arm, flank, overlap (that is Gibson's word)

**Replaced region**:
The stretch of genome between the two homologies, lost when the cassette goes in. Empty for a pure
insertion; with an empty cassette the edit is a deletion.
_Avoid_: target, deleted region

**Genome**:
The open circular document the edit is simulated on. In the assembly panel its box holds what is
kept (from the region's end round to its start); Perform assembly edits the genome itself, so its
origin and features stay where they were.
_Avoid_: chromosome, host

**Design / Check**:
Design builds the cassette's primers and the recombinant genome from a region and a cassette;
check takes a fragment or a primer pair that already exists and reports where each homology lands,
what it would replace and which other places it matches.

### Plasmid Checkup

**Plasmid Checkup**:
The tool that judges the design of a construct: for each CDS, whether it should be expressed, and
whether the plasmid as a whole holds together. It never predicts expression levels.
_Avoid_: expression predictor, plasmid validator

**Checkup phase**:
One of the four steps the checkup takes, in order, on a temporary copy of the document: 1 Annotate (what the auto-annotation finds,
as rows to add or update), 2 Find Elements (promoters, terminators and RBS predicted from their motifs), 3 the transcription units and
verdicts, 4 the plasmid checks, origins and selection genes. Each reads only what the one before accepted. The user ticks what a proposing phase applies;
nothing reaches the document until Add to Document.
_Avoid_: step, stage, pass

**Working copy**:
The temporary copy in memory of the document's bases and features that the phases read and write. It is thrown away when the pane closes or the
run is cancelled; the map and the sequence draw it while it lives.
_Avoid_: draft, preview

**Element**:
A promoter, terminator, polyA signal, ribosome binding site or replication origin the verdicts work with: a feature of the working copy, whether the file
annotated it or a phase added it (its note says where it came from: the library, pLannotate or its motif).
_Avoid_: part (the Features Database's word), signal

**Trusted annotation**:
A feature of the working copy named as a promoter, terminator or CDS is taken as working. The checkup judges how elements are arranged,
never whether one carries a mutation. A feature the user did not accept in phase 1 or 2 is not there for the verdicts.
_Avoid_: validated feature

**Auto-annotation**:
What the Features Database (the library) and pLannotate name in a sequence. In phase 1 each hit is a row: a new feature, or an update of the
file's feature on the same bases (replacing its type, place and name; the old name and notes are kept in a note, the genetic code and colours stay, and the reading frame when the part starts on the same base). No name is ever read in place of another
without being applied to the working copy.
_Avoid_: automatic annotation, suggested name

**Transcription unit**:
A promoter and the transcript running from it, on its strand, to the first terminator or polyA signal
that stops it (all round the plasmid when nothing does), with the CDSs it carries.
_Avoid_: operon, expression cassette (a cassette is a recombineering piece)

**Ending**:
How a transcription unit stops: at an intrinsic terminator, at a terminator that may be rho-dependent,
at a polyA signal, or not at all ("runs on").
_Avoid_: termination (alone), terminator (that is the element)

**Expression host**:
The kind of cell a CDS is judged in: bacteria, or animal, yeast or plant cells. Kinds are bundled; a new one
exists only where the rules differ significantly. It follows from the promoter's name, and a host is
judged only when the plasmid holds a promoter for it.
_Avoid_: host (alone, it is taken by the host window and by the genome), organism, species

**Verdict**:
The checkup's answer for one CDS in one expression host: Expressed, Likely, Unlikely or Not expressed.
_Avoid_: score, prediction

**Selection gene**:
A gene that lets the cells holding the plasmid be selected: a resistance gene, or in yeast an
auxotrophy gene. Recognised from its name, its description or its sequence, never assumed absent.
_Avoid_: marker, resistance marker (marker is avoided for the cassette)

**Plasmid check**:
A statement about the whole plasmid rather than one CDS (no selection gene recognised, several of
them, a unit running over the origin), with a severity of info or warning.
_Avoid_: audit, lint

**Analysis package**:
A package DNAtelier calls itself, in its own environment, to bring an analysis back into a tool
(pLannotate). The user never types its commands, so it is not an external program and does not go
through the Terminal.
_Avoid_: external tool, plugin

### Usage count

**Ping**:
The one anonymous request the automatic start-up check sends once a day: the version number, nothing
else. The manual "Check for Updates" and the command line never send it.
_Avoid_: telemetry, analytics, tracking, heartbeat

**Counter**:
The small Cloudflare Worker (`worker/`) that receives Pings and adds 1 to a number per day and version.
It keeps no IP address and no ID, and only the project's owner can read the numbers.
_Avoid_: server, backend, stats

### Documentation

**Guide**:
The one reference text for users (`docs/guide/DNAtelier-guide.md`, with an HTML copy that ships in the
installer): principles, each view, each tool, annexes. Every view and tool has a section that the "?"
popups and the README link to.
_Avoid_: manual, user manual, docs (alone)

**Tutorial**:
Part 0 of the guide: one story, told on demo files only, that takes a new user from opening a
plasmid to repairing a broken clone. It is the only text meant to be read from start to finish.
_Avoid_: quick start, walkthrough

**Tutorial files**:
The demo plasmid, its reads and a checkpoint copy that the Tutorial uses. They are generated by a
seeded script, so they can be rebuilt and tested.
_Avoid_: sample data, example files

### Alignment view

**Clipped end**:
The first or last bases of a read that the aligner did not align to the sequence. The view marks a
clipped end of 10 bases or more with a soft edge, and the read's details say how many bases are
clipped on each side.
_Avoid_: trimmed end, overhang

**Soft clip**:
A clipped end whose bases are still in the file, so they can be read.
_Avoid_: soft-masked

**Hard clip**:
A clipped end whose bases were cut out of the file: only their number is known.
_Avoid_: removed end

**Break mark**:
The orange mark that means "reads stop matching the sequence here". It is the variants-row box
`N reads break here` and the soft edge of a clipped read end: one colour, one meaning.
_Avoid_: junction (alone), clip variant

**Alignment legend**:
The window opened by the **?** at the right end of the Alignment view's locus row: a drawing and a
line for each colour and mark the view draws. Not the pane's **?**, which opens the quick guide.
_Avoid_: help, key

### 3D structure

**Ligand**:
A molecule of a structure that is neither a polymer chain (protein, DNA, RNA) nor water: a cofactor, an ion, a drug.
_Avoid_: cofactor (as a kind), other molecule, heteroatom

**Style**:
How the 3D view draws the chains: cartoon, tube, lines, sticks, ball-and-stick, spacefill. Ligands keep their own style.
_Avoid_: representation, display mode

**Colouring**:
What the colours of the 3D view mean (confidence, chain, element...), chosen apart from the style.
_Avoid_: colour mode, scheme

**Highlight**:
The residues of the selection shown in the 3D view: they keep the colouring and the rest turns pale grey.
_Avoid_: 3D selection

**Partner chain**:
A chain of a structure that is not a copy of the open protein: another protein, DNA or RNA of the complex. Shown and selected in the Protein panel only; it has no codons.
_Avoid_: other chain, subunit

**3D-only selection**:
The partner-chain residues and ligands selected in the Protein panel or its 3D view. It is highlighted with the protein's selection but never reaches the file's selection or any other view.
_Avoid_: 3D selection, second selection
