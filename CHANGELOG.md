# Changelog

What changed in each version, newest first. The start page shows the section of the running version; the same text goes into the release description.
Every feature or fix adds its line under "Unreleased" in the change that makes it (see .claude/CLAUDE.md).

## Unreleased

## 0.10.0 (2026-12-16)

Two large reworks lead this version:

- **The protein interface, finished.** The Protein view is no longer a preview: match a CDS to its UniProt entry by checksum, fetch its UniProt and Pfam domains and draw them under the letters (and write them to the file), find similar Swiss-Prot proteins with BLAST, write amino acids with three letters, and right-click any CDS > Show in Protein View. Every lookup runs in the background with a pill in the status bar.
- **Plasmid Checkup, rebuilt.** The checkup now runs in phases on a temporary copy of your file (annotate, find elements, transcription units, plasmid checks), so you decide what is kept and nothing reaches the file until Add to Document, in one undo step. It judges each gene in its own cell type (bacteria, animal, yeast, plant), uses pLannotate when installed, and adds plasmid-wide checks: selection genes, origins, read-through.

**Features**
- Changed: the protein interface (the Protein view and the 3D structure window) is finished: no longer marked WIP.
- Added: Show in Protein View, first in a CDS's right-click menu (Features table, Sequence, Map and Alignment views): selects the CDS and switches to the file's Protein tab, or opens one.
- Added: Protein view: Match to UniProt finds the UniProt entry with exactly the protein's sequence (only its checksum is sent) and stores it on the CDS as a db_xref, for one CDS or for every CDS of the file, in one undo step.
- Added: Protein view: Find Similar Proteins… lists the 10 Swiss-Prot proteins closest to a protein with no exact match (BLAST at EMBL-EBI) and stores your pick on the CDS as a "similar to" note, not as a UniProt cross-reference. It sends the protein sequence and a contact email address (asked once, kept in Settings > Protein).
- Added: Protein view: Domains… fetches the UniProt and Pfam domains of the protein (domain, repeat, zinc finger, signal peptide, transmembrane...) and draws them; Add Domains as Features writes them to the file, recognised again when it is reopened. Only a UniProt accession is sent; Settings > Protein chooses the sources.
- Added: Hide a running lookup (Match to UniProt, Domains…, Find Similar Proteins, 3D Structure) and keep working: the work goes on, the window comes back from its pill in the status bar, and a result that arrives meanwhile waits there ("Done, click to see", "Choose a match") instead of popping up.
- Added: Protein view: amino acids can be written with three letters (Ala, Arg, ...; Ter for a stop, Xaa for an unknown one) instead of one; Settings > Protein, remembered.
- Added: Command line: `DNAtelier-cli match --similar` lists the most similar Swiss-Prot proteins of one CDS (BLAST at EMBL-EBI; `--email` gives the contact address); `--pick` with `--write` saves a new file with the similarity note.
- Added: Command line: `DNAtelier-cli structure` gets a protein's 3D structure for a CDS as the 3D structure window does (same sources, same cache), writes the PDB file and prints what the database says about it.
- Added: Command line: `DNAtelier-cli match` finds the UniProt entry of one CDS or of every CDS by exact sequence, as Match to UniProt does; `--write` saves a new file with the accessions added as cross-references.
- Added: Command line: `DNAtelier-cli domains` gives the domains of a CDS's protein as the Domains… button does; `--write` saves a new file with them as features.
- Changed: Plasmid Checkup runs in phases on a temporary copy of your file (1 Annotate: what Detect Features and pLannotate find; 2 Find Elements: promoters, terminators and RBS from their motifs; then the verdicts and the plasmid checks), reading only what each phase accepted. Command line: `phases` replaces `annotation_review`; the defaults are accepted and nothing is written.
- Changed: Plasmid Checkup judges each gene in the cell its promoter belongs to: animal, yeast / fungi or plant cells (by the promoter's name, from pLannotate's names), each with its own terminators and start-codon context; "Eukaryotic cells" is now "Animal cells".
- Added: Plasmid Checkup: a second CDS on a eukaryotic mRNA with no IRES or 2A is Unlikely; an ATG with a good Kozak context before the first CDS is noted; IRES elements are recognised.
- Added: Plasmid Checkup: plasmid checks, warnings first: no selection gene recognised (from a curated list of gene and product names, never from a note or a drug's name) in a plasmid with a bacterial origin, several selection genes in one cell, and notes on a transcript running through an origin, over genes of the other strand, or out of a terminator that may not stop it.
- Added: Plasmid Checkup also uses pLannotate's promoters, terminators, RBS, polyA signals and origins when it is installed (Settings > Plasmid Checkup, `--no-plannotate` on the command line); its fragments are listed as partial: they start, end and count as nothing.
- Added: Plasmid Checkup: unticking a predicted promoter in phase 2 unticks the RBS predicted for it.
- Removed: Plasmid Checkup no longer reads another name silently for a feature of your file (and "the RBS is predicted, not annotated" doubts): a predicted RBS is a feature like another.
- Changed: Detect Features and Plasmid Checkup: a new pLannotate fragment is listed but not ticked; of several hits over one feature of your file only the best is ticked (and applied, if you tick several).
- Changed: Detect Features and Plasmid Checkup: an update keeps the file feature's genetic code and colours, and its reading frame when the part starts on the same base.
- Added: Plasmid Checkup (command line): the answer lists the transcription units and how each one ends (intrinsic, rho-dependent?, polyA, runs on), as the window shows them.
- Changed: Plasmid Checkup (command line): every host entry of a CDS has the same keys, with the number of its unit; what a promoter needs (inducer, T7 polymerase) is in the unit's notes only.
- Changed: Plasmid Checkup is marked WIP (its verdicts may still change).
- Added: Detect Features lists a hit on bases the file already annotates under another name or type as an update, which replaces the feature with the part (your old label and notes kept in a note); it is ticked only for an exact match. One Add Ticked Features is one undo step.
- Changed: Detect Features counts in its status line only the new features it ticks, and says how many fragments it leaves unticked.
- Added: Help > Troubleshooting > Self-Test… has a Check Online Certificates button: it tries the secure connection to each online service (PDB, AlphaFold DB, UniProt, InterPro, NCBI) and says which fail and why.
- Changed: the command line `annotate --add` no longer writes new pLannotate fragments: they are listed but not ticked, as in the window.

**Bugfixes**
- Protein view: the domains fetched for a CDS stay on it when a feature before it is deleted or an edit is undone (they vanished, or the note "out of date" appeared on the next CDS).
- Protein view: the 3D view hidden with its ✕ stays hidden (it came back a moment later when the letters were laid out again).
- Protein view: a domain bar in the Domains track reacts to a click (it selects exactly its residues and bases) and to hover on every line of letters, not only the last; Add Domains as Features no longer moves the Protein view off the CDS.
- Plasmid Checkup: a phase that fails no longer leaves the pane stuck on an empty phase: the error is shown and Run Checkup starts again.
- Plasmid Checkup: Add to Document is greyed when nothing was accepted, instead of reporting "0 changes in one step".
- Opening a file while a checkup runs and the file has unsaved changes asks about the changes first, so answering No no longer loses the checkup.
- Plasmid Checkup: a gene joined to its neighbour by a 2A peptide (T2A, P2A, E2A, F2A) is no longer reported as missing its stop or start codon, and the 2A peptide is not judged as a gene.
- Plasmid Checkup: the lacI and lacIq promoters no longer say "IPTG-inducible"; T5, PLtetO-1 and the TRE promoters now name their inducer.
- Plasmid Checkup: the Pol III promoters of plants, worms, flies and yeast (AtU6, OsU3, CeU6, dU6, SNR52, RPR1) are recognised.
- Plasmid Checkup: origins such as CloDF13, ColA, RSF, N15, pSa, pBBR1, pRO1600 and pVS1 are named correctly instead of ColE1 or RK2; an unknown origin is "not recognised" instead of ColE1.
- Online features (PDB search, structure downloads, NCBI, updates) no longer fail with "certificate verify failed" on a Windows computer that has not met the site's certificate before.
- Help > Tutorial shows the tutorial plasmid already open instead of opening a second copy of it.
- Synthesis: the columns of IDT's answer are as wide as their content asks; the last one no longer takes most of the width.
- Settings: the Spacer Finder page says it uses the background genome of Primers (it used to say all of its settings).
- Protein view: a fetched domain across the origin of a circular sequence has a valid location before it is added to the file.

**UI/UX**
- Status bar: every background process (lookups, the structure fetch, the update download, Align Folder, Synthesis) is a small pill at the right with its progress, Show and Cancel (✕); three or more fold into "N running ▾". The grey tip gives way while a pill shows, and "Running in the background: …" is gone (a job with no window is a grey pill).
- Progress windows of Match to UniProt, Domains… and Find Similar Proteins: a Hide button (Esc and the window's ✕ hide too; only Cancel cancels), and Match to UniProt and Domains… no longer block the main window once hidden.
- Background Genome download, Track Hub copy and the install of pLannotate / the Optional tools: their windows are no longer modal. Hide (Esc and the window's ✕ too) puts the window away while the work goes on, a pill in the status bar brings it back (Show, Cancel; the megabytes, the files done, or how long the install has run), and a result that arrives while hidden waits for a click. Escape no longer kills an install (Stop does).
- Features list: a tree of rows with no grid lines, like the Primers view: the CDS's small arrow opens its domains (Left and Right keys too).
- Features list: the domains written to the file are listed as sub-features under their CDS (a small arrow, as in the Primers view, folds and unfolds them, whatever the sort); they hide, show, select, delete and undo like any feature.
- Match to UniProt and Domains…: pressing the button looks the protein up with no question first; the button's tooltip and the progress window say what is sent. The pick list and the results table of Match to UniProt fit their columns to their text, and the window opens wide enough to show them.
- Find Similar Proteins and Match to UniProt: the progress window wraps its text (at least 480 px wide), the contact address is asked in a small window, and links (the accession of a table, the links of labels) are a lighter blue on the dark theme.
- Protein view: a Domains track under the letters (labelled bars drawn as a dashed outline, no fill, in the colour of their source, in extra lines where domains overlap; hover for the details, click to select the codons), and the same bars under the CDS in the sequence view.
- Match to UniProt: the list of identical entries shows accession (a link to its UniProt page), protein, organism, Swiss-Prot or TrEMBL, gene and length, reviewed entries first; the result is plain sentences and a table of each CDS.
- Protein view: its quick guide (?) describes Letters, Match to UniProt, Domains… and Find Similar Proteins…, and what each sends; the tooltip of 3D Structure… says what its window sends.
- Plasmid Checkup opens in a tab of its own (60 % checkup, the map over the sequence in 40 %) from any pane's view picker, instead of squeezing into the tab you were in.
- The view picker marks the tools that open in a tab of their own (Assembly, Recombineering, Synthesis, Plasmid Checkup) with a small icon and the tooltip "Opens in its own tab".
- Plasmid Checkup: the plasmid checks are a short list above the tables instead of extra lines of the summary.
- Plasmid Checkup: what a promoter needs (its inducer, T7 polymerase) and how its unit ends are said once, on the unit, not repeated on each gene; the reasons of a gene are listed most important first and are shorter, in plainer words.
- Plasmid Checkup: the verdicts are no longer cut to "Not ex…"; long unit names show whole.
- Plasmid Checkup: the plasmid checks have a title with their count, warnings in bold; the remarks on the origins are no longer shown twice.
- Plasmid Checkup: an empty table says why it is empty, the panel says "Checking the plasmid…" until the first answer, and the column headers and the reasons of a gene have tooltips.
- Plasmid Checkup: plainer titles; element types read "polyA signal" and "origin"; Ctrl+C copies a row of the units tree.
- Plasmid Checkup: opens beside the map over the sequence (60 % / 40 % of the tab, also when the tab shows them already), and runs nothing until you press Run Checkup.
- Plasmid Checkup: the phases appear one at a time as boxes with the rows to tick (Apply Ticked and Continue); a confirmed phase folds to one line.
- Plasmid Checkup: the map and the sequence draw the temporary copy as you go; the pane no longer refreshes by itself after an edit.
- Plasmid Checkup: phase 4 holds the plasmid checks, origins and selection genes, and Add to Document writes everything accepted in one Undo step.
- Plasmid Checkup: after Add to Document, Undo makes the checkup say the changes were taken back and ask you to run it again.
- Plasmid Checkup: changing file, or View > Reset View Tabs, while a checkup is running asks "Cancel the Plasmid Checkup?".
- Recode CDS: Draw Again is a blue button.
- Find Similar Proteins pressed while a search runs brings that search's window back instead of saying "try again in a moment".
- Protein view: a Letters box beside Frame switches between one and three letters; it follows the Settings page and the page follows it.
- Synthesis calculator: Run sits on the line of the status text, the measures take 75 % of the width (25 % each) and the values share the rest.
- User Guide: the text stops at the width of the pictures and each picture's legend sits at its right; "Good to know" and "From the command line" are tinted boxes in the text. In chapter 1, "What each numbered area does" is part of the first section. In the main window picture's legend, each area leads to its explanation; the Display switches show their icons.
- User Guide: the contents panel numbers chapters and sections as the text does.
- User Guide: the legend of a picture no longer repeats what the picture shows (obvious numbers are gone from the pictures too), the Map chapter is shorter and has a picture of the record list of a multi-chromosome file, the Settings chapter no longer repeats every page of the Settings window (annex pages list them), the empty-window, New Sequence and "Other ways to change a sequence" sections are gone, every "Good to know" is in its box, and the Alignment chapter says that a UCSC track hub is imported from its `hub.txt`, not from a Genome Browser link.
- User Guide: the page uses the whole width of the browser, every chapter and annex folds like the tutorial, each numbered picture has its legend (what each number is) at its right, and the six backend diagrams are gone.

## 0.9.16 (2026-12-14)

**Features**
- Added: Help > Website opens the DNAtelier website (downloads, features, the guide).
- Changed: the start page's User Guide and Website links, About, the update check's download link, and the tutorial when its offline copy is missing now open the website; only Report a Problem and Request a Feature still go to GitHub.
- Added: the Terminal shows a banner when the Optional tools are not set up: what is missing (WSL, Ubuntu's first start, virtualization, the tools) and the button that fixes it, with Install WSL… on Windows and a How to link to the guide.
- Added: a grey line under a running command says how long it has run, its latest output and how long ago that came, so a quiet step (conda working out versions) no longer looks stuck.
- Added: the Terminal shows the tools' colours instead of their codes.
- Changed: Assemble, Nanopore only, uses Flye: Unicycler's long-reads-only route often ended with an empty assembly. Assembler under Advanced picks either.

**Bugfixes**
- Installing the Terminal's tools no longer waits forever, silent, when WSL has no internet connection: it says so and stops.
- A failed install of the Optional tools says what went wrong instead of always "WSL is not available".
- Opening the Alignment view after a mapping in the Terminal no longer makes the window taller than the screen.
- The status bar's tip no longer shows on top of a message in a file tab that was in the background.
- Maximising the window (its button, or dragging it to the top of the screen) no longer leaves a second status bar drawn under it.
- Help > Guide: the link to the guide for AI agents opens it on GitHub instead of a missing file.

**UI/UX**
- A mapping's reads open in a view tab of their own instead of above the Terminal.
- Help > Guide: on a narrow window the contents open from a Contents button at the top left instead of filling the start of the page.
- Help > Guide: the tutorial chapter starts folded under its title (click it, or Help > Tutorial, to open it), so the rest of the guide is right below.

## 0.9.15 (2026-12-08)

**Features**
- Added: a ▾ at the end of the file tabs lists every open file under a filter box (part of a name or folder); Enter or a click shows the file.
- Added: View > Open Files > In a Side Panel: no file tabs; a Files (n) button (Ctrl+Shift+E) lists the window's files in a side panel, with their folder and size, a filter box, and Sort by tab order (drag to reorder) or by folder. It opens by itself with a second file.
- Changed: View > Open Files in Tabs is now View > Open Files, with three choices: In Tabs, In a Side Panel, In Windows of Their Own (your choice is kept).
- Changed: in the New Primer dialog the suggested name is already selected: type the name straight away.
- Changed: clicking a primer with several sites in the Primers list selects its best site (fewest mismatches) rather than the first one along the sequence.
- Changed: the sites under a primer in the Primers list are listed best first; Settings > Primers > "Primers list: a primer's sites along the sequence" lists them by position again.

**Bugfixes**
- With many files open, opening a tall tool tab (Assembly) or a pop-up, or resizing the window, no longer squeezes the two rows of file tabs into one or pushes the window under the Dock or taskbar: the tabs stay on one row and scroll when the screen has no height for a second.
- Changing View > Open Files or a setting after moving a file to a new window no longer stops the program.
- A file whose changes you discarded when closing its window is no longer offered for recovery the next time you open it.

**UI/UX**
- The mouse wheel over the file tabs scrolls them instead of switching files, so the tabs no longer jump while you scroll.
- The search box is narrower, its left edge in line with the Genetic code box, leaving more room for the file tabs.

## 0.9.14 (2026-12-08)

**Bugfixes**
- Pasting a sequence over a selected feature no longer stops with "KeyError", and the pasted features no longer take the lanes and colours of the ones they replaced.
- After a highlighted region is deleted, Edit Feature, Hide and the CDS tools no longer act on another feature than the one selected.
- The Regions list follows Undo, Redo and base edits: renaming or deleting a region there no longer fails or picks the wrong one.
- Reverse Complement of a sequence that holds U now pairs it with A instead of leaving it as U.

## 0.9.13 (2026-12-08)

**Features**
- Added: a file of several sequences (a genome) lists them in the Map with a filter box, Sort (file order, natural chr2 before chr10, size), the chromosomes first and the unplaced and decoy contigs under one line that opens; Alt+Down / Alt+Up go to the next / previous sequence and Ctrl+K opens a filtered "Go to Sequence" list.
- Added: back on a sequence of the file, its selection and the map's zoom are as you left them.
- Added: `DNAtelier-cli inspect` on a file of several sequences answers each in turn, with its size and whether it is a placed chromosome.
- Added: a tutorial for new users that opens from Help > Tutorial with its demo files and works without internet: open a plasmid, find a missing promoter in sequencing reads, repair the clone by KLD, and ask an agent for ten KLD designs.
- Added: the start-up check, once a day, also sends the project one anonymous count (the version number only: no sequence, name, ID or IP address kept), so the project can see which versions are still in use. The Updates setting turns it off, and the manual check never sends it.
- Added: the Alignment view shows a read end the aligner left out (soft or hard clipped, 10 bases or more) as a soft orange edge, the colour of the "reads break here" mark in the variants row; hover a read for its details, with how many bases are clipped on each side. A setting hides the edges.

**Bugfixes**
- A white patch no longer shows behind the Filters button in the toolbar.
- `DNAtelier-cli align` with a long sequence written on the command line no longer stops with "File name too long" on macOS.
- After applying indel changes from reads, the message sent you to a menu that does not exist. It now names the Terminal view and its Align reads recipe.
- Alignment view: coverage, signal, GC % and dense-track bars no longer drift up to a base off the sequence when the view starts partway through a base; they now line up with the reads and the bases.

**UI/UX**
- The toolbar's Sequence drop-down is gone: the Map's list is where a sequence of a multi-record file is chosen (Alt+Down / Alt+Up and Ctrl+K from any view).
- The **?** of every view, tool and database now opens a laid-out quick guide (what you see, what you can do, what is good to know, the controls) with a button that opens the full guide at that chapter, instead of a plain message box.
- The Alignment view's **?** legend is redrawn: a small drawing for each colour and mark (several marks share one drawn read), in the order of the rows on screen, the thresholds in use, the pair or strand colours folded when not in use, and no track how-to.
- Settings > Updates: the checkbox now says that the daily check also sends one anonymous count.
- Detect Common Features is in the Feature menu (Ctrl+Shift+A), not only in a pane's view picker.

## 0.9.12 (2026-12-04)

**Bugfixes**
- Design Primers: the line that says what was designed, and the warnings about features the region cuts or removes, stay on screen instead of being replaced at once by the selection.
- Recombineering no longer warns about the hairpin or the Tm of a homology arm: the arm anneals to the chromosome, not to a neighbouring fragment.
- Restriction / ligation: a blunt junction is no longer reported as two ends that do not fit. It shares no bases because a blunt ligation never does, which the junction inspector and its sentence now say.

**UI/UX**
- Assembly and Recombineering: every box on the map carries its role as a header (Fragment 1, Cassette, Target) with the DNA it holds named under it, and every junction says which one it is (Junction 1, Junction 2...).
- Recombineering: the genome is called the Target, and the whole target cannot be replaced.
- Recombineering: the cassette is the first box and the target the second, so the panel reads the way the edit goes.
- Recombineering: the panel says edited target, not product, and Save Cassette writes the cassette alone.
- Recombineering: the target box is named after the region that goes (Δ1001-1600), and the always-on Circular box is gone.
- Recombineering: the target box has no primer options at all and its button says Use as Region to Replace: a region is marked, never amplified.
- Recombineering: the target box is drawn as a plain rectangle, not an arrow, and the two boxes cannot be dragged into another order or reverse-complemented: their roles are fixed.
- A junction now opens as a picture of the two fragments one under the other, both strands, each with the bases it brings to the joint: its own in its colour, what a primer's tail added in orange, and the bases the two share shaded in one band across every line, with the primer that made each end drawn over them.
- The junction inspector names what made each fragment's end where an enzyme made it (cut by BsaI, 5′ TATG overhang), on the fragment itself.
- The junction inspector names the two boxes the way the map does (Cassette, Target), in its title, its sentence and the picture.

## 0.9.11 (2026-12-04)

**Features**
- Changed: the command line for agents now runs the same code as the windows for every command, so the two give the same answers; where they differed, the command line now follows the window.
- Changed: recombineering primers are named after the region they replace (Rec 101-121-F), in the window and on the command line.
- Changed: Export > DNA > FASTA marks a circular sequence `[topology=circular]` in the header, so it opens circular again.
- Changed: the `codon` command follows the codon usage table's genetic code, keeps `/transl_except` codons and writes `/transl_table`, as the Recode window does.
- Added: the `search` command finds primers by name and takes `--no-iupac`, as the search bar does; `kld` reports each primer's score.
- Changed: `guides` lists the guides in the Spacer Finder's order once checked; `msa` names two records with one name "name (file)"; `merge` names the second `_2`; `repeats` compares two files with the same bases as one sequence with itself.

**Bugfixes**
- Detect Features no longer counts a feature you hid as missing, so Add cannot annotate the same part twice.
- "Apply All Consensus Changes (N)" now counts only the changes it can write.
- A recombineering design on a linear genome no longer takes the homology from round the other end.
- Export for Ordering asks before replacing existing plate files (`_plate2.csv`...).
- `track-features` on a project copies the track file given, not the project's first track.
- `order` no longer overwrites existing plate files and refuses a primer name given twice.
- `export` and `merge` keep the primers of a .dna file.
- `merge --names` turns a space into `_` (it broke the record) and refuses a name given twice.
- `inspect` and `feature` give the protein Copy Translation gives: no final stop, and a warning instead of no protein.
- `sites --digest` says when an enzyme named does not cut, instead of using it quietly.
- `align` reads a query file as a typed query (U as T, the length limit) and refuses one under 4 bases.
- `ncbi get` fetches a large record already downloaded without `--allow-large`, and does not send a malformed saved API key.
- `gibson` no longer gives a Tm for an oligo with no annealing part.
- A track of a project that has no feature of the chosen types is left out on the command line too, and said.

**UI/UX**
- The PCR designer marks a pair that has notes as a warning, not as fine, and says in full when it cut the list or narrowed the search window.
- The Recombineering design says which features the region removes or cuts.
- Recap with "Value at every base" says which regions are too long for base-by-base values.
- A track that cannot be read shows a warning instead of an error.

## 0.9.10 (2026-12-04)

**Features**
- Added: Settings > Primer checks has "Designed primers: Tm within this much of the target" (5 °C, as before): how far from the target Tm the PCR designer looks when it searches a window.
- Changed: the PCR designer ranks a pair by the heterodimer check it shows for it (ΔG anywhere and at the 3′ ends, and a ✗ counts as a ✗). It counted only the 3′ ends.
- Changed: the enzymes that cut on both sides of their site (BcgI, BaeI and nine others) are listed as Type IIS, as their tooltip said: 54 of the 252 enzymes.
- Changed: Gibson uses an overlap two fragments already share up to 100 bases, as the analysis does (it looked up to 60, and added a second overlap to a longer one).
- Added: opening a FASTA file that holds gaps (`-`) while a file is open shows it as an alignment (Local Align, Multiple alignment tab) and does not open its rows as sequences.
- Changed: an aligned FASTA whose rows differ in length is shown with the short rows padded with gaps at the end, as alignment viewers do, and says how many. It stopped with an error.
- Changed: importing features to the Features Database asks about the ones under 6 bp, over 10,000 bp or with no label (Import All, only the others, or Cancel), each with its reason. They were left out without a word.
- Changed: a highlighted region of the Alignment view is now a feature of the file: it follows an edit, comes back with Undo, travels through a rotation or a reverse complement, and is saved in the GenBank file instead of only in a project.
- Changed: a highlight through the origin of a circular sequence is one region (it was two), drawn, exported and recapped as its two pieces.
- Changed: a restriction-site tooltip, a primer's specificity check and reading the records of a large file are about twice as fast; they scanned or read the sequence more than once.
- Changed: opening one record of a large multi-record file reads only that record, saving a record of a file that is not UTF-8 reads the file twice instead of three times, and opening a large FASTA beside another file no longer loads it whole to look for gaps.

**Bugfixes**
- A GenBank genome saved by a Windows editor (with a byte order mark) no longer loads the whole file into memory to open.
- A compressed track whose name lost its `.gz` now opens, and a plain track named `.gz` is no longer refused.
- A project save that fails no longer leaves a half-written `.part` file beside the project.
- A tool that fails because of a bug now says so and offers to report it, instead of showing the bug as a sentence telling you to fix your input. This is the Assembly, Recombineering, KLD and Codon panels, and the alignment and codon-table readers; on the command line such a failure is a traceback, and a mistake a sender can fix is still one `ERROR:` line.
- An EMBL file holding several records now opens: its records are listed in the map, one opens at a time, `FILE#NAME` and `split` name them, and Add Records reads from it. Only the background genome accepted such a file; everything else refused it. Saving still goes through Save As GenBank, as for any EMBL file.
- A Gibson fragment whose bases lie wholly inside another fragment is now flagged as a bad design: it was silently left out of the product (its PCR paid for and thrown away) when designing, and read as "no homology" when analysing the same fragments.
- Closing Local Align while a folder search is running no longer freezes the window until the file being searched is finished: the search stops between the records of a file, not only between files.
- A GenBank or EMBL file written by a Windows program, which holds `’`, `é` or `µ` as a single byte instead of as UTF-8, now opens: it was refused outright, and an EMBL file opened with those characters lost. A message says what the file was read as, because saving it writes it as UTF-8.
- Saving one record of a multi-record file that was not UTF-8 now writes the whole file as UTF-8, once, instead of leaving the saved record in one encoding and the others in the other.
- Saving a file opened from an EMBL file no longer writes GenBank text into it, leaving a `.embl` file holding something no EMBL reader can read. Save now offers Save As GenBank, as it already did for `.dna` files; the same for adding a chromosome.
- A primer list, codon table, BED of regions or aligned FASTA saved by Excel or a Windows editor now keeps its accented characters instead of showing them as `?`, and a primer list or codon table that is not UTF-8 is read instead of refused.
- A FASTA sequence whose name holds an accented character written by a Windows program keeps that character, in the list of records and in the LOCUS line when it is saved as GenBank; it was shown and saved as `?`. Such a file's `.fai` index, written by another program, is read instead of refusing the file.
- A BED, GFF, GTF or VCF track file that holds an accented character written by a Windows program is read, with the character; one such byte anywhere refused the whole file. The same for a bedGraph or wig file.
- A GenBank or EMBL file that starts with a byte order mark (saved as "UTF-8 with BOM" by a Windows editor) opens; it was refused.
- A track or signal file that starts with a byte order mark no longer puts its first line on a sequence of its own that matches nothing.
- A `.vcf.gz`, `.gff.gz` or `.bed.gz` compressed with plain gzip is read like one made with bgzip; it stopped with "failed to fill whole buffer", and a `.bed.gz` was read as GFF.
- An empty track or signal file is refused with a message instead of being loaded as a track with nothing in it.
- A GenBank file of several records that starts with a byte order mark lists all its records; the first one was left out without a word.
- A GenBank file of several records where a `//` line is missing between two records, or where a line inside a record starts with `//`, opens: its records were listed but could not be opened, added or searched ("Unexpected EOF").
- A track hub on disk (`hub.txt`, `trackDb.txt`) saved by a Windows editor keeps the accented characters of its labels, and one that starts with a byte order mark is recognised as a hub.
- A protein FASTA file, or a Features Database file, that holds an accented character written by a Windows program or starts with a byte order mark is read; the protein file was refused and the database file was left out of the list.
- Settings no longer says "Cannot be read" of a Primer Database file that is not UTF-8, which the program reads.
- Editing the bases of a large sequence (over 50 kb) no longer leaves the primer binding sites drawn where they were before the edit while they are looked for again: the sites the edit moved stop being drawn until the new ones arrive. The same for setting the origin, Linearize, Plasmid/Linear and Reverse Complement, which move every base.
- TscAI: the cut on the bottom strand was placed one base out, which also made the enzyme cut differently depending on which way round its site was read. Its site reads the same both ways, so it now cuts the same both ways (a 9-base overhang, as the supplier lists).
- A protein mutation (`p.Lys4Glu`) in a gene that runs through the origin of a plasmid is now made, including one whose residue the origin splits. It was refused with "those residues cross the origin": only `c.` and plasmid positions worked there.
- Command line: a highlighted region saved in a file is no longer read as a feature (`inspect` listed it, `checkup` analysed it, and one named like a gene made that name ambiguous).
- Opening a project saved by an older version no longer leaves an Undo step that removes its highlighted regions.
- The GC % track of the Alignment view no longer shows small notches along its bottom edge at some zoom levels with Windows display scaling at 125 % or 175 %.
- Sorting a table column: a cell such as `1,2` was read as 12. A comma now counts as a thousands separator only before three digits (`1,200`).
- A GFF track that writes `note=` in lower case has its notes read, as with `Note=`.
- Golden Gate messages about an internal, extra or left-over site now give where the site is (`101–106`), not where the enzyme cuts.
- A site between two bases at the very start or the very end of the sequence is no longer left out when a track's items are copied to features, exported or recapped for the whole sequence; the one before the first base is now also drawn.
- The NCBI genome search says when NCBI has more assemblies than the 25 it lists.
- The PDB lists (search and linked entries) say when the PDB has more entries than are listed.
- The protein motif search says that it stopped at 500 matches also when the next match is in another protein.
- "Add to Features Database" says how many of the selected features were left out, and why.
- Exporting GFF3, BED or a feature table says which features are not in the file because they are located on another record.
- Saving one record of a GenBank file of several records no longer changes the line endings, or a character that is not UTF-8, of the other records.
- Saving a sequence of a FASTA file that holds two sequences of the same name no longer overwrites the second one.
- An edit across the origin that is refused (a letter that is not DNA) no longer empties Redo.
- Two codon usage tables whose names differ only by punctuation no longer replace each other, and a project's table no longer takes the place of another project's table of the same name.
- The list of the enzymes you own is no longer left half written when the program stops while saving it.
- A recent or pinned file that cannot be reached (a drive that is not connected) stays in the lists, marked "(not found)"; opening it offers to remove it. It was dropped for good.
- Terminal: `open` no longer starts a program, or any file that is neither read here nor a report (its folder is shown), and a line a tool prints can no longer pass for the end of a run.
- When a file cannot be opened over a document with unsaved changes, that document gets its safety copy again at the next autosave.
- The command line answers with one `ERROR:` line, not a traceback, when it cannot write where `--out` says or when a design cannot be made.
- Assembly: Design Primers says why when a fragment cannot be given primers (a vector with the wrong number of sites), where it showed an unexpected-error box.
- Terminal: a run still ends with its summary when fastp's report is cut short or QUAST gives `-` for a length; the line says what could not be read.
- Codon usage tables: `nan` and `inf` are refused as a frequency, typed or read from a file, and exporting a table to a file that cannot be written says so.
- Reads: a variant scan that fails for any reason says so; it could stay on "scanning" for good.
- Detect Features: a feature that cannot be saved into another sequence of the file says so and the other sequences are still written.
- A SnapGene file with a feature or a primer site outside the sequence opens without it and says how many were left out; it was refused whole.
- A FASTA file that holds nothing but a byte-order mark is reported as empty.
- Installing ViennaRNA says so when PyPI's answer is not the one expected; the updater says the disk is full when it is, not that GitHub is out of reach.
- NCBI: the Open and Save buttons come back after a record that cannot be read, and a protein record with no protein says so.
- 3D structure: a structure file with a line that has no B-factor is read without it.
- A track item placed after the last base of the sequence is drawn in the Alignment view.
- In a BED, GFF, VCF, bedGraph or wig file, a sequence whose name starts with `track` or `browser` is read. Its lines were taken for header lines.
- The mark of bases deleted at the very start of the sequence no longer goes away when a feature is edited.
- Restriction cloning offers the fragments next to the cuts of an enzyme that cuts on both sides of its site (BcgI, BaeI and nine others). They were left out.
- Detect Features: a copy of a protein whose stop codon lies past the end of a linear sequence is now reported where it really is.
- A SnapGene file whose description holds `&amp;` or `&lt;` now shows the characters themselves.
- Copying a stretch no longer carries along a feature part that lives on another record, which the paste then refused.
- Reverse complement now turns a location written with uncertain ends (`(10.20)..30`) with everything else; it stayed on the old bases.
- An EMBL file whose name holds "rna" (`tRNA_region`) is no longer read as an RNA sequence.
- Reads: of two insertions seen as often at one place, the same one is now shown at every run.
- The frame of a protein match found on the bottom strand through the origin is now right.
- Plasmid Checkup: nothing is predicted when prediction is switched off (an RBS still was); a CDS in several parts is read part after part; and an origin or promoter name is matched as a whole word (`CEN` no longer matches inside "recent").
- Recode CDS: with /codon_start 2 or 3, the bases before the first codon are read as neighbours, so a site made across that edge is seen.
- A multi-record EMBL file can be used as the background genome; it was reported as "no genome set".
- Primers: the plate order sheet this program writes can be imported back.
- Search: Next and Previous in a file of several records follow the position of the hits, not the order the searches finished in.
- Sequence view: End puts the cursor at the end of its row and stays there; a click past the last base of a row no longer picks the feature or primer of the next row.
- Alignment view: a block read in the other direction is no longer selected one column off.
- Spacer Finder: one perfect site in the background genome now counts as another site, unless it is the guide's own site in that genome's copy of the open sequence (known by the bases around it, so also in a copy that was edited or cut at another place); and a check started by hand while the automatic one runs keeps its own status.
- Golden Gate: when the junction between two fragments spells an enzyme site, the overhang is now placed so that no primer tail carries that site. The analysis reported it as an extra site.
- 3D structure: the protein is cleaned before it is sent (a FASTA header, digits, spaces); Esc stops a local prediction; a title from the PDB is shown as text, not as HTML.
- Detect ORFs: no ORF is reported at a position past the end of a circular sequence any more (a reading that ran a full lap without a stop, with the table's other start codons).
- Tracks: the recap shows `.` for a feature with no direction, not `-`; Previous Item picks the nearest item before the cursor even where a long item covers it.
- Add Sequences: the name box shows the name that will really be written (spaces become `_`).
- The updater no longer refuses a release because of the case of the project's name in its address.
- Recoding a long CDS no longer freezes the window: it runs in the background with a Cancel button, and cancelling changes nothing.
- Adding sequences from a GenBank file that repeats a LOCUS name now takes each record's own bases; both records got the first one's.
- The Terminal deletes the folder it wrote the open sequence into when its session ends.
- The updater no longer refuses to install because the folder's name is written in another case (Windows).

**UI/UX**
- Recap of the Tracks names an unnamed highlighted region by its place (`101..500`), as the command line does; its name was left empty.
- The standard colours of the annotation types (Defaults tab of the colour picker, Settings > Colors) are laid out in three columns, all in view without scrolling.
- Go to Position (Ctrl+G) asks for the same number as the position box of the toolbar, so both put the cursor in the same place.
- The warning that your IDT login could not be stored securely is now a box of its own: the next status line erased it.
- Recode CDS: Apply is one Undo step. The bases and the CDS's /transl_table were two.

## 0.9.9 (2026-12-02)

**Features**
- Changed: the program is now called **DNAtelier** (it was openDNA). It starts with fresh settings: saved primers, settings, recent files, the NCBI key and downloaded genomes are not carried over. They stay, untouched, in `%APPDATA%\openDNA` and `%LOCALAPPDATA%\openDNA`.
- Changed: projects are saved as `.dnatelier`. A `.oDNA` project, and a GenBank file that holds guides, units or hidden items saved by openDNA, still opens (File → Open or drag and drop) and is written in the new form at the next save.
- Changed: the command line is `DNAtelier-cli`, and a portable copy names its data folder with `DNATELIER_DATA_DIR` (`OPENDNA_DATA_DIR` is no longer read).
- Changed: the Windows installer replaces an installed openDNA (one program in Apps, in a folder named DNAtelier) and takes openDNA's "Open with" entries away; `.oDNA` files are no longer offered to Windows.
- Removed: the naming vote on the start page.
- Added: one colour picker for every colour choice (features, tracks, highlights) with three tabs: **Defaults** (the standard colour of each annotation type, which can be changed there), **Swatches** (a grid of ready-made colours) and **Custom**; the last 10 custom colours are kept under the first two tabs. The standard colours are also on the new Settings → General → Colors page, each with a reset, and are saved in settings.ini only when changed.
- Added: right-click with only the cursor between two bases offers **Add Feature Between Bases…** (sequence and map views), which adds a site there (an insertion site that covers no base).
- Changed: New Feature from Selection (Ctrl+T) with only a cursor opens the dialog on the site at the cursor, instead of saying "Select some bases first".
- Added: built-in codon usage tables counted from NCBI RefSeq genomes (E. coli, B. subtilis, both yeasts, human, mouse, rat, hamster, zebrafish, fly, worm, Arabidopsis), usable with any genetic code, so Recode CDS works without importing a table; Recode CDS can also change the genetic code (pick a code and a table; the protein is kept and /transl_table is updated); Ctrl+C and right-click Copy Rows copy the selected rows of any result table (all if none are selected) as tab-separated text with the header row.
- Removed: Sidewinder assembly (to be written again later).
- Changed: downloaded genomes and NCBI records, 3D structures, the log and installed tools are kept in the local application-data folder (`%LOCALAPPDATA%\DNAtelier`), so they no longer travel with a roaming Windows profile; settings and primers stay in `%APPDATA%\DNAtelier`.
- Changed: the built-in multiple alignment lays every sequence on the first one and finds moved, inverted, duplicated and foreign stretches at any distance (marked by a coloured strip under the row and named on click); circular sequences that start at different bases line up, and sequences up to 200,000 bp are taken.
- Changed: the CRISPR specificity verdict looks at where the mismatches of another site are. A site with one mismatch and none in the seed (the 12 bases next to the PAM) is cut almost as well as the guide's own site and is now a problem (✗); before it was a warning, whatever the position. A site with a mismatch in the seed is still a warning. The command line gives `distal_sites_here` and `distal_sites_genome` beside the counts; Cas12a counts its seed from its PAM at the other end.

**Bugfixes**
- Setting a new origin on a plasmid that holds a site between two bases no longer writes a location that cannot be read (a negative number, or `20^21` on a 20-base circle), and a copy keeps the sites at its two ends and no longer takes the one just past its end.
- A wig track with `fixedStep` and no `span=` drew each value over the whole step; a value now covers one base, as the format says.
- A FASTA file whose last line is full and has no line end is no longer refused as unevenly wrapped.
- A multi-record GenBank file that could not be written (locked, read-only) no longer leaves its record marked as saved; a failure on a record edited earlier now shows "Save Failed" instead of an error with no message.
- The updater now asks about every window with unsaved changes, also when they are in a record of the file that is not the one shown.
- `DNAtelier-cli checkup` no longer stops on a CDS read in a eukaryotic host (its Kozak context is given as `rbs`).
- Search in the selection no longer says "No hits" when the search had stopped at 20,000 hits before reaching the selection: it says that it stopped.
- The Alignment view no longer hides the search hits past the first 3,000 of the sequence.
- Two reads of a pair that start at the same base are no longer coloured as an outward pair.
- A track file that a download cut short is no longer kept as if it were whole, and a hub cannot name a file outside the folder it is copied to.
- A track colour written as six digits (`000000`) is read as that colour, not as an Artemis colour number.
- A primer list or a Features Database file saved by Excel with accented letters no longer stops the program at start or when the database is listed.
- A range written backwards along a linear sequence (`o.520_3del`) is refused instead of being read as going through an origin that is not there.
- PCR with a reverse primer longer than the template says there is no product, instead of stopping with an error.
- Two records whose names differ only by a character a file name cannot hold (`read1/1`, `read1_1`) no longer share one safety copy.
- The protein panel counts the unknown residues (X) of the chain it weighs, not those after the stop codon.
- The From and To boxes no longer stop on a pasted character such as `²`.
- A local alignment no longer stops the program when its time limit is not a usable number.
- Highlight This Item is no longer offered for a track item that covers no base (it made the track summary fail).
- A site between two bases (an insertion site) was invisible in the sequence view, a lane was reserved and nothing drawn, and it could not be clicked; it is now a bar between the two bases, and its name shows when the pointer rests on it.
- A site between two bases at the start of a row, or after the last base, was not found by the window that starts or ends there, so it had no lane; the window now holds the site with the base after it.
- New Feature with only a cursor in the sequence now proposes a site between two bases at the cursor (`200^201`) instead of the invalid `201..200`; Add as Feature and Copy to Features add a site once, also for the origin of a circle (a track writes it as 0 or as the length).
- A site between two bases (an insertion site, `340^341`) now stays between two bases when the sequence is edited: an insertion or deletion next to it used to leave a location such as `340^344` or `340^340`, which other programs refuse and which this program read back as a range on the next open. An insertion exactly at the site leaves it before the new bases; deleting a neighbour moves it to the junction.
- `complement(340^341)` is now on the minus strand in the window, in GFF3, in BED and on the command line (it was read as the plus strand).
- Sites between two bases are written the same way everywhere: GFF3 start = end = k with `interbase=1` (and k = the length, not 0, at the origin of a circle, which GFF3 cannot hold and this program refused to read), BED k k, the command line `start` = `end` with `between_bases`; the NCBI feature table, which wrote them inverted (`341 340`, the minus strand), leaves them out and says so. Copy to Features turns a zero-length track item into the site instead of `341..340`.
- The GC % track no longer shows false 100 % bars (or stops with an error in a debug build) when the view of a circular genome runs through the origin: the bins start at the view's start and never cross the origin.
- A feature that sits between two bases (an insertion site, `340^341`) is now written to GFF3 as a zero-length site (start = end) instead of start = end + 1, which the GFF3 standard forbids and which could make another program refuse the whole exported file.
- Primer design no longer offers a pair that primes in a second place when a clean primer existed: every candidate is now judged, not only the 25 that looked best before specificity was checked.
- The primer ranking and the ✓/?/✗ marks can no longer disagree: the designed pairs, the Primers panel, PCR, KLD and the Assembly oligos are scored by one set of limits, all of them in Tools → Settings.
- The multiple alignment no longer gives a low, wrong identity without warning when a stretch is shifted far or two circular files start at different bases.
- Quick Align no longer leaves out a piece of the query that shares a few bases with the piece next to it.
- The command line translates a CDS as the sequence view does: a GTG or TTG start codon is Met, and /transl_except is followed.
- Adding the sequences of a file that names one sequence three times no longer freezes the program.
- Features, introns and ORFs that run through the origin of a circular sequence are now found, annotated, translated, selected and imported as one piece; importing names the multi-part features it leaves out.
- Typing bases at the origin, inside a feature that runs through it, now grows the feature with no hole; a whole-sequence source feature keeps covering the sequence when bases are typed at either end.
- Mutations: c.-N now wraps round a circle, an insertion at the origin of a CDS through it counts as coding, and a change in several CDSs gives one effect per CDS.
- Recoding a CDS through the origin is now one Undo step.
- Align: the gap at a strand change is measured the short way round a circle, and a paired Compare says it compared the two sequences as linear.
- GFF3 export now writes a valid CDS phase (0, 1 or 2) for every part.
- Locations like (10.20)..30 are drawn over their widest extent and written back unchanged; a feature that only points to another record is listed in a note when the file opens.
- Hairpin and primer-dimer checks now count mismatches, loops, bulges and dangling ends (as Primer3 does), so primers that were shown as clean but fold or pair with themselves are flagged.
- Saving a primer pair no longer stores one primer when the other cannot be saved; both are refused and the message says which and why.
- A primer's note is kept when you export the primer database and import it again, and a list row refused only for its note now says why.
- The primer database tab's New, Edit, Import and Delete are now recorded in Undo/History like the Primers panel.
- Exporting to GFF3, BED or the feature table from the command line no longer lists the whole-sequence "source" feature or the primer binding sites, as the window already did.
- Adding or removing a primer of the file now marks the file as modified, and Undo clears it again; a database-only change does not.
- Saving a primer already in the database for this file now makes it one of the file's own, as an undoable step.
- Pasting from the right-click menu or Edit > Paste into a sequence field, and into the New Sequence box, now cleans FASTA headers, spaces, numbers and line breaks like Ctrl+V does.
- A plain click on the red origin bar now places the cursor; Ctrl+click or right-click toggles endless scrolling.
- Messages no longer show "(s)": one item reads "1 item", several read "3 items".
- Structure downloads refuse any address that is not https://.
- A Golden Gate site too close to the end of a fragment now says its overhang runs off the fragment and how many bases to add, instead of "no site".
- Overhang pairs one base apart are no longer flagged when both are in the published high-fidelity set.
- Assembly "Save Primers to Database" can now be undone, keeps each oligo's kind as the primer's note, and clicking the empty space around the fragment boxes no longer opens the "choose a source" menu.
- A file with a feature on another record (like J00194.1:100..202) now opens; the feature is kept and saved as written, and a feature with a part on another record is also noted when the file opens.
- A minus-strand feature written as join(complement(...),complement(...)) is no longer stretched round a circle; its protein reads the same as complement(join(...)).
- Recode CDS starts on the CDS's own genetic code (it follows the codon usage table only when you change the table), and no longer freezes the window while it works.
- Saving a primer batch that holds the same name twice with different sequences now stores none of them.
- Importing a primer list uses a third column as the note only when the header names a note column (an IDT order sheet no longer gets "25nm" as a note), and a quoted note keeps its commas.
- The right-click menu of a sequence field is built by the program (Undo, Redo, Cut, Copy, Paste, Delete, Select All) instead of editing Qt's own.
- A file now opens with the standard genetic code unless it says otherwise (a project keeps its own), instead of the code the last file used.
- The genetic-code lists of the toolbar, Settings, Recode CDS and the codon editor now offer the same tables.
- PCR "Save Pair to Primer Database" keeps the pair selected and its product and checks shown, instead of resetting the designs.
- A file you save (Save, Save As, as a project) now appears in the recent files.
- Recode CDS draws the before/after panel for a CDS up to 30,000 bases (it was 3,000).

**UI/UX**
- A new icon and wordmark: the A of DNAtelier drawn as two DNA strands with a base pair.
- Every choice made from a menu is also in Tools → Settings: the theme, Open Files in Tabs and the start page at every startup on a new General → Interface page, Keep /translation Up to Date on the Genetic code page, and the Features Database sources searched on the Detect Common Features page.
- Recode CDS opens wide enough for its side panel to need no horizontal scrollbar, and the "Keep codons" method is gone (changing the genetic code already keeps the protein); the codon editor no longer has an "All tables" tick.
- Import primer list and Export primer database from the menu now use the same dialogs as the Primer Database tab; the menu export no longer shows the busy box.
- Recode CDS and Compare CDS are now one tool, "Recode CDS" (also in the right-click menu of a CDS): it shows the sequence before and after beside the settings and updates as you change them, warns when a new genetic code would cut a gene short, and keeps codons it cannot change (selenocysteine, stops read through).
- The pane view list says "Detect Common Features", like the menu and Settings; the full changelog window is titled "DNAtelier Changelog".
- Menu items whose name does not say what they do now show a one-line tooltip.
- The orange warning text in the primer tooltip and the KLD change list follows the light and dark themes.
- Primer checks gained a Run line (too many identical bases in a row), and the ? limits for hairpins and dimers joined the ✗ ones in Settings; the Assembly oligo table and the KLD primers show a score (0 is perfect, higher is worse).
- The Multiple alignment tab has a synteny plot above the alignment: each sequence's blocks in the colour of the stretch of the first sequence they match, and hovering a block draws lines that follow its stretch row by row from the first sequence down to it (they lean to a moved block and cross at an inverted one); a click on a block shows it in the alignment, and a legend under the alignment names the underline colours.


## 0.9.4 (2026-12-02)

**Features**
- Changed: openDNA continues under the name **DNAtelier**. This is the last openDNA: its next update installs DNAtelier in its place. DNAtelier starts with fresh settings; your saved primers, settings and downloaded genomes are not carried over and stay, untouched, in the openDNA data folders.
- Changed: the links to the project, its releases and its issues go to the DNAtelier repository.

## 0.9.3 (2026-11-30)

**Bugfixes**
- The blue buttons that run a tool (Design, Align, Perform Assembly) are readable again on Windows 11, where their white letters were drawn on a white button.
- Saving a primer pair designed in the PCR tab no longer fails with an error, and "Check for Updates" in the About window works again.
- A multi-record GenBank reference genome whose last record has no closing "//" now has that record searched for off-target sites too.
- The keyboard shortcuts list no longer mentions opening and closing the parts of a gene in the Features table, which does not exist.
- The help of the Alignment view no longer says that the wheel zooms or that a click on a track name hides it: the wheel scrolls the tracks, Ctrl+wheel zooms, and a track is hidden with its eye in the Tracks panel.

**UI/UX**
- Buttons sit in the same place in every tool: the settings and the button that runs the tool along the top, the final action (Open Product, Add Selected...) at the right end of the bar under the results; both are blue, and buttons that delete or remove are red.
- Every button, menu item and window title is in Title Case.
- The tools that open from a view's picker (Spacer Finder, Local Align, Restriction Digest, Detect Common Features, Detect ORFs, Plasmid Checkup) are no longer in the Tools menu (Ctrl+Shift+B and Ctrl+Shift+A still open Local Align and Detect Common Features), Align Clipboard opens the Local Align view, and their own Settings... and Genome Options... buttons are gone (the cog of the view opens the same page).
- A button that cannot be used yet says what is missing when you hover it, and the status line of every tool reads the same way (✓ green, ? amber, ✗ red).
- Result tables (Spacer Finder, Detect ORFs, Detect Common Features) fill the width of their view.
- The Synthesis login fields are no longer as wide as the window.
- The empty bands under the Assembly buttons and above the Recode buttons are gone.
- The tip at the bottom of the window is larger, and shortened with "…" instead of cut off.
- The editable sequence of a tool is headed by its file name ("pBAD30 (editable)"), the hint moving to the heading's tooltip.
- The "?" quick guide of every view is longer and follows the new guide, with a link to the view's section of it.

## 0.9.2 (2026-11-26)

**Features**
- Added: importing a track hub can also import its genome (a new tab, saved as a new project), instead of only mapping the tracks on the open file.

**Bugfixes**
- Importing a track hub no longer freezes for minutes when a server stops answering: Cancel works at once, and each file gives up after 15 seconds of silence.
- Opening an .oDNA project no longer adds a Sequence view that was not in the saved tabs.
- Long error and warning messages (such as the list of missing project files) no longer grow taller than the screen: the full text scrolls.

**UI/UX**
- The Filters and History buttons next to the background genome box show their name beside the icon.
- Importing a track hub copies four files at a time, shows each one's progress and its own cancel button, and can retry the ones that failed.
- Import > Tracks holds every track kind (one Track File entry, plus Track Hub; aligned reads moved here); importing features into the Features Database is now a button of that tab.
- A view's "?" quick guide is now a standard message box.

## 0.9.1 (2026-11-25)

**UI/UX**
- The start page's naming vote now offers Boundless DNA and Intelligent Design next to openDNA.

## 0.9.0 (2026-11-25)

**Features**
- Added: the Alignment view's Tracks panel shows, hides, reorders, groups and restyles many tracks at once (filter, multi-select, drag and drop, colour ranges, Group by Name); a project keeps the tracks' order, groups and look, and is now saved as `.oDNA` (File > Save as Project; the old `.odp` files still open).
- Added: signal tracks (bigWig, bedGraph, wig) drawn as bars, a line or a heatmap, on their own range, their group's or a fixed one, several in one row, the value under the mouse; bigBed annotation tracks; Import > Track Hub reads a UCSC track hub and loads its tracks in the hub's groups, labels and colours.
- Added: highlighted regions across the Alignment view's tracks (Regions tab, BED import and export), a recap table of every track over a selection or the highlights (CSV), a region exported as an image, and track items copied into the sequence as features (Copy to Features, Regions Above Threshold of a signal, next / previous item); commands `recap`, `print`, `track-features` and `signal-regions`.

**Bugfixes**
- Two track files with the same name (from two folders) load as two tracks instead of sharing one display.
- Alignment view: a click in the Tracks panel outside a row no longer drags a selection over the tracks below it, and the names of pinned tracks no longer sit under the colour stripe.
- Alignment view: dragging the tracks sideways no longer drags the names column and the overview along with them.
- Loading many track files at once no longer redraws the view after each file: 200 files load in under a second instead of most of a minute, and their files are read side by side (120 BED files: 0.5 s instead of 2.6 s).

**UI/UX**
- Highlights: right-clicking one in the view offers the same Remove, Colour and Recap as the Regions tab, and several can be handled at once.
- The start page's opening message has GitHub Sponsors and Ko-fi links to support the program.
- Alignment view: hidden tracks take no room, a new one-line Dense display, collapsible group lines, and a Fit button that squeezes the tracks into the pane.
- Alignment view: only the tracks in sight are drawn, and dense rows sit closer together, so hundreds of tracks scroll smoothly.
- Loading many track files at once gives one message for all their warnings instead of one per file.
- Alignment view: the Tracks panel opens by default and the names of the selected tracks are highlighted; clicking a name no longer hides the track.
- Alignment view: the sequence and the features stay pinned in view when the tracks scroll, and any track can be pinned or unpinned (right-click); the bases come first and the GC % is hidden until shown.
- Windows file association also covers `.oDNA` projects; whoever accepted the other file types is asked once whether to add it.
- Alignment view: a narrower names column with wrapped names and the file type, a bar between the names and the tracks, and thin vertical guides (Guides button) at 100 bp to 100 kb or more.
- Alignment view: taller lanes for BED and other annotation tracks, rows as tall as the items in view need (Expanded shows every item at once), the bases drawn at every zoom (a line when far out), right-click a highlight to remove it, smaller panel buttons, a track menu regrouped (Display, Scale, Signal, Colour, Items, Group), both ends of a fixed range in one dialog, a click on a track in the panel scrolls to it, an icon toolbar and a status bar (range, pointer, selection), eye toggles and file-type tags in the panel, colour stripes on track names, a line under the pointer showing its position and signal value, a draggable overview, the wheel scrolls the tracks and Ctrl+wheel zooms.
- Alignment view: right-click the ruler or a selection for the region actions, an item of a track to add it as a feature or highlight it; the Tracks panel has a Regions tab.

## 0.8.8 (2026-11-24)

**Bugfixes**
- Renaming a primer of the file that is not in the Primer Database renames it instead of adding a copy beside it; an assembly's primers not saved yet keep their name until Save puts them in the database.
- Two primers never share a name: the database refuses a name a primer of the file has, and a file (or primer list) that brings a name twice opens with name_1, name_2.
- Features hidden by hand stay hidden after the file is saved and opened again (kept with the hidden primers).

**UI/UX**
- The features table has a Visible column: untick a feature to stop drawing it, tick it to bring it back.

## 0.8.7 (2026-11-24)

**Features**
- Added: the Primer Database's Match column says where each primer binds the file open in the window, those primers listed first; its In file box (or right-click > Import) adds a primer to that file or takes it out.
- Changed: a file opens with no background genome; pick one in the toolbar's genome box. Primer binding has a minimum Tm of a site (40 °C by default), on the sequence and in the background genome; a site's Tm now counts its mismatches.

**Bugfixes**
- Primers and binding sites hidden in a file stay hidden after it is saved and opened again (kept in the GenBank file as a comment other programs ignore).

**UI/UX**
- The background genome list opens at its full width and place instead of growing after its animation.
- Best site only is renamed *Show only the best binding site by default*: it sets which sites are ticked until you tick or untick one yourself.

## 0.8.6 (2026-11-24)

**Features**
- Changed: a FASTA file's topology is read from its header ([topology=circular] or [topology=linear]); with no tag, one sequence is circular and several are linear.
- Changed: importing a GFF3/GTF track asks which feature types to keep (with their number of lines) and offers each line's colour and note; projects keep the choice.
- Added: where a primer binds is set in Settings (3′ bases compared, how many must match exactly, mismatches); Best site only, and a single binding site can be hidden without hiding the primer. Hidden primers and sites now last until the file is closed (a project keeps them).

**Bugfixes**
- A GFF3 track made only of `region` lines is no longer read as empty: only a line covering the whole sequence is left unticked.
- A GFF3 feature across the origin (end before start) is one feature on a circular sequence instead of an unreadable line; on a linear sequence openDNA offers to make it circular.
- Restore Defaults on the Primers settings page now restores 2 mismatches, the number used before any change.
- The NCBI API key is no longer kept as plain text: it goes to the system's secure store, like the synthesis logins.
- The start page and the full changelog fit on the screen again: what is new and the sponsor column scroll instead of growing past it.

**UI/UX**
- Start page: larger, the logo top left with Full changelog beside the welcome lines, the sponsors over the whole height, the links in the bottom bar beside Continue; the Assembly button is gone.
- The start page opens at the first start of each day; *Show at every startup* (off by default) replaces *Don't show at startup*.
- The Display filter has a Best site only switch under the primer sources; right-click a primer site for Hide This Site, or untick a primer or one of its sites in the Primers panel's Visible column.
- Primers panel: a primer's sites are listed straight under it (a primer with one site is a single row), Match says whether each is on the sequence or the background genome; the panel is no wider than the Features view and opening a primer keeps the column widths.
- No background genome is set at first (it was the example E. coli genome): pick one in the toolbar's genome box or Settings → Primers. The box keeps the last 8 genomes used, however they were set, and its list opens wider to show their full names.
- Settings → Primers is built like the other pages: PCR conditions, Primer binding (with the background genome) and Primer checks.

## 0.8.5 (2026-11-20)

**Features**
- Added: Synthesis tool (synthesis success check with the problem stretches highlighted, IDT complexity screen) and pLannotate in Detect Common Features.
- Changed: Local Align aligns every candidate place on several CPU cores and finds hits it used to miss; an optional time limit warns when it cuts the search.
- Added: Settings > General > Performance (CPU cores openDNA may use) and Help > Run Setup Again; new `oDNA-cli` commands split, merge, synthesis and wsltools.

**Bugfixes**
- The window no longer freezes on analyses of long sequences: they run in the background and the status bar says which.
- Restriction sites are shown on whole genomes (the 250 kb limit is gone; a 4.6 Mb genome takes 1.2 s instead of 7.8 s).
- A digest with more than 1,000 cuts no longer freezes openDNA: it says so and does not draw them.
- Saving a large GenBank file, autosave and the search bar no longer block editing.
- A difference in the last bases of a Local Align query is listed as a mismatch instead of being trimmed off the hit.
- Variants, Golden Gate, recombineering, find and repeats no longer ignore what lies across the origin of a circular sequence.
- Every search limit that cuts an answer is now said in the status line instead of cutting silently.

**UI/UX**
- Detect Common Features shows the sequence beside the features it finds, with a "In the file" column; a feature annotated the other way round is shown and Add turns it round.
- Tables sort by any column, filter by value, and right-click a cell to show only or hide.
- Local Align has an "Aligned (bp)" column; Synthesis shows its nine measures in three columns with no scroll.
- The start page has up to 4 sponsor slots and a tip of the day.

## 0.8.4 (2026-11-19)

**Features**
- Changed: about 250 restriction enzymes instead of 47, with a filter for enzymes that cut only methylated DNA (DpnI).
- Changed: an Open DNA Project (.odp) also keeps each digest's ticked enzymes and filters, and the sequence view's letter size and spacing.

**Bugfixes**
- The circular map's title shrinks and wraps to fit inside the circle.

**UI/UX**
- File tabs keep at least 12 letters of a name and go on a second row when they do not fit.
- A slider under the zoom adds space between the letters of the sequence view; the search box sits against the range boxes.

## 0.8.3 (2026-11-18)

**Features**
- Added: opens Benchling GenBank files (its primers are read as primers), APE (.ape) and EMBL (.embl) files.
- Added: a command line for scripts and AI agents (oDNA-cli.exe): KLD, PCR primer and recombineering designs for a table of mutations or regions.

**Bugfixes**
- Changes through the origin of a plasmid are supported in the command line designs.

## 0.8.2 (2026-11-17)

**UI/UX**
- The README has a feature list and new pictures of the 0.8 interface.

## 0.8.1 (2026-11-17)

**Features**
- Changed: the PCR tab has three panes (template, primers, product); choose primers, click them on the template, or select a region and press Design. Designed pairs get a heterodimer check.
- Added: Edit > Set Origin to Selection Start.

**Bugfixes**
- Ctrl+E edits the clicked feature again.

**UI/UX**
- The menus are shorter and grouped: items that are on the toolbar, the right-click menus or the keys left them.
- Right-click on a feature: Delete feature, Hide feature, Edit feature, then its translation items.

## 0.8.0 (2026-11-17)

**Features**
- Added: several files in one window, each as a file tab with its own view tabs, side panels, search and undo history (View > Open Files in Tabs goes back to one window per file).
- Changed: double-clicking a file while openDNA is open sends it to that copy; autosave recovery copies are kept in the program's data folder.

**Bugfixes**
- The mouse wheel over a range box steps the right amount.

**UI/UX**
- The range box is two boxes, From and To, that follow the selection (wheel: Shift by 10, Ctrl by 100).
- The genetic code and the background genome are labelled in the second row.

## 0.7.5 (2026-11-17)

**Features**
- Changed: the multiple sequence alignment view is now the Multiple alignment tab of Local Align.
- Removed: the portable folder zip and tar.gz of releases (the installer and the AppImage remain).

**UI/UX**
- Hover Assembly in a pane's picker (or Tools) to choose the method and open the panel on it.

## 0.7.3 (2026-11-17)

**Features**
- Added: KLD method in the Assembly panel: edit a plasmid in place and get the primers for point mutations, insertions and deletions.

**UI/UX**
- Removed bases leave a small inverted ^ above the gap until the file is saved.
- Right-click on selected bases is grouped and has Translate; right-click on a CDS has Copy Translation; the search box is wider.

## 0.7.2 (2026-11-17)

**Features**
- Changed: releases carry one SHA256SUMS file instead of a .sha256 beside every download.

**Bugfixes**
- The selection, its brackets and the search marks are always blue instead of a system accent colour that can be hard to read.

## 0.7.1 (2026-11-17)

**Features**
- Added: Windows installs with a setup program (no administrator rights) and updates itself in place; macOS and Linux get a .dmg and an AppImage that update themselves.

## 0.7.0 (2026-11-14)

**Features**
- Added: Terminal tool: a bash session with pipelines to align reads, assemble with Unicycler and run MAFFT or Clustal Omega, with presets and a QC summary.

**UI/UX**
- The Alignment view labels every variant and marks where reads break and stretches with no reads.

## 0.6.4 (2026-11-13)

**Bugfixes**
- Circular sequences no longer list a second, shorter ORF inside one that crosses the origin.
- Error reports and the log hide file paths that contain spaces.
- Updates are only accepted with a checksum from openDNA's own releases.

## 0.6.3 (2026-11-13)

**Features**
- Added: forward / reverse primer from the selected bases with Ctrl+R / Ctrl+Shift+R.

**UI/UX**
- Local Align is laid out as Query, Search in and results; the buttons that run a tool share one blue.

## 0.6.2 (2026-11-12)

**Bugfixes**
- The updater finds releases whose files carry the version in their name.

## 0.6.1 (2026-11-12)

**Features**
- Changed: database primers are hidden by default when a sequence opens (Display > Primers > From the database).
- Changed: released files carry the version in their name.

**Bugfixes**
- Old openDNA file-association entries are cleaned up and follow the program when it moves.

## 0.6.0 (2026-11-11)

**Features**
- Added: restriction and ligation cloning, codon tools, degenerate primers and oligo order export.
- Added: multiple sequence alignment view, repeats dot plot, library and folder search.
- Added: a settings dialog; files are written more safely.

## 0.5.0 (2026-11-06)

**Features**
- Changed: Cut / Copy / Paste in Edit; Undo and Redo say what they undo; images export with a light background by default.

**UI/UX**
- Buttons and toolbars no longer move or change size; tables fit what they hold.
- Menus in the usual order (File, Edit, View...); one range box in the toolbar (101..200); View > Theme; Help > Troubleshooting.
- The window remembers its size, the View switches and the column widths you set; status colours are readable in light and dark.
