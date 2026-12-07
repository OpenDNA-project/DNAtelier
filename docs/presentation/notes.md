# Speaker notes

One paragraph per slide of `DNAtelier.pptx`, in order; the same text is in each slide's own notes pane.
Both come from `build.js`, so edit the note there and rebuild (see README.md) rather than editing this file.

## 1. DNAtelier

This is DNAtelier: a desktop program for working on DNA sequences — plasmids, genomes, reads — that runs entirely on your own machine. It is free software under the AGPL, there is no account and nothing is uploaded. In the next twenty minutes I want to show three things: that everything you need sits in one window over one file, that the tools in it are the ones you actually use day to day, and that the same code is callable from a command line, so an agent or a script gets exactly the result the window would give.

## 2. One construct, several programs

Think about what a single cloning job costs you in programs. The design lives in a sequence editor. The sequencing reads go to a genome browser, because the editor cannot show a BAM. The primers end up in a spreadsheet, scored by whatever calculator you had open. Each handover is an export and an import, and every one of them loses something: the annotations, the colours, which primer was for what. Worse, the moment you edit a base in one program, every file you exported from it is quietly stale. None of this is hard science — it is just spread out, and increasingly it is spread out across browser tabs on somebody else's machine, behind an account.

## 3. One window over one file

DNAtelier is a desktop editor that opens the formats you already have — GenBank, SnapGene .dna, FASTA, EMBL, .ape — and writes them back. A whole project, with its tracks, highlights and what each view is showing, saves into one file. It goes online only for the things you ask it to do: fetching a record from NCBI, pulling a 3D structure, checking for an update — and it tells you before it does. This picture is four corners of the same program: the sequence with its features, a Gibson assembly with every junction checked, mapped reads with their coverage, and Cas9 guides with their off-targets. Four jobs that would normally be four programs.

## 4. Menus, tabs, panes, status bar

The window is deliberately ordinary. Menus and a toolbar at the top, then a row of file tabs — several files open at once, each with its own views and its own undo — then the panes, then a status bar that tells you what is selected. The part worth pointing at is the pane title bar: it is a view picker. A pane is not fixed to one job; you choose what it shows. The default layout is the Sequence on the left with the Map and the Features on the right, but if you want three alignments or a protein beside the bases, you just pick them. The picture is annotated with fourteen areas; chapter 1 of the guide walks through each of them.

## 5. Select once, and every view follows

This is the idea the whole program is built on. There is one open file, one selection in it, and one undo history — and every pane is a view of that, not a copy of it. Click a gene in the Features table and it is selected on the map, highlighted in the bases, centred in the reads above it, and translated in the Protein view, all at once. Edit a base and the change is already in the map, in the reads and in the primer table; there is nothing to refresh and nothing to re-export. That is what the picture shows: the same protein-coding gene, at the same moment, in the Alignment view, in the sequence and in the Protein view.

## 6. Annotations that move with the bases

A feature is any gene, promoter, terminator, origin, tag or note of your own. It carries a name, a type, a location in GenBank syntax, a direction, a colour and whatever qualifiers you want to hang on it. Two things matter here. First, a feature that runs through the origin of a circular plasmid is a join, and it stays one feature — it is not silently cut in two, which is where a lot of tools quietly lose your annotation. Second, features move with their bases: insert fifty bases upstream and everything downstream shifts with them, and that is what gets written back into the GenBank file. Detect Features goes the other way: it tells you what is already in a sequence you were handed.

## 7. Every pair comes with its checks

Select a region, right-click, Design Primers. You get a PCR tab with the pairs ranked best first, and for the pair you choose, the full set of checks: hairpin, self-dimer, heterodimer, the 3-prime end, and specificity. Specificity is the one that matters and the one that is usually missing: a primer is only unique against something, so there are two checks, one against the sequence itself and one against a background genome you set — the host your plasmid is going into. In this picture no genome is set yet, and the row says so rather than passing quietly. And there is exactly one scoring ruleset in the program. The PCR designer, the Primers panel, the KLD designer and the Assembly oligos all call it, with every limit exposed as a setting, so two tools can never disagree about the same primer.

## 8. Every junction checked before you order

Assembly takes pieces of DNA and gives you the product plus the oligos that make the joins work. Gibson and HiFi, restriction and ligation, KLD, with Golden Gate and Recombineering still being finished — those two carry a WIP badge in the program, and I would rather say so than let you find out. You set how many fragments, the overlap length, the overlap Tm and the annealing Tm, and each junction is checked and shown to you before anything is ordered. The oligos are scored by the same primer rules as everything else. One safety property worth stating: assembly never modifies the files you build from. The product opens as a new unsaved sequence, so a bad design costs you nothing.

## 9. A genome browser under your sequence

The Alignment view is a genome-browser pane that sits under the sequence and shares its coordinates: reads, coverage, variants, annotations and signal tracks, lined up with the bases above them. It reads BAM, BED, GFF and GTF, VCF, bigWig, bigBed and bedGraph, it will take a UCSC track hub, and it will show a multiple alignment. Tracks sit beside the sequence rather than inside it — they are not part of the file — and a project file remembers which ones you had loaded and what each view was showing. Local Align is the quick version: paste a sequence, and it lines it up against yours and finds the pieces, the inversions and the deletions.

## 10. The same functions, with or without a window

DNAtelier-cli is the same program with no window. That is not a figure of speech: the command calls the function the panel calls, with the same defaults, the same limits and the same checks, so a result on the command line is the result the window would have given. Answers come back as JSON; a problem is one ERROR line and exit code 1. Every command ships a recipe written for agents — skills list names them, skills show prints one — and the rules are strict on purpose: look before you write, check before you run, show the settings and wait for the user's go-ahead, and relay every warning. The point to take away is that the agent does none of the biology. It fills in a table and calls the tool, and the files it writes open straight back in the window, as the picture shows.

## 11. Twenty-five minutes, offline, on files that ship with it

Chapter 0 of the guide is one story, and it is the honest test of everything on the slides before this one. You designed a plasmid, you built it, you sequenced the clone, and something is wrong. Open the design. Load the reads: every read carries a change in araC, and 28 bases are missing at position 4,809 with no feature to explain them. Detect Features tells you what that piece was. You edit a copy to match what you actually have, and then a Gibson assembly puts the missing piece back, with every junction checked. Step six hands the next job to an agent on the command line — ten KLD designs — and opens the result back in the window. Twenty-five minutes, no internet, no account, on files that come with the program, so nothing touches your own data. Help, then Tutorial, opens it.

## 12. Download it, and it is yours

It is a download and a double-click: Windows 10 or 11, macOS 14 and up on Apple Silicon or Intel, and Linux as an AppImage on glibc 2.35 and up. The releases page says what each file needs. The licence is the AGPL version 3 — free software, source included, and anything you build on it stays free too; third-party components keep their own licences and the methods implemented are cited in Help, Citations. There is no account and nothing is uploaded: the program goes online only for an NCBI import, a 3D structure or the update check, and it says so first. What is sent and what is kept is written out in PRIVACY.md. Forks are welcome under another name. Start with Help, then Tutorial.
