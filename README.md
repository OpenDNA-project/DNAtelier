<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/wordmark-dark.svg">
    <img src="docs/images/wordmark.svg" alt="DNAtelier" width="380">
  </picture>
</h1>

<p align="center"><strong>A free and offline DNA editor: read your files, plan assemblies and align reads, all in one window, with your data staying on your computer at all times. A complete command-line version lets AI agents run the same functions efficiently.</strong></p>

<p align="center">Open files · Every tool in one window · DNA, proteins, reads and tracks · Open genomes in seconds</p>

<p align="center">
  <a href="https://github.com/OpenDNA-project/DNAtelier/releases/latest"><img src="https://img.shields.io/github/v/release/OpenDNA-project/DNAtelier?label=latest&color=2b7a3d" alt="Latest release"></a><br>
  <strong>Download:</strong>
  <a href="https://github.com/OpenDNA-project/DNAtelier/releases/latest"><strong>Windows</strong></a> (10/11) ·
  <a href="https://github.com/OpenDNA-project/DNAtelier/releases/latest"><strong>macOS</strong></a> (14+, Apple Silicon or Intel) ·
  <a href="https://github.com/OpenDNA-project/DNAtelier/releases/latest"><strong>Linux</strong></a> (AppImage)
  · <a href="https://opendna-project.github.io/DNAtelier/guide/#chapter-0">25-minute tutorial</a>
  · <a href="https://opendna-project.github.io/DNAtelier/"><strong>Website</strong></a>
</p>

![The main window on the plasmid pBAD30-eilR: its bases with the features drawn over them, the circular map, and the table of its features](docs/images/hero.png)

## Open and local

Your files stay where they are, in the formats you and other programs already use. DNAtelier goes online only for what you ask of it
(NCBI import, 3D structures, UniProt matches, domains and similar proteins, the auto updater) and says what it sends. No account, no lag, data secured, works offline.

| File types | Extensions |
|---|---|
| **Sequences it opens** | GenBank (`.gb`, `.gbk`, `.gbff`) from NCBI, Benchling or Addgene · SnapGene `.dna` · ApE `.ape` · EMBL · FASTA (`.fa`, `.fasta`, `.fna`) |
| **Sequences it writes** | GenBank · FASTA (`.dna` and EMBL are read, then saved as GenBank) |
| **Annotation tracks** | GFF3, GTF, BED, bigBed · UCSC track hubs |
| **Reads and variants** | BAM · VCF |
| **Signal tracks** | bigWig, bedGraph, wig |
| **It exports** | GFF3 · BED · NCBI feature table (`.tbl`) and submission (`.fsa`) · SAM · protein FASTA · primer order files · pictures (SVG, PNG, TIFF) |
| **Its own project file** | `.dnatelier`: the sequence plus the tracks, the primers and sites you hid, the display switches and your pane layout |

## One file, multiple views

When a sequence is opened it is shared with all views. Select a gene in the Sequence view and every view follows it: you can see what aligns on it, or its protein, with one click. Edits and undo history are shared too, so a change you make in the bases is already in the map, the alignment and the protein sequence.

![The sequence, the circular map and the features table, with one gene selected in all three](docs/images/view_main.png)

![The Alignment view: the reads mapped over that gene, their coverage and the variants they carry](docs/images/view_reads.png)

![The Protein view, split: the protein that gene codes for, with its structure, hydrophobicity and charge under each residue, beside its 3D model from the PDB](docs/images/view_protein.png)

## The same functions, manually or through an agent

Want to run a batch of designs? Ask in plain words. `DNAtelier-cli` (command line interface) is a version of the program that gives access to its functions through a terminal, so the AI agents you already use (Claude Code, Codex, etc.) can call them. It uses the same code as the panels, so the AI agent plans the task and DNAtelier does the biology. Every command has a recipe written for agents to ensure they are used properly.

![An agent asked to alanine-scan a gene: it checks the residues, reports that one is already alanine, shows the settings it will use, and lists the primer pair of each mutation](docs/images/agent_chat.png)

## Built by a biologist for biologists

After ten years of using the existing software, DNAtelier is built to solve the issues I encountered with those tools:

- **Fast.** The *E. coli* genome opens in about a second; a 3.3 GB human genome FASTA (705 records) in under five. 100% local files and computing eliminate lag.
- **Highly customisable.** Several files in tabs, each with its own views and undo. Split panes freely, each showing any view or tool.
- **Control what you see.** A Display filter chooses what is drawn, and a History panel gives undo and redo.
- **A powerful search.** Customise the search to find exactly what you need, in the categories you need (sequence, protein, annotations, descriptions, etc.).
- **Safe.** Autosave and crash recovery.
- **Easy on the eyes.** Light and dark themes.

![A human-genome-sized FASTA (24 chromosomes and the mitochondrion at their real GRCh38 lengths, invented bases, demo annotations on chr1): the Map lists the chromosomes with a filter and a sort, next to the Sequence view and the Features table](docs/images/view_chromosomes.png)

![The same window in the light theme (upper left) and the dark theme (lower right), joined along a diagonal](docs/images/themes.png)

## Many tools in one sleek interface

From simple DNA sequence reading to genome assembly, through Terminal pipelines (map reads with bwa or minimap2, assemble with Unicycler, align with MAFFT), a Plasmid Checkup, Local Alignment tools, a primer and feature database common for all your files, 3D structures, recoding and codon usage etc. DNAtelier is filled to the brim with features, for beginners and power users alike.

| Type | Function | What it does |
|---|---|---|
| **Main views** | **Sequence** | Show the DNA sequence, features, primers and restriction sites. The main view |
| | **Map** | Circular or linear map, allows switching between chromosomes when opening a multi fasta/gb file |
| | **Alignment** | Show reads alignments (BAM), coverage and variants, plus GFF, BED, VCF, bigWig, bigBed, wig. Can import UCSC genome browser track hubs |
| | **Protein** | The protein of a CDS or a selected stretch of DNA, with one- or three-letter names, domains from UniProt and Pfam, the UniProt entry of the protein, similar proteins, and a 3D structure from the PDB or AlphaFold DB or predicted with ESMFold (the online ones only when you press their button) |
| **Annotations** | Features | Table of every feature; filter, edit, colour, show or hide them one by one or in batch. The Features Database can store your own annotations for easy reuse across your whole collection of sequences |
| | Primers | Table of the file's primers with where each binds, and the location of off targets if any. Scoring and specificity can also be checked against a specified background genome. The Primer Database keeps them centralized across all files |
| **Assembly** | Gibson / HiFi | Plans fragments, overlaps and oligos automatically |
| | Golden Gate (WIP) | Type IIS assembly with overhang checks |
| | Restriction / ligation | Cut and ligate with enzymes chosen from the sites |
| | KLD | Make your modification on the sequence and it generates primers for the Kinase, Ligase and DpnI protocol |
| | Recombineering | Select a region to replace, a cassette to replace it with and it designs oligos and outputs the modified sequence |
| | Primer design and PCR simulation | Designs primer pairs with DNAtelier's own scorer; simulates the product and makes an order sheet (direct command through API soon) |
| **Other tools** | Spacer Finder | CRISPR guides (SpCas9, SaCas9, Cas12a) with specificity checks |
| | DNA recoding | Recodes a CDS for another organism or genetic code |
| | Synthesis checker | Port of the Synthesis Success Calculator (Halper, Hossain & Salis, *ACS Synth Biol* 2020), a random forest that predicts the synthesisability of a sequence; needs ViennaRNA (can be installed at first start) |
| | Auto annotation | Detect Features, using your own Features Database and, optionally, pLannotate (installed once from the app; McGuffie & Barrick, *Nucleic Acids Res* 49, W516, 2021) |
| | Plasmid Checkup | Checks a plasmid for missing or broken parts and common problems (WIP) |
| | Restriction Digest | Simulates a digest with the enzymes you choose: fragments, sizes and a gel |
| | Terminal | Runs pipelines on your own sequences: map reads with bwa or minimap2, assemble with Unicycler, align with MAFFT |
| **Alignment tools** | Local alignment | Aligns a query to this sequence, with inverted and split pieces |
| | Multiple alignment | Built-in aligner, or reads MAFFT and Clustal Omega output |
| | Align against multiple files | Searches a query across a folder of sequence files |

## Get started

Download it for **Windows 10/11**, **macOS 14+** (Apple Silicon or Intel) or **Linux** (an AppImage, glibc 2.35+) from the
**[Releases page](https://github.com/OpenDNA-project/DNAtelier/releases/latest)**, which says what each file needs.

New here? The **[tutorial](https://opendna-project.github.io/DNAtelier/guide/#chapter-0)** takes about twenty-five minutes, offline, on files that ship with
the program (also in *Help > Tutorial*): sequencing reads show a stretch missing from a clone, Detect Features names it, and a KLD
insertion puts it back. The **[guide](https://opendna-project.github.io/DNAtelier/guide/)** covers every view and every tool.

## Privacy, bugs, licence

What is sent over the network, and what is kept where, is listed in [PRIVACY.md](PRIVACY.md). To report a bug use *Help > Report a
Problem* or [open an issue](https://github.com/OpenDNA-project/DNAtelier/issues/new/choose); for a security problem follow
[SECURITY.md](.github/SECURITY.md). [CONTRIBUTING.md](.github/CONTRIBUTING.md) explains how to run it from source, build it and run the tests.

Copyright (C) 2026 Antoine Champie. Free software under the **GNU Affero General Public License v3.0** ([LICENSE](LICENSE));
third-party components keep their own licences ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)). Contributions are accepted only with
the copyright assigned to the project owner ([CONTRIBUTING.md](.github/CONTRIBUTING.md#copyright-of-contributions)). Forks are welcome under
another name ([TRADEMARKS.md](TRADEMARKS.md)). The methods implemented are cited in *Help > Citations*.
