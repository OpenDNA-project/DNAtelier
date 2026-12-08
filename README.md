<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/wordmark-dark.svg">
    <img src="docs/images/wordmark.svg" alt="DNAtelier" width="380">
  </picture>
</h1>

<p align="center"><strong>A free DNA editor that works offline: read your files, design and assemble, align reads, and run the same functions from a command line.</strong></p>

<p align="center">Open files · Every tool in one window · DNA, proteins, reads and tracks · A command line that runs the same code · Genomes in seconds</p>

<p align="center">
  <a href="https://github.com/OpenDNA-project/DNAtelier/releases/latest"><img src="https://img.shields.io/github/v/release/OpenDNA-project/DNAtelier?label=latest&color=2b7a3d" alt="Latest release"></a><br>
  <strong>Download:</strong>
  <a href="https://github.com/OpenDNA-project/DNAtelier/releases/latest"><strong>Windows</strong></a> (10/11) ·
  <a href="https://github.com/OpenDNA-project/DNAtelier/releases/latest"><strong>macOS</strong></a> (14+, Apple Silicon or Intel) ·
  <a href="https://github.com/OpenDNA-project/DNAtelier/releases/latest"><strong>Linux</strong></a> (AppImage)
  · <a href="docs/guide/DNAtelier-guide.md#chapter-0">25-minute tutorial</a>
</p>

![The main window on the plasmid pBAD30-eilR: its bases with the features drawn over them, the circular map, and the table of its features](docs/images/hero.png)

## Open and local

Your files stay where they are, in the formats the rest of your lab already uses. DNAtelier goes online only for what you ask of it
(NCBI import, 3D structures, the update check) and says so first. Free software under the AGPL, no account, no upload.

| Category | Formats |
|---|---|
| **Sequences it opens** | GenBank (`.gb`, `.gbk`, `.gbff`) from NCBI, Benchling or Addgene · SnapGene `.dna` · ApE `.ape` · EMBL · FASTA (`.fa`, `.fasta`, `.fna`) |
| **Sequences it writes** | GenBank · FASTA (`.dna` and EMBL are read, then saved as GenBank) |
| **Annotation tracks** | GFF3, GTF, BED, bigBed · UCSC track hubs |
| **Reads and variants** | BAM · VCF |
| **Signal tracks** | bigWig, bedGraph, wig |
| **It exports** | GFF3 · BED · NCBI feature table (`.tbl`) and submission (`.fsa`) · SAM · protein FASTA · primer order files · pictures (SVG, PNG, TIFF) |
| **Its own project file** | `.dnatelier`: the sequence plus the tracks, the primers and sites you hid, the display switches and your pane layout |

## Every kind of data, on one sequence

Select a gene once and every view follows it. Each view opens in a pane of its own, and they share one file, one selection and one
undo history, so a change in the bases is already in the map, the reads and the protein.

![The sequence, the circular map and the features table, with one gene selected in all three](docs/images/view_main.png)

![The Alignment view: the reads mapped over that gene, their coverage and the variants they carry](docs/images/view_reads.png)

![The Protein view, split: the protein that gene codes for, with its structure, hydrophobicity and charge under each residue, beside its 3D model from the PDB](docs/images/view_protein.png)

## The same functions, with or without a window

Ask in plain words. `DNAtelier-cli` runs the program's own code, and an agent does none of the biology itself: it calls the same
designer as the panel, with the same defaults, the same limits and the same checks, and writes files you open in the window. Every
command has a recipe written for agents.

![An agent asked to alanine-scan a gene: it checks the residues, reports that one is already alanine, shows the settings it will use, and lists the primer pair of each mutation](docs/images/agent_chat.png)

## Built with the day-to-day in mind, by people who use it

Several files in tabs, each with its own views and undo. The *E. coli* genome opens in about a second, a 3.3 GB human genome FASTA
(705 records) in about five. Panes you split as you like, each showing any view or tool, a Display filter to choose what is drawn, a History
in plain English with undo and redo, NCBI import, autosave and crash recovery, light and dark themes.

## Tools for when you need them

Terminal pipelines (map reads with bwa or minimap2, assemble with Unicycler, align with MAFFT), Plasmid Checkup, Local Align against a
genome, a primer database that says where each primer binds, ORFs, 3D structures, recoding and codon usage.

| Type | Function | What it does |
|---|---|---|
| **Main views** | **Sequence** | Bases on both strands, translation, features, restriction sites; edit with undo |
| | **Map** | Circular or linear map; several chromosomes in one file |
| | **Alignment** | Reads (BAM), coverage and variants, plus GFF, BED, VCF, bigWig, bigBed, wig and UCSC track hubs |
| | **Protein** | The protein of a CDS or a selected stretch of DNA, with a 3D structure (WIP) |
| **Annotations** | Features | Table of every feature; filter, edit, colour, show or hide. The Features Database stores your own parts and the sources you enable |
| | Primers | Table of the file's primers with where each binds; scoring and specificity against a background genome. The Primer Database keeps them between sessions |
| **Assembly** | Gibson / HiFi | Plans fragments, overlaps and oligos |
| | Golden Gate (WIP) | Type IIS assembly with overhang checks |
| | Restriction / ligation | Cut and ligate with enzymes chosen from the sites |
| | KLD | Mutates a plasmid by inverse PCR: primers for kinase, ligase and DpnI |
| | Recombineering (WIP) | Designs oligos for lambda Red recombineering |
| | Primer design and PCR simulation | Designs primer pairs with DNAtelier's own scorer (Primer3's default melting-temperature conditions); simulates the product and makes an IDT order sheet |
| **Other tools** | Spacer Finder | Cas9 and Cas12a guides with specificity checks |
| | DNA recoding | Recodes a CDS for another organism or genetic code |
| | Synthesis checker | Port of the Synthesis Success Calculator (Halper, Hossain & Salis, *ACS Synth Biol* 2020), a random forest that predicts rapid synthesis; needs ViennaRNA |
| | Auto annotation | Detect Features, run through pLannotate (McGuffie & Barrick, *Nucleic Acids Res* 49, W516, 2021), which you install once |
| **Alignment** | Local alignment | Aligns a query to this sequence, with inverted and split pieces |
| | Multiple alignment | Built-in aligner, or reads MAFFT and Clustal Omega output |
| | Align against multiple files | Searches a query across a folder of sequence files |

## Get started

Download it for **Windows 10/11**, **macOS 14+** (Apple Silicon or Intel) or **Linux** (an AppImage, glibc 2.35+) from the
**[Releases page](https://github.com/OpenDNA-project/DNAtelier/releases/latest)**, which says what each file needs.

New here? The **[tutorial](docs/guide/DNAtelier-guide.md#chapter-0)** takes about twenty-five minutes, offline, on files that ship with
the program (also in *Help > Tutorial*): sequencing reads show a stretch missing from a clone, Detect Features names it, and a Gibson
assembly puts it back. The **[guide](docs/guide/DNAtelier-guide.md)** covers every view and every tool.

## Privacy, bugs, licence

What is sent over the network, and what is kept where, is listed in [PRIVACY.md](PRIVACY.md). To report a bug use *Help > Report a
Problem* or [open an issue](https://github.com/OpenDNA-project/DNAtelier/issues/new/choose); for a security problem follow
[SECURITY.md](.github/SECURITY.md). [CONTRIBUTING.md](.github/CONTRIBUTING.md) explains how to run it from source, build it and run the tests.

Copyright (C) 2026 Antoine Champie. Free software under the **GNU Affero General Public License v3.0** ([LICENSE](LICENSE));
third-party components keep their own licences ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)). Contributions are accepted only with
the copyright assigned to the project owner ([CONTRIBUTING.md](.github/CONTRIBUTING.md#copyright-of-contributions)). Forks are welcome under
another name ([TRADEMARKS.md](TRADEMARKS.md)). The methods implemented are cited in *Help > Citations*.
