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

![The main window on the E. coli BW25113 genome: the sequence with its genes and their translation, the circular map of the chromosome and the table of its features](docs/images/hero.png)

## Open and local

Your files stay where they are. DNAtelier opens the files of the other DNA programs and databases: GenBank (`.gb`, `.gbk`,
`.gbff`, from NCBI, Benchling, Addgene…), SnapGene (`.dna`), ApE (`.ape`), EMBL and FASTA (`.fa`, `.fasta`, `.fna`), with tracks in
GFF/GTF, BED, VCF, BAM, bigWig, bigBed, bedGraph and wig. It saves GenBank and FASTA, exports GFF3, BED, NCBI feature tables, SAM and
pictures (SVG, PNG, TIFF), and keeps a whole project — tracks, highlights, what each view shows — in one `.dnatelier` file. It goes
online only for what you ask of it (NCBI import, 3D structures, the update check) and says so first. Free software under the AGPL,
no account, no upload.

![The program's own Open box on a folder of sequence files, and one of them open in the window](docs/images/local_files.png)

## All the tools, interconnected in one window

Go from reading to editing to aligning on the same sequence without leaving the window: every view shares one file, one selection and
one undo history, so a change in the bases is already in the map, the reads and the primers.

![The alignment of a clone's reads above the sequence and the primer table, on one plasmid](docs/images/one_window.png)

## Every kind of data, on one sequence

Select a gene once and every view follows it: the reads mapped over it, its bases, and the protein it codes for — with GFF, BED, VCF,
BAM, bigWig tracks, UCSC track hubs and multiple alignments in the same window.

![One gene selected, shown at once in the Alignment view, the sequence and the Protein view](docs/images/data_kinds.png)

## The same functions, with or without a window

`DNAtelier-cli` runs the program's own code. An agent does none of the biology: it calls the same designer as the panel, with the same
defaults, the same limits and the same checks, and writes files you open in the window. Every command has a recipe written for agents.

![Ten KLD designs made from the command line, and one of them opened in the window with its primers](docs/images/agent.png)

## Built with the day-to-day in mind, by people who use it

Several files in tabs, each with its own views and undo. The *E. coli* genome opens in about a second, a 3.3 GB human genome FASTA
(705 records) in about five. NCBI import, autosave and crash recovery, a History in plain English, light and dark themes.

![Four files open in tabs, one of them a genome of two chromosomes with its map and features](docs/images/quality.png)

## Tools for when you need them

Terminal pipelines (map reads with bwa or minimap2, assemble with Unicycler, align with MAFFT), Plasmid Checkup, Local Align against a
genome, a primer database that says where each primer binds, ORFs, 3D structures, recoding and codon usage.

![The Terminal's pipelines, Plasmid Checkup, Local Align on a genome and the primer table](docs/images/power_tools.png)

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
