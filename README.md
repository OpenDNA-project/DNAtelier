<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/wordmark-dark.svg">
    <img src="docs/images/wordmark.svg" alt="DNAtelier" width="380">
  </picture>
</h1>

<p align="center"><strong>A free, open-source DNA editor that works offline, from a 5 kb plasmid to a whole genome.</strong></p>

![DNAtelier: the sequence, the circular map and the feature table of pBAD30_eilR, side by side](docs/images/editor.png)

## Why you will like it

### Edit without losing your annotations
Insert, delete or Set Origin and every feature stays on the right bases, even `join`, `complement` and features across the origin.
Unlimited undo with a plain-English History, autosave and crash recovery.

### Primers and PCR that check themselves
Tm, hairpins, self-dimers and binding sites on one scorer, a three-pane PCR tab (template, primers, product), design for a region and oligo order export.

![The Primers tab with a PCR product](docs/images/primers_pcr.png)

### Assembly with every junction on a card
Gibson / HiFi, [Golden Gate](docs/guide/DNAtelier-guide.md#chapter-13), KLD, restriction and ligation cloning. Each junction shows its joining bases, Tm and GC, and whether the circle closes.

![The Assembly tab rebuilding pBAD30 from two fragments](docs/images/assembly_gibson.png)

### Reads and alignment, IGV style
Coverage, variants and the reads themselves next to the features of the same sequence, plus Local Align and multiple alignment.

![The Alignment view: coverage, variants and mapped reads](docs/images/reads_coverage.png)

### Cas9, SaCas9 and Cas12a guides
Cut sites, scores and off-targets, in the sequence or in a background genome.

![The guides of a sequence with their scores](docs/images/cas9_guides.png)

### A command line for agents
`DNAtelier-cli` runs the same code as the window, with a recipe per command that an agent can read.

```
DNAtelier-cli variants demo/tutorial_plasmid.gb demo/tutorial_reads.bam
DNAtelier-cli kld check demo/tutorial_plasmid.gb ala_scan.csv
```

## Get started

Download the installer for **Windows 10/11**, **macOS 14+** (Apple Silicon or Intel) or **Linux** (an AppImage, glibc 2.35+) from the
**[Releases page](https://github.com/OpenDNA-project/DNAtelier/releases/latest)**, which lists what each file needs.

New here? The **[tutorial](docs/guide/DNAtelier-guide.md#chapter-0)** takes about twenty-five minutes (also in *Help > Tutorial*): find a
missing promoter in sequencing reads and repair the plasmid by Gibson. The **[guide](docs/guide/DNAtelier-guide.md)** covers every view and tool.

## Privacy

DNAtelier only goes online for features you choose (NCBI import, 3D structures, the update check) and tells you first.
[PRIVACY.md](PRIVACY.md) lists exactly what is sent. To report a bug use *Help > Report a Problem* or
[open an issue](https://github.com/OpenDNA-project/DNAtelier/issues/new/choose); to help with the code see [CONTRIBUTING.md](CONTRIBUTING.md);
for security problems see [SECURITY.md](SECURITY.md).

## Licence

Copyright (C) 2026 Antoine Champie. Free software under the **GNU Affero General Public License v3.0** ([LICENSE](LICENSE)); third-party
components keep their own licences ([THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md)). Contributions are accepted only with the copyright
assigned to the project owner ([CONTRIBUTING.md](CONTRIBUTING.md#copyright-of-contributions)). Forks are welcome under another name
([TRADEMARKS.md](TRADEMARKS.md)). The methods implemented are cited in *Help > Citations*.
