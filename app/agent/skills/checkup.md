# checkup: should each gene of the plasmid be expressed?

**Use when:** the user wants to know whether a construct will work as designed: for each CDS, is there a promoter upstream, a ribosome binding site, a terminator, a start codon, a stop with nothing in between? Same as the Plasmid Checkup window. Read-only. It checks the **design**, not expression levels: real terminators leak and predicted elements are only motifs.

## Command

```
checkup PLASMID.gb [--min-promoter N] [--min-stem N] [--rbs-reach N] [--no-predict] [--no-library] [--no-plannotate]
```

Elements come, in order of trust, from the file's own features (promoter, terminator, RBS, origin), from known parts found in it (the Features Database, as `annotate` does), and from predicted motifs (bacterial sigma-70 promoters, intrinsic terminators, Shine-Dalgarno sites). pLannotate's parts (when it is installed: `elements[].origin` is `pLannotate`) are used like library parts; `--no-predict` / `--no-library` / `--no-plannotate` leave a source out. The thresholds are the user's Settings > Plasmid Checkup values: `settings` shows each with where it came from and the range the window accepts; a value given here is used for this run only and never saved. Show the settings and wait for the user's OK before changing one.

JSON: `cds`, one per CDS: `verdict` (`Expressed`, `Likely`, `Unlikely`, `Not expressed`) in its `best_host`, `reasons`, and per host (`Bacteria`; also `Animal cells`, `Yeast / fungi` and `Plant cells`, each when the plasmid has a promoter of it, told by the promoter's name) the `promoter`, `terminator` and `rbs` used. `units` (each transcription unit: `promoter`, `terminator`, `start`, `end`, `strand`, `ending` = `intrinsic`, `rho-dependent?`, `polyA`, `terminator` or `runs on`, `ending_detail`, `tss_exact`, `eukaryotic`, `pol3`, `notes`, and the `cds` it carries; each host entry of a CDS also has the `ending` of its unit), `elements` (every promoter, terminator, RBS and origin with its `origin`: annotated, library or predicted), `origins` (each: `label`, `start`, `end`, `strand`, `name`, `host`, `copies_per_cell`, `incompatibility_group`, `note`) and `checks`: the plasmid checks, warnings first, each with `severity` (`warning` or `info`), `text` and, when it points at a place, 1-based `start` and `end` (selection genes, interference notes, the remarks on the origins, pLannotate not used, a *partial* part: a pLannotate fragment, which starts and ends nothing); `origin_notes` still lists the origin remarks alone.

## What to tell the user

Each CDS's verdict with its reasons in plain words (`relies on predicted elements` means no annotated promoter or terminator backs it: a prediction, to be confirmed). Promoters that need an inducer (araBAD, lac, tet, T7...) are named in the reasons: say which inducer. `rho-dependent?` means no hairpin + T tract was found in the annotated terminator: it may still stop transcription (rho-dependent), so say it is unconfirmed, not that it fails. A second CDS on a eukaryotic mRNA with no IRES or 2A before it is `Unlikely` (only the first is translated); an ATG with a good Kozak context before the first CDS is noted. A CDS joined to a neighbour by a 2A peptide (T2A, P2A...) is judged with it as one protein. A CDS marked `Not expressed` may only lack an annotation: ask whether the promoter is missing or just not annotated (`annotate` can find known ones).

**The plasmid checks**, in plain words. Selection genes (what lets the user keep the plasmid in a cell) are recognised from the CDS names and notes (`cds` shows them with their verdicts): AmpR, KanR, NeoR, CmR, HygR, PuroR, URA3... A gene counts in a cell only where its verdict there is `Expressed` or `Likely`. `no selection gene recognised for bacteria` (warning, on a plasmid with a bacterial origin) means none was *recognised*, not that none exists: ask whether the gene is unannotated or named something unusual. `no selection gene recognised for animal cells (fine for transient expression)` is only an info; so is `3 selection genes select in bacteria: ...`. The interference notes are info and never change a verdict: a transcript that `transcribes through` an origin or `over` genes of the other strand (antisense), and a terminator `not shown to be intrinsic` that is the only barrier before a promoter or gene (read-through is possible). Annotations are trusted: a mutation inside an annotated part (a dead promoter or enzyme) is not checked.

## Example

```
checkup demo/pBAD30_eilR.gb
```
