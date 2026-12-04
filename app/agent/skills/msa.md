# msa: align several sequences and compare them

**Use when:** the user has two or more sequences (variants of a plasmid, reads, homologous genes) and wants them aligned, with identity to the first one and a consensus. Same built-in aligner as the Multiple alignment tab: every sequence is laid out on the first one, and moved, inverted and duplicated stretches are found at any distance. Read-only (writes a file only with `--out`).

## Command

```
msa A.gb B.gb [C.gb ...] [--out ALIGNED.fa]
msa MULTI.fasta [--out ALIGNED.fa]
```

Each argument is a file with one sequence, or a file of several records (a multi-FASTA, a GenBank file of several LOCUS records): all its records are aligned, so `msa reads.fasta` is enough. `FILE#NAME` picks one record of such a file. Sequences are named by the record's name, as the window's Files… choice names them: a name an earlier sequence has gets its file's name in brackets (`name (file)`), and a name still repeated gets a number. The first is the reference of `identity_to_first` (a gap counts as a difference). `--out` writes the alignment as FASTA to a **new** file (an existing file is an error: nothing is overwritten).

JSON: `width`, `consensus`, `warnings` (a sequence that matches nothing, a circular one read from another base...), and per sequence `name`, `file`, `length`, `circular`, `identity_to_first` (percent), `blocks` and `aligned` (with `-` for gaps).

Each block is a stretch of the sequence (`start`..`end`, 1-based; `end` < `start` runs through the origin) with its `kind`: `in place`, `moved` (matches the reference elsewhere than its order says), `inverted` (matches the other strand; shown reverse-complemented under the reference), `duplicate` (a second copy of a reference stretch), `unmatched` (no match in the reference: shown as an insertion). All but `unmatched` give `reference_start`..`reference_end`, `strand` and `identity`. The first sequence has no blocks.

## Limits

Sequences up to 200,000 bp each. Everything is aligned to the first sequence: a stretch two other sequences share but the first lacks is shown as an insertion in each, side by side, aligned with each other. For a reference-free alignment of many divergent sequences the user needs MAFFT or Clustal Omega (DNAtelier's Terminal tab).

## Example

```
msa demo/pBAD30_eilR.gb demo/pFG051_Chlor.gb
```
