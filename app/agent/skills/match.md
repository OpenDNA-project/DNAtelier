# match: the UniProt entry of a protein

**Use when:** the user wants the UniProt accession of a CDS (to annotate it, or to give AlphaFold DB the accession it needs), for one CDS or for a whole file. Same as the Protein view's **Match to UniProt**: the entry that has **exactly** the protein's sequence. It needs the network (rest.uniprot.org); `structure` is the other command that does.

## Privacy: tell the user what is sent

Only the **MD5 checksum** of each protein (32 letters and digits, not the sequence) goes to UniProt, then the UniParc identifier it answers. A file of many CDS sends one checksum after another with a short pause; a protein met twice is asked once. Say so before the first call (`settings.match.sends` says it too).

## Command

```
match FILE --cds NAME [--pick ACCESSION] [--write NEW.gb]
match FILE --all [--write NEW.gb]
```

- `--cds NAME`: one CDS, its label or `#INDEX` (as `feature`). `--all`: every CDS of the file. One of the two is required.
- `--write NEW.gb`: a **new** GenBank file with the accession of each matched CDS added as a `db_xref` (`UniProtKB/Swiss-Prot:P62593`, or `UniProtKB/TrEMBL:...` for an unreviewed entry). It never overwrites a file, and it never touches the input file or a UniProt `db_xref` the CDS already has. Without `--write` nothing is written. When nothing matched, no file is written (a warning says so).
- `--pick ACCESSION` (with `--cds`): stores that entry when several identical ones are listed.

JSON: `summary` (a sentence: `2 matched, 1 to choose`), and `cds`, one record per CDS with `status`:

| status | meaning | fields |
|---|---|---|
| `matched` | exactly one entry to store (the only one; or the only reviewed one; or the reviewed one of the file's organism) | `accession`, `reviewed`, `name`, `organism`, `gene`, `length`, `entry_name`, `db_xref`, `url` |
| `choose` | several identical entries and none preferred: **nothing is stored** (a warning says so) | `candidates` (the same fields, reviewed ones first, then those of the file's organism) |
| `no_exact_match` | UniProt has no entry with this sequence | `reason` |
| `obsolete` | UniParc knows the sequence but no active UniProtKB entry has it | `reason` |
| `skipped` | not searched: an internal stop codon, unknown residues, a CDS that cannot be translated, or **it already has a UniProt `db_xref`** (left as it is) | `reason` |

`written` (with `--write`): the file and how many accessions were stored.

## What to tell the user

The accession, name and organism for each match, and whether the entry is reviewed. For a `choose`, show the candidates and **ask which one**: never pick one yourself (DNAtelier does not guess among identical entries); then run again with `--pick`. A protein with no exact match is common (a variant, a fusion, a tag): say so; a similarity search is a different tool. A connection problem is an `ERROR:` line: relay it, do not retry in a loop.

## Errors you may see

| Message | Fix |
|---|---|
| `name the CDS to match with --cds NAME ... or every CDS ... with --all` | give one of the two |
| `No feature called` / `is a gene, not a CDS` | `inspect` lists the names and `#INDEX` |
| `--pick ... is not one of the ... identical entries` | choose an accession from `candidates` |
| `already exists` | choose a new file name for `--write` |
| `UniProt could not be searched` | the network or UniProt failed: nothing was stored; tell the user |

## Example

```
match demo/pBAD30_eilR.gb --cds araC --write example_matched.gb
```
