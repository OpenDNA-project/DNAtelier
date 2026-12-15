# match: the UniProt entry of a protein

**Use when:** the user wants the UniProt accession of a CDS (to annotate it, or to give AlphaFold DB the accession it needs), for one CDS or for a whole file. Same as the Protein view's **Match to UniProt**: the entry that has **exactly** the protein's sequence. It needs the network (rest.uniprot.org); `structure` is the other command that does. With `--similar` it instead lists the proteins that merely **resemble** the CDS's protein (BLAST against Swiss-Prot), for when there is no exact match.

## Privacy: tell the user what is sent

Only the **MD5 checksum** of each protein (32 letters and digits, not the sequence) goes to UniProt, then the UniParc identifier it answers. A file of many CDS sends one checksum after another with a short pause; a protein met twice is asked once. Say so before the first call (`settings.match.sends` says it too).

## Command

```
match FILE --cds NAME [--pick ACCESSION] [--write NEW.gb]
match FILE --all [--write NEW.gb]
match FILE --cds NAME --similar [--email ADDRESS] [--pick ACCESSION --write NEW.gb]
```

- `--cds NAME`: one CDS, its label or `#INDEX` (as `feature`). `--all`: every CDS of the file. One of the two is required.
- `--write NEW.gb`: a **new** GenBank file with the accession of each matched CDS added as a `db_xref` (`UniProtKB/Swiss-Prot:P62593`, or `UniProtKB/TrEMBL:...` for an unreviewed entry). It never overwrites a file, and it never touches the input file or a UniProt `db_xref` the CDS already has. Without `--write` nothing is written. When nothing matched, no file is written (a warning says so).
- `--pick ACCESSION` (with `--cds`): stores that entry when several identical ones are listed.
- `--similar` (with `--cds`, one CDS only): the similarity search, see below.

JSON: `summary` (a sentence: `2 matched, 1 to choose`), and `cds`, one record per CDS with `status`:

| status | meaning | fields |
|---|---|---|
| `matched` | exactly one entry to store (the only one; or the only reviewed one; or the reviewed one of the file's organism) | `accession`, `reviewed`, `name`, `organism`, `gene`, `length`, `entry_name`, `db_xref`, `url` |
| `choose` | several identical entries and none preferred: **nothing is stored** (a warning says so) | `candidates` (the same fields, reviewed ones first, then those of the file's organism) |
| `no_exact_match` | UniProt has no entry with this sequence | `reason` |
| `obsolete` | UniParc knows the sequence but no active UniProtKB entry has it | `reason` |
| `skipped` | not searched: an internal stop codon, unknown residues, a CDS that cannot be translated, or **it already has a UniProt `db_xref`** (left as it is) | `reason` |

`written` (with `--write`): the file and how many accessions were stored.

## `--similar`: the most similar proteins (BLAST at EMBL-EBI)

**This sends the protein SEQUENCE** (not a checksum) **and a contact email address** (EBI requires one with every job; it is used only to reach the sender if a job misbehaves) to EMBL-EBI's BLAST service (`www.ebi.ac.uk`). Tell the user before running it (`settings.match.sends` says it too), **ask which address to use** (never invent one: `--email ADDRESS`, used for this run only, or the one saved in DNAtelier's Settings > Protein), and run it only when they want it, typically after `no_exact_match`. The search usually takes **under a minute** (longer when the service is busy: the command waits, asking every 5 seconds, and gives up after 10 minutes). Do not run it in a loop.

JSON: `summary`, `cds`, `amino_acids` and `similar`: up to 10 hits, best first (smallest e-value), each with `accession` (a Swiss-Prot entry), `name`, `organism`, `identity_percent` (the same amino acids in the best alignment), `coverage_percent` (the part of the CDS's protein inside an alignment), `evalue`, `bit_score`, `length`, `inference` and `url`. `similar` is `[]` (and a warning says so) when BLAST finds nothing.

- `--email ADDRESS`: the contact address for this run (never saved). Without it the saved one is used; with neither the command stops before sending anything.
- `--pick ACCESSION --write NEW.gb`: a **new** GenBank file whose CDS carries `/inference="similar to AA sequence:UniProtKB:ACCESSION"` (an earlier note of that kind is replaced: one similar protein is kept). The pick must be one of the hits. It is **never a `db_xref`**: a similar protein is not the same protein, so it gives no accession for `structure` or `domains` and does not block an exact match later. `--write` without `--pick` is an error; without `--write` nothing is written.
- Never pick for the user: show the table (accession, name, organism, identity, coverage, e-value) and ask which one, if any. A 95 % identity over 100 % of the protein is a close relative; 30 % over half of it is a distant one.

## What to tell the user

The accession, name and organism for each match, and whether the entry is reviewed. For a `choose`, show the candidates and **ask which one**: never pick one yourself (DNAtelier does not guess among identical entries); then run again with `--pick`. A protein with no exact match is common (a variant, a fusion, a tag): say so, and offer `--similar` (it sends the sequence and an email address to EMBL-EBI: say that too). A connection problem is an `ERROR:` line: relay it, do not retry in a loop.

## Errors you may see

| Message | Fix |
|---|---|
| `name the CDS to match with --cds NAME ... or every CDS ... with --all` | give one of the two |
| `No feature called` / `is a gene, not a CDS` | `inspect` lists the names and `#INDEX` |
| `--pick ... is not one of the ... identical entries` | choose an accession from `candidates` |
| `--pick ... is not one of the ... hits` | with `--similar`: choose an accession from `similar` |
| `--similar searches one CDS` / `--write stores one similar protein` | give `--cds NAME` (not `--all`); give `--pick ACCESSION` with `--write` |
| `BLAST service could not be searched` | the service is busy, failed or timed out: nothing was stored; tell the user, try again later |
| `needs a contact email address` | ask the user for one and give `--email ADDRESS` |
| `already exists` | choose a new file name for `--write` |
| `UniProt could not be searched` | the network or UniProt failed: nothing was stored; tell the user |

## Example

```
match demo/pBAD30_eilR.gb --cds araC --write example_matched.gb
match demo/pBAD30_eilR.gb --cds araC --similar --email name@example.org
```
