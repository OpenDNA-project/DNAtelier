# domains: the UniProt and Pfam domains of a CDS

**Use when:** the user wants to know where the domains of a protein lie (a kinase domain, a zinc finger, a signal peptide, a Pfam domain), on the protein and on the DNA, or wants them written into the file as features. Same as the Protein view's **Domains…** button and **Add Domains as Features**. It needs the network (rest.uniprot.org and www.ebi.ac.uk/interpro); `ncbi`, `structure` and `match` are other commands that do.

## Privacy: tell the user what is sent

Only the **UniProt accession** goes to UniProt and, for Pfam, to the EBI's InterPro: never the sequence (`settings.domains.sends` says it). When the CDS has no accession and you give none, `match`'s exact lookup runs first: then only the **MD5 checksum** of the protein is sent, to UniProt, before the accession. Say so before the first call. Answers are kept 30 days on this computer: a second run for the same accession asks nothing (`from_cache`).

## Command

```
domains FILE --cds NAME [--accession P12345] [--no-uniprot] [--no-pfam] [--write NEW.gb]
```

- `--cds NAME`: the CDS, its label or `#INDEX` (as `feature`); its protein is read up to the first stop, as the Protein view reads it.
- `--accession`: the UniProt entry to take the domains from. Default: the one in the CDS's UniProt `db_xref`; with none, the exact match by checksum runs first. If that finds no single entry (several identical ones, none, an obsolete record) **no domains are returned** and a warning says so: run `match` to see the candidates, ask the user which entry is theirs, and give it with `--accession`. An accession whose entry is not exactly this protein is allowed: its domains are placed where the sequences line up, with the identity in the answer and a warning.
- `--no-uniprot`, `--no-pfam`: leave a source out for this run (the saved choice, in Settings > Protein, is never changed). UniProt gives domain, repeat, zinc finger, DNA binding, motif, signal peptide, transit peptide and transmembrane regions; Pfam (through InterPro) gives domains, repeats and motifs, not families.
- `--write NEW.gb`: a **new** GenBank file with each domain written as a `misc_feature` over its codons (on the CDS's strand, joined where the CDS is, across the origin if it is), with a `/label`, a plain `/note`, `/db_xref` `PFAM:` and `InterPro:` for Pfam, and DNAtelier's own `/DNAtelier_domain` qualifier, so DNAtelier draws them as domains when it opens the file. When the accession was found by the exact match it is stored on the CDS as a `db_xref`, as the window stores it. It never overwrites a file or touches the input; a domain that is in the file already as a feature is not written again.

JSON: `cds`, `index`, `amino_acids`, `accession`, `entry` (UniProt's entry name), `identity` (1 for the same protein), `from_cache`, `domains` (the new ones), `in_file` (the domains the file holds as features already), `warnings`. Each domain: `name`, `source` (`UniProt` or `Pfam`), `type`, `accession` (Pfam's, or the UniProt entry's), `interpro` (the InterPro entry, for Pfam), `start` and `end` (amino acids of the CDS's protein, 1-based), `lane` (overlapping domains are in different lanes: 1, 2, ...), `location` (the GenBank location of its codons: `complement(join(...))` for the reverse strand, a join where the CDS has one), `url`. `written` (with `--write`): the file, how many features, whether the accession was stored.

## What to tell the user

The domains, each with its source, its type, its amino acids and where it lies on the DNA, UniProt and Pfam apart (a Pfam domain is often a UniProt domain seen by another database: say so, not that there are two). If a warning says the entry is not exactly the protein, say how identical it is. No domains is an answer (many proteins have none listed): do not retry. A connection problem is an `ERROR:` line: relay it, do not retry in a loop.

## Errors you may see

| Message | Fix |
|---|---|
| `No feature called` / `is a gene, not a CDS` | `inspect` lists the names and `#INDEX` |
| `A UniProt accession is 6 to 10 letters and digits` | give a real accession |
| `The domains could not be fetched` | the network, or UniProt or InterPro, failed (or the accession does not exist): nothing was written; tell the user |
| `both sources of domains are switched off` | the saved settings and the flags left no source: drop `--no-uniprot` or `--no-pfam` |
| `already exists` | choose a new file name for `--write` |

## Example

```
domains demo/pBAD30_eilR.gb --cds araC --write example_domains.gb
```
