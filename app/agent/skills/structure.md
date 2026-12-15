# structure: a 3D structure for a CDS

**Use when:** the user wants a protein's 3D structure as a PDB file (to open in a viewer, or to judge a model) and what the database says about it. Same as the **3D structure** window of the Protein view, with the same sources and the same cache. It needs the network; `match` is the other command that does.

## Privacy: tell the user what is sent

What leaves the computer depends on the source (`settings.structure.sends` says it): **auto** tries the cache first, then AlphaFold DB (only the UniProt accession is sent; only when the CDS has one or you give it), then the PDB (**the protein sequence** goes to search.rcsb.org), then ESMFold (**the sequence** goes to api.esmatlas.com, run by Meta). **pdb**: the sequence goes to RCSB PDB. **alphafold**: the accession only. **esmfold**: the sequence. **--pdb CODE**: only the code. If the sequence is confidential (an unpublished protein), do not use auto, pdb or esmfold: tell the user, and let them choose. Nothing is sent when the cache already holds the answer.

## Command

```
structure FILE --cds NAME --out FOLDER [--source auto|pdb|alphafold|esmfold] [--accession P12345] [--pdb 1BTL]
```

- `--cds NAME`: the CDS, its label or `#INDEX` (as `feature`); its protein is read up to the first stop, as the Protein view reads it.
- `--out FOLDER`: where the PDB file goes (made if needed), named after the CDS (`araC.pdb`). A file that exists is never overwritten: choose another folder.
- `--source`: `auto` (the default, as the window's Auto), `pdb` (the best PDB entry of 90 percent identity or more, no list to pick from), `alphafold` (needs an accession), `esmfold` (up to 400 amino acids: a longer protein is an error naming the limit). The window's *Linked entries* and *Local command* sources are not offered.
- `--accession`: a UniProt accession for AlphaFold DB. Default: the one in the CDS's UniProt `db_xref` (`match --write` puts it there).
- `--pdb CODE`: fetch that PDB entry (a four-character code) with its identity and coverage against the CDS's protein; do not combine it with `--source`.

JSON: `file`, `bytes`, `source` (which source gave it), `detail` (one line), `from_cache` (the structure was already in the cache, shared with the window), `amino_acids`, `mean_plddt` (predictions only) and `info`: what the window's info panel shows, where known: `Protein`, `Source`, `Entry`, `Method`, `Resolution`, `Organism`, `Identity`, `Chain covers`, `Chains`, `Mean pLDDT`, `Link` (the entry's page).

## What to tell the user

Where the model came from (an experimental PDB entry, or a prediction), its `Entry` and `Link`, and for a PDB entry its method, resolution, identity and coverage. For a prediction (AlphaFold DB, ESMFold) the mean pLDDT: above 90 is very reliable, below 50 is not; a prediction is a model, not a measurement. A protein shorter than 25 amino acids cannot be searched in the PDB. An `ERROR:` line says why nothing came (a service down, no structure, the ESMFold limit): relay it, do not retry in a loop.

## Errors you may see

| Message | Fix |
|---|---|
| `No structure found.` followed by what each source said | try a source by name, or give an `--accession` |
| `AlphaFold DB needs a UniProt accession` | run `match` first, or give `--accession` |
| `ESMFold (the ESM Atlas) predicts up to 400 amino acids` | use another source; the protein is too long for ESMFold |
| `is not a PDB code` / `was not found` | check the code |
| `already exists` | choose a new folder with `--out` |
| `not a CDS` / `No feature called` | `inspect` lists the names and `#INDEX` |

## Example

```
structure demo/pBAD30_eilR.gb --cds araC --source esmfold --out example_structure
```
