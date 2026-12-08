# Command line vs windows: parity audit (2026-12-04)

**Status: every item below is fixed** (branch `cli-parity`): each step both sides do is one function of the compute module that the window
and the command both call, and each command's test in category 14 compares the command with that function. Left by design: `repeats`
through the origin (the window's input is text, with no topology).

Every command was traced down to the shared module function on both sides. All commands share their **compute** function with the
window. What differs is the code around it (defaults, filtering, ranking, how files are written), which each side wrote for itself.
No test in category 14 goes through the window's own code: each compares the command with the module function, so a panel can drift
without any test failing.

## A. The two give different answers today

| Command | Difference | Who is right |
|---|---|---|
| pcr | Window marks a pair ⚠ when its checks are fine but it has notes (pcr.py:298); the command says `ok` | window |
| recombineering | Panel builds the arms itself with `circular=True` hard-coded (assembly_panel.py:1340): on a linear genome it wraps round the ends instead of refusing | command (`R.design_primers`) |
| recombineering | "The region removes/cuts feature X" warnings exist only on the command line (cli.py:493) | both should warn |
| recombineering | Primer names: panel `Rec 101-121-F`, command `Rec-F` | one rule |
| export fasta | Command writes `[topology=circular]`, the window does not (main.py:1668 vs exports.sequence_fasta) | decision |
| export genbank | Command drops a .dna file's primers (passes `None`; window passes `file_primer_features()`) | window |
| order | >96 primers: `NAME_plate2.csv`… are not checked before writing, so they can be overwritten | bug (command) |
| merge | `--names` with a space goes onto the LOCUS line and breaks the record; names are cleaned by a copy of `multigb.record_name` | bug (command) |
| align | A query given as a file skips `clean_query` (U→T, size cap) and the 4-bp minimum | window |
| track-features | Takes the *first* loaded track, not the file asked for (cli_tools.py:837): wrong track with a project | bug (command) |
| track-features | Label: window uses the track's display name, command the file name | window |
| inspect / feature | A CDS the window still translates (Copy Translation) gets only a note on the command line | window |
| annotate | Detect Features reads `visible_features`: a part matching a feature the user **hid** is "new" in the window and Add annotates it twice; the command calls it already annotated | bug (window, in annotation.py) |
| checkup | Same hidden-feature effect on library parts | bug (annotation.py) |
| guides | After a full check the window re-sorts by verdict, then score; the command keeps score order, so `rank` differs | window |
| sites --digest | Window drops a ticked enzyme that does not cut and de-duplicates cut positions; the command keeps both | window |
| variants | Contig picked without `fasta_record`; window's "Apply All Consensus Changes (N)" counts changes it then does not apply | both |
| codon | Window accepts `/transl_except` and writes the target code (`/transl_table`) of the usage table; the command refuses the first and never writes the second | window |
| search | No IUPAC switch on the command line; primers always left out | window |
| msa | Duplicate record names: window renames `name (stem)`, command `name_1` | window |
| ncbi | Large-record consent asked even when the record is cached; key not validated | window |

## B. Written twice (equal today, free to drift)

- kld: the edited plasmid with its primers (kld.py:330 and cli.py:348).
- pcr: the two cap warnings ("only the best N", "window narrowed").
- gibson: settings → `auto_primers`/`analyse`/`simulate`; `assembly.py` hard-codes a third copy of `GIBSON_DEFAULTS`; primers rebuilt instead of `d.rows`.
- codon: the rules dict (dialog `rules()` vs CLI kwargs), the GC low>high check.
- annotate: which hits are ticked by default (dialog :396 vs CLI fresh/turn).
- variants: the consensus filter (window, CLI, test).
- sites: names → cut positions → fragments (tools.py:698 and cli_tools.py:79).
- guides: stretch → candidates → cap → scan.
- signal-regions / print: defaults (min_length 1, gap 0, width 1600) typed twice.
- Project + track loading: `cli_tools.track_editor` vs `main.load`/`_apply_project`/`load_track`: two loaders that already differ
  (the window adopts the project's genetic code and codon table; a track with no feature of the chosen types).
- Feature bases "read_dna, then reverse-complement": three copies (cli, annotation, editor).

## C. Fine

synthesis; align and repeats call the same functions (repeats: the window's input is text with no topology, so through-origin
stretches are command-line only by nature); defaults and limits of kld, pcr, recombineering, gibson come from the module constants.
