# How a feature's location is represented, level by level

A feature's place (`10..200`, `complement(join(4800..4862,1..20))`) is held in three levels. Each arrow between levels is ONE function
that does the conversion, so a reader of the code knows where a position can change form. Two pictures per step: BEFORE (commit
`2335d08`, the core kept GenBank `join(...)` and Python re-joined the parts on every read) and AFTER (now).

Notation (a file is named without its folder: `core/src/` for `.rs`, `app/` for `.py`): `path:line name` is the AFTER code; `path:line@2335d08 name` is where the same step was at commit `2335d08`
(`git show 2335d08:path`). A test (`tests/15_app_shell_online_infra/test_project.py::test_15_20_no_code_derives_the_hull_of_a_feature_from_its_spans_outside_units`)
fails when new code slices the sequence straight from `f.spans`.

## 0. The rule in one table

A circle of `n` bases; coordinates are 0-based, end excluded. The example is `n = 4862`.

| What the feature is | FILE (GenBank text, 1-based) | MEMORY, AFTER (core `Location`) | MEMORY, BEFORE (core `Location`) |
|---|---|---|---|
| inside the sequence | `1..20` | `Range(0,20)` | `Range(0,20)` |
| across the origin, one piece on each side | `join(4800..4862,1..20)` | `Range(4799,4882)`: ONE range, end past `n` | `Join[Range(4799,4862), Range(0,20)]` |
| the same on the bottom strand | `complement(join(4800..4862,1..20))` | `Complement(Range(4799,4882))` | `Complement(Join[...])` |
| the bottom strand in its own reading order | `join(complement(1..20),complement(4800..4862))` | `Complement(Range(4799,4882))` (written back as the line above) | kept as typed, NOT seen as crossing the origin |
| exons with a gap before the origin | `join(4800..4850,1..20)` | `Join[Range(4799,4850), Range(4862,4882)]`: increasing order, only the tail passes `n` | `Join[Range(4799,4850), Range(0,20)]` |
| text the program cannot read (fuzzy `(10.20)..30`, remote `J00194.1:100..202`, `bond`, `one-of`) | as typed | `External(text)` / `Bond` / ...: untouched, written back unchanged | the same |
| a line (linear sequence) | any | the text as parsed: never wrapped | the same |

A position is always read modulo `n`. In memory the first part starts inside the sequence (`< n`), parts are in increasing order,
and a feature never goes round more than one turn. Python sees the same thing: `f.spans == [(4799, 4882)]`, `f.location` is the
file text (`join(...)`).

## 1. FILE <-> MEMORY

### 1.1 Read: file -> memory

BEFORE: every reader stored the text as parsed. Nothing knew about the origin until Python asked for the spans.

```mermaid
flowchart LR
    GB["GenBank / .gbk text"] -->|"gb_io::reader::parse_file"| SEQ
    EMBL["EMBL text"] -->|"embl.rs:12@2335d08 to_genbank, then parse_slice"| SEQ
    DNA["SnapGene .dna XML"] -->|"dna_file.rs:276 parse_range: two Ranges for a wrap"| SEQ
    SEQ["gb_io Seq: features as Location trees (join(a..n,1..b) kept)"] -->|"document.rs:347@2335d08 new (Document::new)"| MEM["record.features: raw join trees"]
    MEM -->|"lib.rs:54@2335d08 Feature::from_gb: spans = locations::spans (parts as written)"| PY["Python Feature.spans = [(4799,4862),(0,20)]"]
    PY -->|"units.py:51@2335d08 spans: dnatelier_core.unwrap_spans on every read"| ONE["one stretch (4799,4882), made again by each reader"]
```

AFTER: the conversion happens once, when the document is made.

```mermaid
flowchart LR
    GB["GenBank / .gbk text"] -->|"gb_io::reader::parse_file"| SEQ
    EMBL["EMBL text"] -->|"embl.rs:12 to_genbank, then parse_slice"| SEQ
    DNA["SnapGene .dna XML"] -->|"dna_file.rs:276 parse_range"| SEQ
    SEQ["gb_io Seq: Location trees as in the file"] -->|"document.rs:347 new (Document::new)"| WRAP["locations.rs:263 wrap_in (circular only)"]
    WRAP --> MEM["record.features: ONE Range past n"]
    MEM -->|"lib.rs:56 Feature::from_gb: spans as held, location = unwrap_out text"| PY["Python Feature.spans = [(4799,4882)]"]
    PY -->|"units.py:51 spans: list(f.spans)"| USE["readers use it as it is"]
```

`.dnatelier` project files are a zip of `sequence.gb` (GenBank text) and `project.json` (`exports.py:175 project_meta`, `exports.py:200 save_project`, `exports.py:226 open_project`): the
features are read by the same `Document::open` (`document.rs:386`). FASTA has no features (`exports.py:48 sequence_fasta`).
GFF3 and BED are written from the features (section 1.2), never read back as features (loaded GFF/BED are tracks, not features).

### 1.2 Write: memory -> file

BEFORE: the tree was written as it was held, so the file text equalled the memory text. Python wrote the others from `f.spans`.

```mermaid
flowchart LR
    MEM["record.features: join trees"] -->|"document.rs:482@2335d08 genbank_record: clone, primers swapped in"| REC["Seq"]
    REC -->|"document.rs:1342@2335d08 write_record, gb-io writer"| GB["GenBank text"]
    MEM -->|"Python f.spans, raw pieces"| X["GFF3 / BED / TBL: exports.py:80@2335d08 gff_pieces cut units.spans again; exports.py:101@2335d08 bed_text and exports.py:115@2335d08 tbl_text used f.spans"]
```

AFTER: one function splits a range that passes `n` back into the usual text; every other writer asks `units.pieces`.

```mermaid
flowchart LR
    MEM["record.features: ONE Range past n"] -->|"document.rs:486 genbank_record"| COPY["clone + check_feature for given primers"]
    COPY -->|"locations.rs:304 unwrap_out: split_range at every multiple of n"| REC["Seq with join(...) text"]
    REC -->|"document.rs:1369 write_record"| GB["GenBank / EMBL-readable text"]
    MEM -->|"units.py:57 pieces"| W["exports.py:80 gff_pieces (GFF3), exports.py:98 bed_text, exports.py:112 tbl_text, cli.py:116 cmd_inspect (JSON: location text + hull)"]
```

Python-facing text: `Feature.location` (`lib.rs:56 from_gb`) is the same `unwrap_out` text, so a caller that edits it and sends it back
(`lib.rs:253 set_feature`, `lib.rs:816 to_gb`, `document.rs:955 set_feature`) goes through `wrap_in` again (`document.rs:1303 check_feature`).

## 2. MEMORY level

### 2.1 What the core holds

BEFORE: a feature was whatever tree the file had; `spans` flattened it; "through the origin" was a property found by
`through_origin` (`locations.rs:231@2335d08`) in the edit code and by `unwrap_spans` (`locations.rs:240@2335d08`) in Python.

```mermaid
flowchart TD
    T["Location tree: Range / Join / Complement / Order / External"] --> S["locations.rs:292@2335d08 spans: flat parts as written + strand"]
    S -->|"4 places in Python"| U["units.spans / extent / contains / read_dna: unwrap_spans on a copy"]
    S -->|"document.rs edit code"| TH["locations.rs:231@2335d08 through_origin: special cases"]
```

AFTER: the tree is the unwrapped form; `spans` is the truth for everybody.

```mermaid
flowchart TD
    T["Location tree: ranges may end past n on a circle"] --> S["locations.rs:474 spans: flat parts + strand (as held)"]
    S --> PY["Python f.spans, f.strand"]
    PY --> U["units.py: spans (same list), pieces (cut at the origin), extent (hull), contains / overlaps (modulo n), read_dna (bases)"]
```

The Python `Feature` (`lib.rs:56 from_gb`) is a read-only snapshot: `index, kind, label, location (file text), spans (as held), strand, qualifiers`.
Tool-made features (checkup units, primer sites, overlays) are `SimpleNamespace`s with their own `spans`, already cut at the origin
(`editor.py:182 split_at_origin`); `units.pieces` leaves such spans as they are, so every reader works on both.

### 2.2 Edits: memory -> memory

BEFORE: each edit had its own handling of the origin.

```mermaid
flowchart TD
    E1["replace / insert / delete -> document.rs:1203@2335d08 apply -> move_features:1258@2335d08"] --> D1["locations.rs:52@2335d08 after_delete (per part)"]
    E1 --> I1["locations.rs:20@2335d08 after_insert, or locations.rs:218@2335d08 after_insert_at_origin when through_origin"]
    E2["Copy / Rotate across the origin -> features_across:743@2335d08 -> clip_window:121@2335d08 (pieces, parts split in two)"]
    E3["edit_across_origin:781@2335d08, overwrite_across_origin:850@2335d08: two edits squashed / no feature change"]
    E4["reverse_complement:1049@2335d08: gb-io revcomp on the join form"]
    E5["linearize / topology: topology_edit:1099@2335d08 did not touch features"]
```

AFTER: the circle is the line repeated, so one rule serves every position.

```mermaid
flowchart TD
    E1["replace / insert / delete -> document.rs:1216 apply -> move_features:1270"] --> D1["locations.rs:146 after_delete: delete_at on lap 0, then on every lap the feature reaches, then normalize"]
    E1 --> I1["locations.rs:63 after_insert: insert_at at pos, pos+n+ins, ...; typed=false cuts a range at the origin first (split_at_origin:78)"]
    E2["Copy / Rotate -> document.rs:737 features_between (= :745 features_across) -> clip_features:751 -> locations.rs:335 clip_window: one piece per lap of the window"]
    E2 -->|"a copy is a line"| UO["locations.rs:304 unwrap_out at the width of the copy"]
    E3["document.rs:787 edit_across_origin, :856 overwrite_across_origin: unchanged logic, the periodic rules inside"]
    E4["document.rs:1055 reverse_complement: unwrap_all, gb-io revcomp, rewrap"]
    E5["document.rs:1109 topology_edit, :1084 linearize, :681 set_circular: features through unwrap_all / rewrap"]
    E6["document.rs:710 paste, :888 pcr_product: locations.rs:183 shift then wrap_in"]
    E7["document.rs:925 add_features, :955 set_feature, :988 edit_features: check_feature:1303 (wrap_in + validity)"]
```

The rules did not change (the tests in `core/src/document.rs` and the model in `app/selftest.py` `IdModel` say the same); they are now one
statement instead of two special cases. In particular bases typed at the origin of a feature through it go INTO it: the second lap's
insertion point (`pos + n + ins`) is strictly inside the one range. Bases that REPLACE others (`typed = false`) stay out: the range is first
cut at the origin, so the new bases sit between its two parts.

## 3. MEMORY -> UI (present)

BEFORE: every view took `f.spans` (raw pieces, so drawing worked) or `units.spans` (unwrapped, for hulls).

```mermaid
flowchart LR
    F["Feature.spans = raw pieces"] --> SV["sequence_view.py:1230@2335d08 _draw_feature: one polygon per piece"]
    F --> MV["map_view.py:671@2335d08 _arc_band: one arc per piece"]
    F --> GV["genome_view.py:600@2335d08 _paint_layers: pieces"]
    F --> FT["feature_table.py:49@2335d08 _row: f.location text, length = sum of pieces"]
    F -->|"units.extent / spans"| PV["protein.py ProteinView, tools.py:199@2335d08 annotated, checkup.py:1043@2335d08 _show"]
```

AFTER: a view that slices or draws lines asks `units.pieces`; one that wants the hull or the overlap asks `units.extent` / `overlaps`.

```mermaid
flowchart LR
    F["Feature.spans = ONE range past n"] --> P["units.py:57 pieces (cut at the origin)"]
    F --> X["units.py:74 extent, :80 contains, :86 overlaps, :105 read_dna"]
    P --> SV["sequence_view.py:1230 _draw_feature, :558 row_lanes: one polygon per piece"]
    P --> GV["genome_view.py:600 _paint_layers: pieces on a line"]
    P --> LN["editor.py:205 pack_lanes(features, n): lanes by pieces"]
    F --> MV["map_view.py:671 _arc_band: one arc, angle past 360 is the same circle (an arrow head at its end)"]
    F --> FT["feature_table.py:49 _row: text = file join, length = sum of parts"]
    X --> PV["protein.py ProteinView (extent, overlaps), tools.py:199 annotated, sequence_view.py:84 cds_codons -> codons:59 (units.spans, bases read modulo n)"]
    P --> EXP["exports.py:80 gff_pieces, :98 bed_text, :112 tbl_text"]
    F --> GEO["units.py:110 geometry: transcription units cut with pieces"]
```

## 4. UI -> MEMORY (select, add, edit)

BEFORE and AFTER are the same shape: the selection is always `[start, end)` with `end > n` meaning "through the origin" (the unwrapped
convention was already the UI's); only what it is turned into changed.

```mermaid
flowchart LR
    CLICK["click a feature / a range in a view"] -->|"editor.py:1189 select_feature"| B["editor.py:162 feature_bounds (units.extent): start, end past n"]
    B -->|"editor.py:1153 select: start brought into 0..n, never more than one turn"| SEL["Editor.start / end"]
    SEL -->|"editor.py:1182 selected_spans -> split_at_origin:182"| TWO["two pieces for copy and for drawing"]
    CHK["checkup.py:1043 _show: unit_extent (end past n)"] --> SEL
    SEL -->|"editor.py:1263 copy -> Document.copy_features lib.rs:273"| CLIP["fragment features (a line): file text + spans"]
    CLIP -->|"editor.py:1303 paste -> lib.rs:313 paste -> document.rs:710"| MEM["wrap_in at the destination length"]
    FORM["feature dialog: GenBank text, any of the forms of section 0"] -->|"editor.py:1408 set_feature -> lib.rs:253 -> document.rs:955"| MEM
```

BEFORE the text went into the tree as typed (`join(4800..4862,1..20)` stayed a join); AFTER `check_feature` (`document.rs:1303`) reads it with
`wrap_in`, so the same text, the unwrapped text (`4800..4882`) and the bottom strand's own order all give the same one range, and a
range that goes round more than one turn is refused.

## 5. Functions that changed role

| Function | BEFORE | AFTER |
|---|---|---|
| `locations.rs:263 wrap_in` | (did not exist) | file text tree -> one range past `n` (decreasing complement joins too) |
| `locations.rs:304 unwrap_out` | (did not exist) | one range past `n` -> the usual `join(...)` text; used by the writer, `Feature.location`, copies |
| `locations.rs:63 after_insert` | one point, `+ after_insert_at_origin:218@2335d08` and `through_origin:231@2335d08` for the origin | the line repeated: every lap the feature reaches; `typed` flag for replacements |
| `locations.rs:146 after_delete` | one point, parts as written | every lap; `normalize` brings the first part back inside and joins parts that meet at the origin |
| `locations.rs:335 clip_window` | pieces of a range, the part before the window start comes last | one piece per lap of the window, result unwrapped on a circle of the window's width; fuzzy text is clipped and shifted too |
| `locations.rs:183 shift` | `after_insert(loc, 0, k)` used as a shift | its own function |
| `locations.rs:240@2335d08 unwrap_spans`, `:231@2335d08 through_origin`, `:218@2335d08 after_insert_at_origin` | public, used by Python and the edits | removed |
| `lib.rs:1121@2335d08 unwrap_spans` (`dnatelier_core.unwrap_spans`) | Python function | removed |
| `lib.rs:56 Feature::from_gb` | text = tree text; spans = parts as written | text = `unwrap_out`; spans as held |
| `document.rs:347 new` (`Document::new`) | stored the trees | `wrap_in` on a circular record |
| `document.rs:486 genbank_record` | clone | clone + `unwrap_out` of every feature |
| `document.rs:501 circle` | (did not exist) | `n` on a circle, 0 on a line: the length locations wrap at |
| `document.rs:737 features_between` / `:745 features_across` | after_delete twice / clip_window only when the window passed the end | both are `clip_window` (`:751 clip_features`) then `unwrap_out` at the copy's width |
| `document.rs:1123 rotation` | `features_across(k, k+n)` | `clip_features(k, k+n)`: unwrapped on the new circle |
| `document.rs:1109 topology_edit`, `:1084 linearize`, `:681 set_circular` | features untouched | `rewrap` / `unwrap_all` (a line has no origin to cross) |
| `document.rs:1055 reverse_complement` | gb-io on the stored trees | `unwrap_all` before, `rewrap` after (gb-io only knows the join form) |
| `document.rs:1241 features_in` | one window shift for a wrapping query | the range and the window read modulo `n` (`0, n, -n`) |
| `document.rs:1270 move_features` | `circular` flag + `through_origin` | `circle` length; `source` still takes bases typed at either end |
| `document.rs:1303 check_feature` | span inside `0..len` | `wrap_in`, then inside `0..len` on a line, at most one turn on a circle |
| `code.rs:252 plan_cds_on`, `:311 cds_protein_on` | (did not exist; `plan_cds:246` refused ends past `n`) | a CDS through the origin: positions modulo `n` |
| `units.py:51 spans` | `unwrap_spans` of the raw pieces | `list(f.spans)` |
| `units.py:57 pieces` | (did not exist) | cut at the origin: what slices the sequence or draws a line |
| `units.py:74 extent`, `:80 contains`, `:86 overlaps`, `:105 read_dna`, `:110 geometry` | on top of the unwrapped copy | on top of `f.spans`; `geometry` cuts with `pieces` |
| `editor.py:205 pack_lanes` | by `f.spans` | by `units.pieces`, `n` given on a circle |
| `exports.py:80 gff_pieces` | its own cut of `units.spans` | `units.pieces` |
| `selftest.py` `IdModel` | read `f.spans` as the pieces of the model | reads `units.pieces` (the model still cuts a feature at the origin) |

## 6. What stays, and the limits

* A location the program cannot read (fuzzy ends, remote parts, `bond`, `one-of`, text kept as typed) is stored and written back unchanged.
  Its extent is the widest its numbers allow; a fuzzy location that crosses the origin is read as a line.
* A file that does not hold the usual shape (parts touching inside a join such as `join(1..5,6..10)`) round-trips untouched: only parts that
  meet exactly at the origin become one range, and are written as two again.
* `join(complement(1..20),complement(4800..4862))` is written back as `complement(join(4800..4862,1..20))`: the same bases and strand
  (Biopython reads both the same), a different text.
* A feature whose parts go round the circle more than once in a file is kept as read; one typed in the feature dialog is refused.
* The tests that hold this together: `core/src/locations.rs` tests (forms, edits, clip), `core/src/document.rs` tests (edits), `tests/01_file_formats_io/test_roundtrip.py`
  (every demo file, read-write-read, Biopython), `tests/01_file_formats_io/test_locations.py` (every text form),
  `tests/02_editing_history/test_documents.py::test_02_01_random_edits_keep_bases_and_features_then_undo_redo_exactly` with `app/selftest.py` (`IdModel`), and
  `tests/15_app_shell_online_infra/test_project.py::test_15_20_no_code_derives_the_hull_of_a_feature_from_its_spans_outside_units`.
