"""The commands of the command line for agents that are not table batches (see cli.py, which registers them and holds what they share).
Each one calls the function the matching window calls and answers with one JSON: the settings that shaped it (`settings`) and `warnings` to relay.
Read-only analyses (no `check`/`run` pair, nothing written): `sites`, `guides`, `repeats`, `search`, `align`, `msa` (`--out` writes one FASTA),
`checkup`, `annotate` (`--add` writes a copy), `variants` (`--apply` writes a copy). Files: `export`, `order`. Network: `ncbi`, `structure`, `match`
(`match --write` writes a copy), `domains` (`--write` writes a copy).
Two are batches with `check` then `run`, a table in and files out, like the ones in cli.py: `codon` and `gibson`."""
from uikit import plural
import json
import re
import sys

import fileio
import units
from contextlib import contextmanager
from pathlib import Path
from types import SimpleNamespace

C = None   # the cli module (set by register): its helpers (load, given, ...) are shared, not copied
UserError = None


def csv_list(text):
    return [t.strip() for t in (text or "").split(",") if t.strip()]


def answer(settings, caps=(), **fields):
    """The JSON of an analysis. `caps`: a text for every limit the run reached (a list cut short, a search stopped, a sequence not read in
    full): each is a warning, so a cut answer is never taken for the whole one."""
    return {"settings": settings, "warnings": C.setting_warnings(settings) + [c for c in caps if c], **fields}


def pick_enzymes(names):
    """The enzymes called `names` (each once, in order); an unknown name is an error that lists the known ones."""
    import enzymes
    by_name = {n.lower(): e for e in enzymes.COMMON for n in (e.name, *e.aliases)}   # an isoschizomer's name picks the enzyme listed
    picked = {}
    for name in names:
        if name.lower() not in by_name:
            raise UserError(f"No enzyme called {name!r}. The enzymes DNAtelier knows: {', '.join(e.name for e in enzymes.COMMON)}.")
        picked[by_name[name.lower()].name] = by_name[name.lower()]
    return list(picked.values())


def end1(end, n):
    """The 1-based last base of a 0-based end (exclusive) on a circle of n, so a piece that runs over the origin ends where it should."""
    return (end - 1) % n + 1


def region_bounds(doc, text):
    """(start, end) 0-based, end exclusive, of `START..END` (1-based, inclusive) or of the whole sequence when `text` is empty."""
    if not text:
        return 0, doc.length
    first, last = C.target_range(doc, text)
    return first - 1, last


# ---- sites: restriction enzymes and digests ---------------------------------------------------------------------------------------

def cmd_sites(args):
    import enzymes
    import tools
    doc = C.load(args.file)
    chosen = pick_enzymes(csv_list(args.enzymes))
    cutting = pick_enzymes(csv_list(args.digest))
    digest = [e.name for e in cutting]
    lo = 1 if args.min_sites is None else args.min_sites
    flt = enzymes.EnzymeFilter(min_sites=lo, max_sites=1 if args.min_sites is None and args.max_sites is None else args.max_sites)   # (the window's default: unique cutters)
    seq = doc.sequence(0, None).upper()
    cuts = enzymes.find_cuts(seq, doc.circular, list({e.name: e for e in chosen + cutting}.values()) if chosen else None)   # (None: all)
    listed = []
    for e in chosen or tools.listed_enzymes(cuts, flt):
        found = cuts.get(e.name, [])
        listed.append({"enzyme": e.name, "site": e.site, "notation": enzymes.notation(e), "ends": enzymes.describe(e).split(", ", 1)[1], "count": len(found),
                       "cuts": [{"top_after_base": t, "bottom_after_base": b} for t, b in found],   # (0 = before the first base)
                       "sites": [{"start": s + 1, "end": end1(en, doc.length), "strand": st} for s, en, st in enzymes.site_spans(seq, doc.circular, e)]})
    names, frags, idle = tools.digest(doc.length, doc.circular, cuts, digest) if digest else ([], [], [])
    idle = f"{', '.join(idle)} {'does' if len(idle) == 1 else 'do'} not cut this sequence: left out of the digest." if idle else ""
    out = answer({"filter": {"min_sites": flt.min_sites, "max_sites": flt.max_sites, "min_site_length": flt.min_size,
                             "applies": "no: the enzymes were named" if chosen else "yes"}}, caps=[idle], length=doc.length, circular=doc.circular, enzymes=listed)
    if digest:
        out["digest"] = {"enzymes": names, "fragments": [{"size": size, "start": a + 1, "end": b, "left": left, "right": right} for size, a, b, left, right in frags]}
    return out


# ---- guides: Cas9 / Cas12a ---------------------------------------------------------------------------------------------------------

def cmd_guides(args):
    import cas9
    from cut_sites import NUCLEASES
    doc = C.load(args.file)
    by_name = {n.name.lower(): n for n in NUCLEASES.values()}
    if args.nuclease.lower() not in by_name:
        raise UserError(f"No nuclease called {args.nuclease!r}. Choices: {', '.join(n.name for n in by_name.values())}.")
    nuc = by_name[args.nuclease.lower()]
    a, b = region_bounds(doc, args.region)
    if args.top is not None and args.top < 1:
        raise UserError("--top must be at least 1.")
    found, shown, seq, error = cas9.find_guides(doc, nuc, (a, b) if args.region else None, args.top or cas9.MAX_CANDIDATES)
    if error:
        raise UserError(error)
    max_mm = C.given(args.max_mm, cas9.DEFAULT_MAX_MM, cas9.MAX_MM_LIMITS, "--max-mm")
    ref, specs = None, []
    if shown:   # (the background genome is only opened when there is a guide to check)
        import primer_panel
        ref = None if args.no_genome else primer_panel.genome()
        specs = cas9.scan(doc.sequence(0, None), doc.circular, doc.name, shown, nuc, max_mm["value"], ref)
        shown, specs = cas9.ranked(shown, specs)   # (the window's order once every guide is checked)
    n = doc.length
    guides = []
    for rank, (g, spec) in enumerate(zip(shown, specs), 1):
        guides.append({"rank": rank, **cas9.guide_row(nuc, g, spec, n)})
    genome_name = ref.name if ref is not None else None
    settings = {"cas9": {"nuclease": {"value": nuc.name, "source": "command line"}, "max_mismatches": max_mm,
                         "region": {"value": args.region or "whole sequence", "source": "command line" if args.region else "default"}},
                "background_genome": {"value": genome_name, "source": "none: --no-genome" if args.no_genome else "DNAtelier settings (Primers > Options)" if ref else "none set: no genome check"}}
    cap = f"Only the best {len(shown)} of the {len(found)} guides found are listed and checked (--top N lists more)." if len(found) > len(shown) else ""
    return answer(settings, caps=[cap, cas9.ambiguity_note(seq)], guides_found=len(found), guides=guides)


# ---- repeats: what two sequences share (the Compare view of Local Align) -----------------------------------------------------------

def cmd_repeats(args):
    import repeats
    a = C.load(args.file)
    b = C.load(args.other) if args.other else a
    lim = repeats.LIMITS
    settings = {"repeats": {"min_length": C.given(args.min_len, repeats.DEFAULT_MIN_LEN, lim["min_len"], "--min-len"),
                            "mismatches": C.given(args.mismatches, repeats.DEFAULT_MISMATCHES, lim["mismatches"], "--mismatches")}}
    sa = a.sequence(0, None)
    one_file = b is a
    sb = sa if one_file else b.sequence(0, None)
    circular = a.circular and b.circular   # (a stretch may run through the origin when both are circles)
    res = repeats.pair_repeats(sa, sb, settings["repeats"]["min_length"]["value"], settings["repeats"]["mismatches"]["value"], circular=circular)
    identical = not one_file and repeats.is_self(sa, sb)   # (then pair_repeats compares them as one with itself, as the Compare view does)
    mixed = "One sequence is circular and the other linear: stretches through an origin are not looked for." if a.circular != b.circular else ""
    note = "the two sequences are identical: compared as one sequence with itself, as the window does (each pair of copies once, the whole-length match left out)" if identical else ""
    return answer(settings, caps=[res.capped, mixed], compared={"a": Path(args.file).name, "b": Path(args.other or args.file).name, "same_file": one_file, "identical_sequences": identical},
                  repeats=[{"kind": k, "start_in_a": i + 1, "end_in_a": i + n, "start_in_b": j + 1, "end_in_b": j + n, "length": n, "differences": d}
                           for k, i, j, n, d in res.repeats], note=note)


# ---- synthesis: will a synthesis company make this fragment quickly? (the Synthesis tab's local row) --------------------------------

def cmd_synthesis(args):
    import synthesis_salis
    doc = C.load(args.file)
    a, b = region_bounds(doc, args.region)
    seq = units.bases(doc, a, b)   # (a region through the origin is joined into one straight piece)
    result = synthesis_salis.evaluate(seq)
    settings = {"synthesis": {"model": {"value": "Synthesis Success Calculator (random forest, 9 features)", "source": "fixed"},
                              "region": {"value": args.region or "whole sequence", "source": "command line" if args.region else "default"}}}
    circle = "The file is a circular sequence, but the model reads it as a straight piece, as published." if doc.circular and not args.region else ""
    return answer(settings, caps=[circle], citation=synthesis_salis.CITATION, bases=len(seq), region=C.span_fields(doc, a + 1, b),   # (a region through the origin: end below start, crosses_origin)
                  predicted_quick_synthesis=result["outcome"], probability=result["probability"], features=result["features"],
                  # where each measure was counted, on the file (1-based; a stretch through the origin ends below its start)
                  places={name: [{"start": (a + x) % doc.length + 1, "end": end1(a + y, doc.length)} for x, y in spans] for name, spans in result["places"].items()})


# ---- search: the search bar's engine -----------------------------------------------------------------------------------------------

def cmd_search(args):
    import editor
    import search
    doc = C.load(args.file)
    # the search bar's defaults (search.Options), each flag turning one of them round
    opts = search.Options(both=not args.single_strand, iupac=not args.no_iupac, fuzzy=args.fuzzy or 0, translations=args.protein, details=args.details, enzymes=args.enzymes)
    ed = doc_editor(doc)
    cut = []
    if opts.primers:   # the primers of the database and of the file, where they bind under the user's rules: what an open window searches
        ed.primer_sites, totals = editor.document_primer_sites(doc, args.query.strip().lower())
        cut = [f"Primer {name} binds {k:,} places: only the first {editor.MAX_SITES} are searched, as in the window."
               for name, k in totals.items() if k > editor.MAX_SITES]
    hits, note = search.search_sequence(ed, args.query, opts)
    n = doc.length
    return answer({"search": {"both_strands": {"value": opts.both}, "iupac_codes": {"value": opts.iupac}, "fuzzy_mismatches": {"value": opts.fuzzy},
                              "protein_motif_in_translations": {"value": opts.translations}, "feature_details": {"value": opts.details},
                              "enzyme_names": {"value": opts.enzymes}, "primer_names": {"value": opts.primers}}},
                  caps=[note, *cut], query=args.query, hits=[{"kind": h.kind, "label": h.label, "start": h.start + 1, "end": end1(h.end, n), "strand": h.strand, "mismatches": h.mismatches,
                                                      **({"feature_index": h.feature} if h.feature is not None else {})} for h in hits])


# ---- align: where a query matches the plasmid (the Local Align window) ----------------------------------------------------------------

def query_bases(text):
    """The DNA of a QUERY argument: a file (GenBank or FASTA: its first record) when one is named, else the bases written there."""
    import local_align
    try:
        named = Path(text).is_file()
    except OSError:   # bases written out are too long to be a file name on macOS: they are not a file
        named = False
    try:   # (a file's sequence is checked as the window checks a pasted one: U to T, length limits)
        return local_align.checked_query(C.load(text).sequence(0, None) if named else text)
    except local_align.QueryError as e:
        raise UserError(str(e))


def cmd_align(args):
    import local_align
    doc = C.load(args.file)
    query = query_bases(args.query)
    import tool_settings
    with tool_settings_block(local_align.TOOL, {"time_limit": "--time-limit"}, args) as limit,             tool_settings_block(tool_settings.PERFORMANCE, {"cores": "--threads"}, args) as cores:
        hits, notes = local_align.find_hits(doc.sequence(0, None), query, doc.circular)
    n = doc.length
    top = doc.sequence(0, None)
    rows = [{"piece": i + 1, "query_start": h.qstart + 1, "query_end": h.qend, "aligned_bp": h.qend - h.qstart, "start": h.start + 1, "end": end1(h.end, n), "strand": h.strand, "identity": round(h.identity, 4),
             "score": h.score, "mismatches": len(h.mismatches), "insertions": len(h.insertions), "deletions": len(h.deletions),
             # (bases as on the plasmid's top strand; a piece across the origin has positions past n: wrapped)
             "mismatch_list": [{"position": p % n + 1, "plasmid_base": top[p % n], "query_base": q} for p, q in h.mismatches],
             "insertion_list": [{"after_plasmid_base": end1(p, n), "extra_bases_in_query": k} for p, k in h.insertions],
             "deletion_list": [{"start": a % n + 1, "end": end1(b, n)} for a, b in h.deletions],   # (plasmid bases the query lacks)
             "before": before} for i, (h, before) in enumerate(zip(hits, local_align.befores(hits, n, doc.circular)))]
    cap = local_align.cap_note(hits)
    if local_align.time_limit_note(notes):
        notes.append(f"To search every candidate place, run again with --time-limit 0 (or a larger value); the window's setting is {local_align.WHERE_TIME_LIMIT}.")
    return answer({"align": {"query_bp": {"value": len(query)}, "max_pieces": {"value": local_align.MAX_HITS}, **limit, **cores}}, caps=[cap, *notes],
                  summary=local_align.summarize(hits, n, doc.circular) or "No hit", pieces=rows)


# ---- msa: several sequences aligned (the Multiple alignment tab) --------------------------------------------------------------------

def new_path(path):
    """`path` as a Path, refused when it exists: nothing is overwritten."""
    if Path(path).exists():
        raise UserError(f"{path} already exists: choose a new file name (nothing is overwritten).")
    return Path(path)


def records_of(files):
    """[(label, file, Document)] for the files given: a file of several records gives all of them (label FILE#NAME), `FILE#NAME` gives that one."""
    out = []
    for f in files:
        path = f if Path(f).is_file() else f.rsplit("#", 1)[0]
        names = C.file_records(f) if Path(f).is_file() else None
        if names is None or len(names) == 1:
            out.append((f, path, C.load(f)))
        else:
            out += [(f"{f}#{n}", path, C.load(f"{f}#{n}")) for n in names]
    return out


def cmd_msa(args):
    import msa
    from multigb import distinct_name
    labels, paths, docs = zip(*records_of(args.files)) if args.files else ((), (), ())
    taken = set()   # (a name two files share is told apart by the file, as the window's Files… choice does)
    names = [distinct_name(d.name, Path(p).stem, taken) for p, d in zip(paths, docs)]
    out = new_path(args.out) if args.out else None
    aln = msa.align(names, [d.sequence(0, None) for d in docs], circular=[d.circular for d in docs])   # (raises UserError)
    if out:
        out.write_text(msa.to_fasta(aln.names, aln.rows), encoding="utf-8")
    block = lambda b: {"kind": b.kind, "start": b.start + 1, "end": b.end, "strand": b.strand, "identity": round(100 * b.identity, 1),
                       **({"reference_start": b.rstart + 1, "reference_end": b.rend} if b.rstart >= 0 else {})}
    return answer({"msa": {"aligner": {"value": f"built-in, anchored on the first sequence (up to {msa.MAX_BUILTIN} bp each)"}, "identity_against": {"value": names[0]}}},
                  caps=aln.notes, width=aln.width, consensus=aln.consensus(),
                  sequences=[{"name": nm, "file": str(f), "length": d.length, "circular": d.circular, "identity_to_first": round(aln.identity(i), 2),
                              "blocks": [block(b) for b in aln.blocks[i]], "aligned": row}
                             for i, (nm, f, d, row) in enumerate(zip(aln.names, labels, docs, aln.rows))], **({"file": str(out)} if out else {}))


# ---- split / merge: files of several records (a multi-FASTA, a GenBank file of several LOCUS records) ------------------------------------

def write_records(path, records, fasta, primers=None):
    """A new file `path` with [(name, Document)] as records: GenBank (features and topology kept, each with its `primers`) or FASTA
    (only the bases). Written as Import as New Chromosome adds them (multigb.append_records)."""
    import multigb
    Path(path).write_bytes(b"")
    multigb.append_records(path, records, fasta, primers)


def cmd_split(args):
    from reference import is_fasta_file
    names = C.file_records(args.file) if Path(args.file).is_file() else None
    if names is None:
        raise UserError(f"{args.file} holds one record (or is not found): nothing to split.")
    fasta = is_fasta_file(args.file)
    out = Path(args.out) if args.out else Path(args.file).with_name(Path(args.file).stem + "_split")
    if out.exists() and any(out.iterdir()):
        raise UserError(f"The output folder {out} already exists and is not empty: choose a new one with --out (nothing is overwritten).")
    out.mkdir(parents=True, exist_ok=True)
    taken, files, warnings = set(), [], []
    for name in names:
        doc = C.load(f"{args.file}#{name}")
        stem = fileio.file_stem(name, taken)
        if stem != name:
            warnings.append(f"record {name!r} was written as {stem}{'.fasta' if fasta else '.gb'} (a file name cannot hold some characters, or two records would share it)")
        write_records(out / (stem + (".fasta" if fasta else ".gb")), [(name, doc)], fasta)
        files.append({"record": name, "file": f"{stem}{'.fasta' if fasta else '.gb'}", "length": doc.length, "circular": doc.circular})
    result = answer({"split": {"format": {"value": "fasta" if fasta else "genbank"}}}, out=str(out), files=files)
    result["warnings"] += warnings
    return result


def cmd_merge(args):
    """Import as New Chromosome into a new file: the dialog's names (multigb.new_names, names_problem) and its writing, a .dna file's
    primers kept as primer_bind features (editor.file_primer_features)."""
    import multigb
    from editor import file_primer_features
    from sourcefiles import FASTA_EXT
    out = new_path(args.out)
    fasta = out.suffix.lower() in FASTA_EXT
    warnings = []
    sources, given = records_of(args.files), csv_list(args.names)
    if given and len(given) != len(sources):
        raise UserError(f"--names gives {len(given)} names for {len(sources)} sequences: one name each, in the order of the files.")
    wanted = given or [doc.name or Path(path).stem for _, path, doc in sources]   # (the dialog's first names: add_record.source_records)
    if given:
        names = [multigb.record_name(n) for n in given]   # (as the dialog tidies a name typed in)
        if problem := multigb.names_problem(names):
            raise UserError(f"--names: {problem}")
    else:
        names = multigb.new_names(wanted)
    records = list(zip(names, (d for _, _, d in sources), (lb for lb, _, _ in sources)))
    for (name, _, label), want in zip(records, wanted):
        if name != want:
            warnings.append(f"{label}: the record is called {name} in the merged file (a record name is one word, never another record's)")
    if len(records) < 2:
        raise UserError("merge needs two or more sequences: give several files (a file of several records counts for all of them).")
    primers = None if fasta else [file_primer_features(d) for _, d, _ in records]
    write_records(out, [(n, d) for n, d, _ in records], fasta, primers)
    if fasta:
        warnings.append("FASTA keeps only the bases: features and circular topology are not written (use a .gb file name to keep them).")
    result = answer({"merge": {"format": {"value": "fasta" if fasta else "genbank"}}}, file=str(out), bytes=out.stat().st_size,
                    records=[{"name": n, "source": lb, "length": d.length, "circular": d.circular} for n, d, lb in records])
    result["warnings"] += warnings
    return result


# ---- codon: recode a CDS for a codon usage table (the Recode window) --------------------------------------------------------------

def gc_range(args):
    import codon_tools as CT
    return None if args.no_gc else (CT.DEFAULT_GC[0] if args.gc_low is None else args.gc_low, CT.DEFAULT_GC[1] if args.gc_high is None else args.gc_high)


def codon_row(doc, row, args, usage, rules, out_dir):
    import codon_tools as CT
    from assembly import snapshot
    from editor import Editor
    rec = {"id": row["id"], "feature": row["feature"], "status": "error"}
    made = snapshot(doc, doc.name) if out_dir is not None else doc   # (the copy this row writes; read from it, so the feature's index is its own)
    try:
        f = cds_of(made, row["feature"])
        s = CT.feature_source(made, f, allow_exceptions=True)   # (a /transl_except codon is kept, as the window keeps it)
        if isinstance(s, str):
            raise UserError(s)
        code = CT.code_for_table(usage, s.table) if args.usage else s.table   # (the window's code box: the CDS's own, or a chosen table's)
        r = CT.recode_tries(s, usage, args.tries, args.seed, code, **rules)
    except UserError as e:   # (anything else is a bug of ours, recoding that changed the protein included: `cli` says so)
        rec["error"] = str(e)
        return rec
    rec.update(status="ok", **C.span_fields(doc, s.start + 1, s.end), strand=s.strand, genetic_code=code, codons=r.codons, codons_changed=r.changed, seed_used=r.seed, gc_before=round(r.gc_before, 1),
               gc_after=round(r.gc_after, 1), warnings=[f"Could not be met: {u}" for u in r.unmet], sequence=r.seq)
    if out_dir is not None:
        path = out_dir / f"{row['file_stem']}.gb"
        CT.apply_recode(Editor(made, path), s, r, code)   # (as the window's Apply: the bases and the CDS's /transl_table)
        made.write_genbank(str(path), None)
        rec["file"] = f"{row['file_stem']}.gb"
    return rec


def cmd_codon(args):
    import codon_tools as CT
    import codon_usage
    doc, rows = C.load(args.plasmid), C.read_table(args.targets, "feature")
    C.assign_files(rows)
    tables = codon_usage.all_tables()
    if args.usage and Path(args.usage).is_file():   # a table in a CSV file (the window's Import reads the same file)
        try:
            usage = codon_usage.read_csv(args.usage)
        except UserError as e:
            raise UserError(f"{args.usage}: {e}")   # (the file's name, which the reader does not know)
    else:
        usage = tables.get(args.usage) if args.usage else codon_usage.active()
    if args.usage and usage is None:
        raise UserError(f"No codon usage table called {args.usage!r}. Choices: {', '.join(tables) or 'none (import one in DNAtelier: Tools > Settings > Codon usage)'}.")
    if usage is None:
        raise UserError("No codon usage table is set: name one with --usage, or choose one in DNAtelier (Tools > Settings > Codon usage).")
    avoid = pick_enzymes(csv_list(args.avoid))
    rules = CT.recode_rules(args.method or CT.MATCHED, avoid, gc_range(args), args.window, args.max_run, not args.no_rbs)
    low, high = CT.LIMITS["tries"]
    if not low <= args.tries <= high:
        raise UserError(f"--tries is between {low} and {high}.")
    out_dir = C.make_out_dir(args, args.plasmid, "_codon")
    lim, g = CT.LIMITS, CT.DEFAULT_GC
    settings = C.effective_settings({"codon": {
        "usage_table": {"value": usage.name, "source": "command line" if args.usage else codon_usage.active_source()}, "method": C.given(args.method, CT.MATCHED),
        "avoid_sites": {"value": [e.name for e in avoid]},
        **({"gc_limits": {"value": "none", "source": "command line: --no-gc"}} if args.no_gc else
           {"gc_low": C.given(args.gc_low, g[0], lim["gc"], "--gc-low"), "gc_high": C.given(args.gc_high, g[1], lim["gc"], "--gc-high"),
            "gc_window": C.given(args.window, CT.GC_WINDOW, lim["window"], "--window")}), "max_run": C.given(args.max_run, CT.MAX_RUN, lim["max_run"], "--max-run"),
        "no_internal_rbs": {"value": not args.no_rbs}, "seed": {"value": args.seed, "source": "command line" if args.seed != 1 else "default (the window's first preview)"},
        "tries": {"value": args.tries, "source": "command line" if args.tries != 1 else "default (one seed, as the window's first preview)"}}})
    settings["codon_usage_table"] = {"value": usage.name, "source": "command line" if args.usage else codon_usage.active_source()}   # (the table used, not the saved one)
    records = C.run_rows(rows, lambda row: codon_row(doc, row, args, usage, rules, out_dir), "feature")
    return C.finish(out_dir, settings, records, ["id", "feature", "file", "codons", "codons_changed", "gc_before", "gc_after", "warnings"],
                    lambda r: [[r["id"], r["feature"], r.get("file", ""), r["codons"], r["codons_changed"], r["gc_before"], r["gc_after"], " | ".join(r["warnings"])]],
                    lambda r: bool(r.get("warnings")))


# ---- export: the other file formats (Export menu) ---------------------------------------------------------------------------------

EXPORTS = ("genbank", "fasta", "gff3", "bed", "tbl", "proteins")   # exports.FORMATS (not imported here: exports loads Qt, 0.3 s on every command)


def cmd_export(args):
    """The Export menu's writer (exports.write) on an Editor of the file, as the window has: a .dna file's primers are kept in
    GenBank; also how a Benchling, APE or EMBL file becomes a plain GenBank file."""
    import exports
    from editor import Editor
    doc = C.load(args.file)
    out = new_path(args.out)
    ed = Editor(doc, args.file)
    exports.write(ed, args.format, out)
    left = exports.left_out(ed, exports.TEXT_FORMATS.get(args.format))
    warnings = {"warnings": ["Not in the file: " + text for text in left]} if left else {}
    return answer({"export": {"format": {"value": args.format}}}, file=str(out), bytes=out.stat().st_size, features=len(ed.features), **warnings)


# ---- order: a primer table as a supplier's order file (Primers > Export order) --------------------------------------------------------

def cmd_order(args):
    import primer_db
    rows = C.read_table(args.primers, "sequence")
    fmt = {"idt": primer_db.ORDER_FORMATS[0], "plain": primer_db.ORDER_FORMATS[1]}[args.format]
    args.scale, args.purification = args.scale or primer_db.SCALES[0], args.purification or primer_db.PURIFICATIONS[0]   # (the window's combos start there)
    primers = [{"name": r["id"], "sequence": r["sequence"]} for r in rows]
    why = dict(primer_db.order_problems(primer_db.order_rows(primers)))   # (the rules export_order applies)
    problems = [f"line {r['_line']} ({r['id']}): " + w for i, r in enumerate(rows) if (w := r.get("_error") or why.get(i))]
    if problems:
        raise UserError("nothing was written, the table has problems: " + "; ".join(problems))
    if args.scale not in primer_db.SCALES or args.purification not in primer_db.PURIFICATIONS:
        raise UserError(f"--scale is one of {', '.join(primer_db.SCALES)}; --purification one of {', '.join(primer_db.PURIFICATIONS)}.")
    for path in primer_db.order_paths(args.out, len(primers), fmt):   # (over 96 primers: one file per plate, none may exist)
        new_path(path)
    written = primer_db.export_order(primers, args.out, fmt, args.scale, args.purification)
    return answer({"order": {"format": {"value": fmt}, "scale": {"value": args.scale}, "purification": {"value": args.purification}}}, primers=len(rows), files=[str(w) for w in written])


# ---- variants: where sequencing reads (a BAM) differ from the plasmid (the Alignment view's variants track) -----------------------------------------

VARIANT_FLAGS = {"min_depth": "--min-depth", "variant_pct": "--variant-pct", "consensus_pct": "--consensus-pct", "min_baseq": "--min-baseq", "min_mapq": "--min-mapq"}


def cmd_variants(args):
    import alignments
    import track_check
    import variants as V
    from dnatelier_core import Bam
    doc = C.load(args.file)
    if not Path(args.reads).is_file():
        raise UserError(f"File not found: {args.reads}")
    try:
        bam = Bam(str(args.reads))
    except Exception as e:   # (the core raises OSError with its own words)
        raise UserError(f"Cannot read {args.reads} as a BAM file: {e}")
    lengths = dict(bam.sequences())
    if not lengths:
        raise UserError(f"{args.reads} has no sequence in its header.")
    seqid = args.seqid
    ed = doc_editor(doc)
    if seqid is None:
        seqid = track_check.pick_contig(list(lengths), ed)   # (as the window picks it)
        if seqid is None:
            raise UserError(f"{args.reads} holds reads for several sequences ({', '.join(lengths)}): name the one that is this plasmid with --seqid.")
    elif seqid not in lengths:
        raise UserError(f"{args.reads} has no sequence called {seqid!r} (it has: {', '.join(lengths)}).")
    warnings = track_check.mismatches(ed, None, seqid, lengths[seqid], args.reads)
    with tool_settings_block(alignments.TOOL, VARIANT_FLAGS, args) as settings:
        try:
            found = alignments.scan_variants(bam, seqid, doc.sequence(0, None), alignments.scan_settings(), doc.circular)
        except OSError as e:
            raise UserError(f"Cannot read the reads of {args.reads}: {e}")
    out = answer({"variants": settings}, reads=str(args.reads), sequence=seqid, reference_length=lengths[seqid], variants=[
        {"position": v.pos + 1, "kind": v.kind, "reference": v.ref, "alternative": v.alt, "reads": v.count, "depth": v.depth, "fraction": round(v.count / max(1, v.depth), 3),
         "level": v.level, "change": V.change_text(v), "can_apply": V.can_apply(v)} for v in found])
    out["warnings"] += warnings
    if args.apply:
        chosen = V.consensus_changes(found)
        target = new_path(args.apply)
        V.apply_to_document(doc, chosen)   # (the document was read for this command alone)
        doc.write_genbank(str(target), None)
        out["applied"] = {"file": str(target), "changes": len(chosen),
                          "note": "only the consensus changes (most reads disagree with the plasmid) that can be written in; after an insertion or deletion the coordinates move: map the reads again to check" if any(v.kind != "snp" for v in chosen) else "substitutions only: the coordinates did not move"}
    return out


# ---- annotate (Detect Features) and checkup (Plasmid Checkup): the tools that read their thresholds from Settings --------------------

def doc_editor(doc):
    """What the modules that take an editor (annotation, checkup, search, exports) read of one, for a document with no window: no selection,
    tracks or primer sites. A module that reads one more attribute needs it here (tests/14_agent_cli/test_agent_cli.py runs every command)."""
    from editor import annotations
    return SimpleNamespace(doc=doc, length=doc.length, circular=doc.circular, features=annotations(doc.features()), groups={}, fasta_record=None, tracks=[], primer_sites=[], start=0, end=0)


@contextmanager
def tool_settings_block(tool, flags, args):
    """{key: {value, source, min, max}} for the settings of `tool` that have a command-line flag (`flags`: key -> flag; the value is `args.<key>`). A value
    given on the command line is used for the length of the block only (tool_settings.override: it is never saved); otherwise the user's saved value."""
    import tool_settings
    saved = tool_settings.store()
    out = {}
    for p in tool_settings.TOOLS[tool]:
        if p.key not in flags:
            continue
        given = getattr(args, p.key)
        source = "saved in DNAtelier (Settings)" if saved.contains(f"{tool}/{p.key}") else "default"
        if p.minimum is None:   # a switch (True/False)
            out[p.key] = {"value": tool_settings.value(tool, p.key) if given is None else given, "source": "command line" if given is not None else source}
        else:
            out[p.key] = C.given(given, tool_settings.value(tool, p.key), (p.minimum, p.maximum), flags[p.key])
            if given is None:
                out[p.key]["source"] = source
    with tool_settings.override({(tool, k): v["value"] for k, v in out.items()}):
        yield out


ANNOTATE_FLAGS = {"min_dna": "--min-dna", "min_protein": "--min-protein", "min_length": "--min-length", "use_plannotate": "--no-plannotate"}


def hit_fields(h, n):
    """One hit of the Detect Features list as the command line prints it. `found_by`: DNAtelier, pLannotate or both (then `plannotate` is its own hit)."""
    out = {"name": h.name, "kind": h.kind, "start": h.start + 1, "end": end1(h.end, n), "strand": h.strand, "identity": round(h.identity, 4), "protein_match": bool(h.protein),
           "already_annotated": h.known, "annotated_other_way": h.reversed is not None, "replaces": h.update.label if h.update is not None else None,
           "found_by": h.origin, "source": h.source, "strength": h.measured}
    if h.also:
        out["plannotate"] = {"name": h.also.name, "database": h.also.database, "identity": round(h.also.identity, 4)}
    return out


def cmd_annotate(args):
    import annotation
    import plannotate_tool
    doc = C.load(args.file)
    ed = doc_editor(doc)
    args.use_plannotate = False if args.no_plannotate else None   # (a switch left alone keeps the saved value)
    with tool_settings_block(annotation.TOOL, ANNOTATE_FLAGS, args) as settings:
        hits, plannotate = annotation.detect_all(ed, set(csv_list(args.kinds)) or None)
    n = doc.length
    out = answer({"detect_features": settings}, parts_in_library=len(annotation.load_parts()), plannotate=plannotate.name, hits=[hit_fields(h, n) for h in hits])
    if plannotate.name == "ran":
        out["plannotate_citation"] = f"{plannotate_tool.CITATION} doi:{plannotate_tool.DOI}"   # the user who publishes a result cites it
    if plannotate.text:
        out["warnings"].append(f"pLannotate was not used: {plannotate.text}" + (" Install it with: DNAtelier-cli wsltools install --only plannotate" if plannotate.name == "missing" else ""))
    if args.add:
        target = new_path(args.add)
        added, turned, updated = annotation.apply_hits(doc, annotation.default_choice(hits))   # (what the window ticks, written as its Apply writes it)
        doc.write_genbank(str(target), None)
        out["added"] = {"file": str(target), "features": added, "turned_round": turned, "updated": updated, "skipped_already_annotated": len(hits) - added - turned - updated}
    return out


CHECKUP_FLAGS = {"min_promoter": "--min-promoter", "min_stem": "--min-stem", "rbs_reach": "--rbs-reach", "use_plannotate": "--no-plannotate"}


def phases_json(res, n):
    """What phases 1 and 2 of the checkup proposed and which of the proposals the defaults kept (`applied`): phase 1's rows are those of `annotate`."""
    one, two = res.phases
    ticked = lambda phase, row: any(row is x for x in phase.ticked)   # noqa: E731
    return [{"phase": 1, "name": one.name, "plannotate": one.plannotate.name,
             "proposals": [{**hit_fields(h, n), "applied": ticked(one, h)} for h in one.rows]},
            {"phase": 2, "name": two.name, "note": two.note,
             "proposals": [{"kind": e.kind, "label": e.label, "detail": e.detail, "start": e.start + 1, "end": end1(e.end, n), "strand": e.strand,
                            "applied": ticked(two, e)} for e in two.rows]}]


def cmd_checkup(args):
    import checkup
    doc = C.load(args.file)
    args.predict, args.library = (False if args.no_predict else None), (False if args.no_library else None)   # (a switch left alone keeps the saved value)
    args.use_plannotate = False if args.no_plannotate else None
    with tool_settings_block(checkup.TOOL, {**CHECKUP_FLAGS, "predict": "--no-predict", "library": "--no-library"}, args) as settings:
        res = checkup.run(doc_editor(doc))
    from mutation import arc
    n = doc.length
    span = lambda el: {"start": el.start + 1, "end": end1(el.end, n), "strand": el.strand}
    cds = []
    unit_no = {id(u): i for i, u in enumerate(res.units)}

    def host(r):   # (every host entry has the same keys, null where there is no unit; `unit` is the place of its unit in `units`, where its inducer / polymerase `notes` are, said once)
        return {"verdict": r.verdict, "unit": unit_no.get(id(r.unit)),
                "promoter": r.unit.promoter.label if r.unit else None, "terminator": r.unit.terminator.label if r.unit and r.unit.terminator else None,
                "ending": r.unit.ending if r.unit else None, "ending_detail": r.unit.ending_detail if r.unit else None,
                "rbs": r.rbs.label if r.rbs else None, "reasons": r.reasons}

    for c in res.cds:
        f = c.feature
        cds.append({"cds": f.label, **C.span_fields(doc, *arc(f, n, doc.circular)), "strand": f.strand, "verdict": c.verdict, "best_host": c.host, "reasons": c.reasons,
                    "hosts": {h: host(r) for h, r in c.hosts.items()}})
    units = []   # (the transcription units the window draws as a tree: the same objects)
    for u in res.units:
        s, e = checkup.unit_extent(u, n)
        units.append({"promoter": u.promoter.label, "start": s + 1, "end": end1(e, n), "strand": u.strand, "terminator": u.terminator.label if u.terminator else None,
                      "ending": u.ending, "ending_detail": u.ending_detail, "tss_exact": u.tss_exact, "host": u.host, "eukaryotic": u.eukaryotic, "pol3": u.pol3, "notes": u.notes, "cds": u.cds})
    return answer({"checkup": settings}, note=res.note, hosts=list(res.hosts), cds=cds, units=units, checks=[{"severity": c.severity, "text": c.text, **({"start": c.where[0] % n + 1, "end": end1(c.where[1], n)} if c.where else {})} for c in res.checks],
                  phases=phases_json(res, n),
                  elements=[{"kind": e.kind, "label": e.label, "origin": e.origin, "detail": e.detail, **span(e)} for e in res.elements],
                  origins=[{"label": o.element.label, **span(o.element), "name": o.name, "host": o.host, "copies_per_cell": o.copies, "incompatibility_group": o.group, "note": o.note} for o in res.origins], origin_notes=list(res.origin_notes))


# ---- gibson: Gibson / HiFi assembly of fragments (the Assembly panel's Gibson method) -------------------------------------------------

def cmd_gibson(args):
    import csv
    import assembly as A
    import recombineering as R
    from assembly import Frag, snapshot
    rows = C.read_table(args.fragments, "source", optional=("region", "orientation"))
    bad = [r["_error"] for r in rows if "_error" in r]
    if bad:   # (unlike the batch commands, an assembly needs every fragment: one bad row stops it)
        raise UserError("the fragments cannot be assembled with a row missing: " + " ".join(bad))
    names = [r["id"] for r in rows]
    if len(set(names)) != len(names):
        raise UserError(f"The ids must be different (they name the fragments and their primers): {', '.join(sorted({n for n in names if names.count(n) > 1}))}.")
    if len(rows) < 2:
        raise UserError("An assembly needs at least two fragments.")
    if not re.fullmatch(r"[A-Za-z0-9._-]+", args.name):
        raise UserError(f"--name {args.name!r} is not usable as a file name: letters, digits, . _ - only.")
    folder = Path(args.fragments).resolve().parent
    docs, frags = {}, []
    for r in rows:
        path = Path(r["source"])
        path = str(path if path.is_absolute() else folder / path)
        if path not in docs:
            docs[path] = C.load(path)
        src = docs[path]
        first, last = (1, src.length) if not r.get("region") else C.target_range(src, r["region"])
        orientation = (r.get("orientation") or "forward").lower()
        if orientation not in ("forward", "reverse"):
            raise UserError(f"Row {r['id']!r}: orientation must be forward or reverse, not {orientation!r}.")
        frag = Frag(r["id"], snapshot(src, src.name), first - 1, last, source=Path(path).name)
        if orientation == "reverse":
            frag.flip()
        frags.append(frag)
    lim, dflt = A.GIBSON_LIMITS, A.GIBSON_DEFAULTS
    settings = C.effective_settings({"gibson": {
        "circular": {"value": not args.linear, "source": "command line" if args.linear else "default"},
        "min_overlap": C.given(args.min_overlap, dflt["min_overlap"], lim["min_overlap"], "--min-overlap"), "max_overlap": C.given(args.max_overlap, dflt["max_overlap"], lim["max_overlap"], "--max-overlap"),
        "overlap_tm": C.given(args.overlap_tm, dflt["overlap_tm"], lim["overlap_tm"], "--overlap-tm"), "annealing_tm": C.given(args.tm, R.DEFAULT_TM, R.LIMITS["annealing_tm"], "--tm")}})
    g = {k: v["value"] for k, v in settings["gibson"].items()}
    if g["min_overlap"] > g["max_overlap"]:
        raise UserError("--min-overlap is above --max-overlap.")
    out_dir = C.make_out_dir(args, args.fragments, "_gibson")
    circular = g["circular"]
    A.auto_primers(frags, 0, circular, min_ov=g["min_overlap"], max_ov=g["max_overlap"], min_tm=g["overlap_tm"], tm=g["annealing_tm"])
    d = A.analyse(frags, 0, circular, min_ov=g["min_overlap"], min_tm=g["overlap_tm"], tm=g["annealing_tm"])   # (raises UserError)
    product = A.simulate(frags, d)
    # d.rows is the oligo list the panel's report shows (assembly.frag_rows: each fragment's forward, then reverse primer), Tm and all
    owners = [(f.name, role) for f in frags for role, p in (("forward", f.fwd), ("reverse", f.rev)) if p]
    primers = [{"fragment": name, **rec, "tail_nt": len(rec["sequence"]) - rec["annealing_length"], "role": role}
               for (name, role), rec in zip(owners, C.primer_records(d.rows), strict=True)]
    levels = [lv for _, lv, _ in d.checks]
    verdict = "bad" if not d.ok else "warn" if "warn" in levels else "ok"   # (d.ok: every junction fits and no check is red, as the panel decides)
    result = {"settings": settings, "warnings": C.setting_warnings(settings), "verdict": verdict,
              "fragments": [{"id": f.name, "source": f.source, "start": f.start + 1, "end": f.end, "orientation": "reverse" if f.flipped else "forward", "length": f.core.length} for f in frags],
              "junctions": [{"text": t, "level": lv} for t, lv in zip(d.junctions, d.jlevels)], "checks": [{"check": c, "level": lv, "text": t} for c, lv, t in d.checks],
              "primers": primers, "product": {"length": product.length, "circular": product.circular}}
    if out_dir is not None:
        A.snapshot(product, args.name).write_genbank(str(out_dir / f"{args.name}.gb"), None)
        result["product"]["file"] = f"{args.name}.gb"
        with open(out_dir / "primers.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["fragment", "role", "name", "sequence", "annealing_length", "tail_nt", "annealing_tm"])
            w.writerows([p["fragment"], p["role"], p["name"], p["sequence"], p["annealing_length"], p["tail_nt"], C.tm_of(p)] for p in primers)
        (out_dir / "report.json").write_text(json.dumps(result, indent=1), encoding="utf-8")
        result["out"] = str(out_dir)
    for w in result["warnings"]:
        print(f"WARNING: {w}", file=sys.stderr)
    return result


# ---- ncbi: search and fetch records (Import from NCBI) -------------------------------------------------------------------------------

def cmd_ncbi(args):
    import ncbi
    import shutil
    db = args.db
    if args.action == "get" and not args.out:
        raise UserError("`ncbi get` needs --out NEW_FILE.")
    if args.limit is not None and args.limit < 1:
        raise UserError("--limit must be at least 1.")
    out = new_path(args.out) if args.action == "get" else None   # (before the network is used)
    key, problem = ncbi.usable_key()   # (the window's rule: a bad key is never sent)
    warnings = [f"The API key saved in DNAtelier is not used: {problem}"] if problem else []
    settings = {"ncbi": {"database": {"value": args.db, "source": "command line" if args.db != "nuccore" else "default"},
                         "api_key": {"value": "set" if key else "none", "source": "saved in DNAtelier (Import from NCBI)" if key else "default: 3 requests a second"},
                         "sends": {"value": f"only {args.query!r} to eutils.ncbi.nlm.nih.gov"}}}
    try:
        found = ncbi.search(db, args.query, key, ncbi.MAX_RESULTS if args.limit is None else args.limit)
        records = [{"accession": r.accession, "title": r.title, "length": r.length, "organism": r.organism, "updated": r.updated, "topology": r.topology, "source": r.source}
                   for r in found]
        if args.action == "search":
            return answer(settings, caps=[ncbi.more_note(found, ncbi.MAX_RESULTS if args.limit is None else args.limit), *warnings], records=records)
        q = args.query.strip().lower()
        wanted = [r for r in found if r.accession.lower() == q or ("." not in q and r.accession.lower().split(".")[0] == q)]
        if not wanted:
            raise UserError(f"{args.query!r} is not the accession of a {args.db} record (`ncbi search` lists what matches).")
        record = wanted[0]
        if ncbi.needs_consent(record) and not args.allow_large:
            raise UserError(f"{record.accession} has {record.length:,} bases: a download of that size takes minutes; add --allow-large if the user wants it.")
        path, cached = ncbi.get(record, key)
        shutil.copyfile(path, out)
    except ncbi.NcbiError as e:
        raise UserError(str(e))
    return answer(settings, caps=warnings, record=records[found.index(record)], file=str(out), bytes=out.stat().st_size, from_cache=cached)


# ---- structure and match: the 3D structure window and Match to UniProt of the Protein view ----------------------------------------------

STRUCTURE_SOURCES = {"auto": "Auto", "pdb": "PDB", "alphafold": "AlphaFold DB", "esmfold": "ESMFold"}   # (the window's names; its Linked entries and Local command are not offered)


def cds_of(doc, name):
    """The CDS called `name` (a label, or #INDEX), selected as `feature` selects."""
    from mutation import find_feature
    f = find_feature(doc, name)
    if f.kind != "CDS":
        raise UserError(f"{name!r} is a {f.kind}, not a CDS.")
    return f


def cds_chain(doc, name):
    """(the CDS called `name`, its protein up to the first stop as the Protein view reads it, the translation's warning or None)."""
    f = cds_of(doc, name)
    plain = C.protein(doc, f)
    if "sequence" not in plain:
        raise UserError(f"{name!r}: {plain['note']}.")
    return f, plain["sequence"].split("*")[0], plain.get("warning")


def cmd_structure(args):
    """A structure for one CDS as the 3D structure window gets it (structure.get: cache, AlphaFold DB, PDB, ESMFold), its PDB file written to a
    folder, and the fields the window's info panel shows."""
    import structure
    doc = C.load(args.file)
    f, chain, warning = cds_chain(doc, args.cds)
    source = STRUCTURE_SOURCES[args.source]
    if args.pdb and source != "Auto":
        raise UserError("--pdb names the entry to fetch: do not combine it with --source.")
    accession, where = structure.accession_for(f.qualifiers, args.accession)
    target = new_path(Path(args.out) / (fileio.file_stem(f.label or "CDS", default="protein") + ".pdb"))   # (before the network is used)
    warnings = [warning]
    if args.accession and source not in ("Auto", "AlphaFold DB"):
        warnings.append(f"--accession is used by the auto and alphafold sources only: {args.source} ignores it.")
    try:
        found = structure.for_code(chain, args.pdb) if args.pdb else structure.get(chain, source, accession)
    except structure.StructureError as e:
        raise UserError(" ".join(str(e).split()))   # (one line: Auto lists what each source said)
    Path(args.out).mkdir(parents=True, exist_ok=True)
    target.write_text(found.pdb)   # (as the window's Save PDB)
    sends = "only the PDB code, to RCSB PDB (data.rcsb.org, files.rcsb.org): the sequence stays here" if args.pdb else structure.NOTICE[source]
    settings = {"structure": {"source": {"value": "PDB code " + args.pdb.upper() if args.pdb else source, "source": "default" if args.source == "auto" and not args.pdb else "command line"},
                              "accession": {"value": accession or None, "source": where},
                              "esmfold_max_amino_acids": {"value": structure.ESM_MAX}, "sends": {"value": sends}}}
    return answer(settings, caps=warnings, cds=f.label, index=f.index, amino_acids=len(chain), source=found.source, detail=found.detail, from_cache=found.cached,
                  **({"mean_plddt": round(structure.mean_bfactor(found.pdb) or 0, 1)} if found.plddt else {}), info=found.info, file=str(target), bytes=target.stat().st_size)


def entry_fields(e):
    """One UniProtKB entry as the command prints it."""
    return {"accession": e.accession, "reviewed": e.reviewed, "name": e.name, "organism": e.organism, "gene": e.gene, "length": e.length,
            "entry_name": e.entry_name, "db_xref": e.xref, "url": e.url}


def cmd_match(args):
    """The UniProt entry with exactly the protein of a CDS (or of every CDS), by checksum as Match to UniProt does it (uniprot_match). Read-only
    unless --write: then a new file with the matched accessions added as db_xref."""
    import structure
    import uniprot_match as U
    if bool(args.cds) == bool(args.all):
        raise UserError("name the CDS to match with --cds NAME (a label or #INDEX), or every CDS of the file with --all.")
    if args.pick and not args.cds:
        raise UserError("--pick ACCESSION chooses among the entries of one CDS: give --cds too.")
    if args.similar:
        return cmd_similar(args)
    doc = C.load(args.file)
    target = new_path(args.write) if args.write else None   # (before the network is used)
    features = [cds_of(doc, args.cds)] if args.cds else [f for f in doc_editor(doc).features if f.kind == "CDS"]   # (the window's "Every CDS of the File")
    if not features:
        raise UserError(f"{args.file} has no CDS.")
    items, organism = U.targets(doc, features), U.source_organism(doc)
    try:
        matches = U.run(items, organism)
    except structure.StructureError as e:
        raise UserError(f"UniProt could not be searched: {e} Nothing was stored.")
    warnings = []
    if args.pick:
        m = matches[0]
        chosen = [e for e in m.entries if e.accession == args.pick.strip().upper()]
        if m.status == "choose" and not chosen:
            raise UserError(f"{args.pick} is not one of the {len(m.entries)} identical entries: {', '.join(e.accession for e in U.ordered(m.entries, organism))}.")
        if m.status == "choose":
            m.status, m.entry = "matched", chosen[0]
        else:
            warnings.append(f"--pick ignored: there was nothing to choose ({m.describe()}).")
    records = []
    for t, m in zip(items, matches):
        rec = {"cds": t.feature.label, "index": t.feature.index, "status": {"none": "no_exact_match", "linked": "skipped"}.get(m.status, m.status)}
        if m.status == "matched":
            rec.update(entry_fields(m.entry))
        elif m.status == "choose":
            rec["candidates"] = [entry_fields(e) for e in U.ordered(m.entries, organism)]
            warnings.append(f"{t.feature.label or 'CDS'}: {len(m.entries)} identical entries, none stored. Choose one with --cds #{t.feature.index} --pick ACCESSION "
                            f"(the candidates are listed).")
        else:
            rec["reason"] = m.describe()
        records.append(rec)
    settings = {"match": {"sends": {"value": "only the MD5 checksum of each protein (32 letters and digits, not the sequence itself) to UniProt (rest.uniprot.org)"},
                          "organism": {"value": organism or None, "source": "the file's source feature (breaks a tie between reviewed entries)"}}}
    out = answer(settings, caps=warnings, summary=U.summary(matches), cds=records)
    edits = U.changes(zip(items, matches))
    if target is not None:
        if edits:
            doc.edit_features(edits)   # (the document was read for this command alone)
            doc.write_genbank(str(target), None)
            out["written"] = {"file": str(target), "stored": len(edits)}
        else:
            out["warnings"].append("Nothing was matched, so no file was written.")
    return out


def blast_fields(h):
    """One BLAST hit as the command prints it."""
    return {"accession": h.accession, "name": h.name, "organism": h.organism, "identity_percent": round(h.identity, 1), "coverage_percent": round(h.coverage, 1),
            "evalue": h.evalue, "bit_score": h.bits, "length": h.length, "inference": h.inference, "url": h.url}


def cmd_similar(args):
    """`match --similar`: the best Swiss-Prot proteins that resemble the protein of one CDS, as the Protein view's Find Similar Proteins… lists them (blast:
    BLAST at EMBL-EBI, the protein sequence and a contact email address are sent). Read-only unless --write (with --pick): then a new file with the pick as an /inference note."""
    import blast
    import structure
    import uniprot_match as U
    if args.all:
        raise UserError("--similar searches one CDS: give --cds NAME (a label or #INDEX), not --all.")
    if args.write and not args.pick:
        raise UserError("--write stores one similar protein: say which with --pick ACCESSION (without --write the hits are only listed).")
    doc = C.load(args.file)
    target = new_path(args.write) if args.write else None   # (before the network is used)
    f = cds_of(doc, args.cds)
    protein, reason = U.query(doc, f)
    if reason:
        raise UserError(f"{args.cds!r} cannot be searched: {reason}.")
    email = (args.email or blast.contact()).strip()
    if problem := blast.email_problem(email):
        raise UserError(f"{problem} Give it with --email ADDRESS (not saved) or save it in Settings > Protein.")
    try:
        hits = blast.search(protein, email)
    except structure.StructureError as e:
        raise UserError(f"The BLAST service could not be searched: {e} Nothing was stored.")
    chosen = [h for h in hits if h.accession == (args.pick or "").strip().upper()]
    if args.pick and not chosen:
        raise UserError(f"{args.pick} is not one of the {len(hits)} hits: {', '.join(h.accession for h in hits) or 'BLAST found none'}.")
    best = hits[0] if hits else None
    summary = (f"{len(hits)} similar Swiss-Prot proteins, the best {best.accession} ({best.name}): {best.identity:.0f} % identity over {best.coverage:.0f} % of the protein"
               if best else "no similar protein in Swiss-Prot")
    settings = {"match": {"sends": {"value": blast.SENDS},
                          "similar": {"value": {"program": blast.PROGRAM, "database": blast.DATABASE, "evalue_limit": float(blast.EXPECT), "hits": blast.SHOWN}, "source": "DNAtelier"}}}
    out = answer(settings, caps=[] if hits else ["BLAST found no protein in Swiss-Prot similar to this one."], summary=summary, cds=f.label, index=f.index,
                 amino_acids=len(protein), similar=[blast_fields(h) for h in hits])
    if target is not None:
        doc.edit_features(blast.change(f, chosen[0]))   # (the document was read for this command alone)
        doc.write_genbank(str(target), None)
        out["written"] = {"file": str(target), "stored": 1, "inference": chosen[0].inference}
    return out


DOMAINS_FLAGS = {"uniprot": "--no-uniprot", "pfam": "--no-pfam"}


def cmd_domains(args):
    """The UniProt and Pfam domains of a CDS's protein as the Protein view's Domains… button gets them (domains.find; a CDS with no accession is
    matched to UniProt by checksum first, as Match to UniProt does), placed on the CDS's codons; those already in the file as features are left out.
    Read-only unless --write: then a new file with the domains as features (and the matched accession, as the window stores it)."""
    import domains as DM
    import structure
    import uniprot_match as U
    doc = C.load(args.file)
    f, chain, warning = cds_chain(doc, args.cds)
    target = new_path(args.write) if args.write else None   # (before the network is used)
    try:
        given = DM.valid_accession(args.accession) if args.accession else ""
    except structure.StructureError as e:
        raise UserError(str(e))
    args.uniprot, args.pfam = (False if args.no_uniprot else None), (False if args.no_pfam else None)
    warnings, matched = [warning], []
    accession, where = structure.accession_for(f.qualifiers, given)
    with tool_settings_block(DM.TOOL, DOMAINS_FLAGS, args) as settings:
        sources = DM.enabled()
        if not sources:
            raise UserError("both sources of domains are switched off (Settings > Protein, or --no-uniprot and --no-pfam): nothing to fetch.")
        if not accession:   # the window's first step: the exact match, which sends only the checksum
            (item,) = U.targets(doc, [f])
            try:
                (match,) = U.run([item], U.source_organism(doc))
            except structure.StructureError as e:
                raise UserError(f"UniProt could not be searched: {e} Nothing was fetched.")
            if match.status == "matched":
                accession, where, matched = match.entry.accession, "exact match by checksum", [(item, match)]
            else:
                warnings.append(f"{f.label or 'The CDS'} has no UniProt accession and the exact match found none ({match.describe()}): no domains. Give the entry with "
                                "--accession (for a list of identical entries, `match` lists them).")
        found = None
        if accession:
            try:
                found = DM.find(chain, accession, sources)
            except structure.StructureError as e:
                raise UserError(f"The domains could not be fetched: {e} Nothing was written.")
            warnings += found.warnings
    out_settings = {"domains": {**settings, "accession": {"value": accession or None, "source": where},
                                "sends": {"value": DM.sends_text(accession, sources, matched)},
                                "cache_days": {"value": DM.CACHE_DAYS}}}
    places = DM.places_of(doc, f)
    in_file = DM.written_on(doc_editor(doc).features, f, places, doc.length, f.label)
    fresh = DM.new_domains(found.domains if found else [], in_file)
    shown = DM.bars(fresh, places, f.strand, doc.length)
    if found and (nothing := DM.nothing_new(found, fresh, sources)):
        warnings.append(nothing)
    rows = [{**r, "lane": b.lane + 1, "location": units.location_text(b.runs, b.strand, doc.length)} for r, b in zip(DM.rows([b.domain for b in shown]), shown)]
    out = answer(out_settings, caps=warnings, cds=f.label, index=f.index, amino_acids=len(chain), accession=accession or None,
                 **({"entry": found.entry, "identity": round(found.identity, 4), "from_cache": found.cached} if found else {}),
                 in_file=DM.rows(in_file), domains=rows)
    if target is not None:
        if shown or matched:
            if matched:
                doc.edit_features(U.changes(matched))
            if shown:
                doc.add_features(DM.features_of(shown, f.label, doc.length))
            doc.write_genbank(str(target), None)
            out["written"] = {"file": str(target), "features": len(shown), "accession_stored": bool(matched)}
        else:
            out["warnings"].append("There was nothing to write, so no file was written.")
    return out


def cmd_hub(args):
    """A UCSC track hub (a URL, a hub.txt or a folder holding one): `list` its tracks (in the hub's groups, with labels, types and
    whether the hub hides them at first), `get` copies the files of the tracks DNAtelier reads into a new folder. The same reading
    and copying as Import > Track Hub; the window then loads them."""
    import track_hub
    out = None
    if args.action == "get":
        if not args.out:
            raise UserError("`hub get` needs --out NEW_FOLDER.")
        out = Path(args.out)
        if out.exists() and any(out.iterdir()):
            raise UserError(f"The output folder {out} already exists and is not empty: choose a new one with --out (nothing is overwritten).")
    hub = track_hub.open_hub(args.source)
    genome = args.genome or track_hub.pick_genome(hub, [])
    if genome is None:
        raise UserError(f"the hub has several genomes ({', '.join(hub.genomes)}): name one with --genome")
    tracks = track_hub.hub_tracks(hub, genome)
    remote = track_hub.is_url(hub.source)
    settings = {"hub": {"source": {"value": hub.source}, "genome": {"value": genome, "source": "command line" if args.genome else "the hub's only genome"},
                         "sends": {"value": "requests for the hub's own files, to its server" if remote else "nothing: a hub on this computer"}}}
    caps = track_hub.unread(tracks)
    listed = [{"name": t.name, "label": t.label, "group": t.group, "type": t.kind, "hidden": t.hidden, "color": t.color, "url": t.url,
               "read": not t.why, **({"why": t.why} if t.why else {})} for t in tracks]
    if args.action == "list":
        return answer(settings, caps=caps, hub={"name": hub.name, "label": hub.label, "genomes": list(hub.genomes)}, tracks=listed)
    try:
        copied = track_hub.copy_tracks([t for t in tracks if not t.why], out)
    except OSError as e:   # (the folder cannot be made)
        raise UserError(f"cannot write in {out}: {e}") from None
    failed = [{"name": t.name, "label": t.label, "error": why} for t, path, why in copied if path is None]
    caps += [f"{f['label']}: not copied ({f['error']})" for f in failed]
    files = [{"name": t.name, "label": t.label, "group": t.group, "hidden": t.hidden, "file": str(path), "bytes": path.stat().st_size}
             for t, path, _ in copied if path is not None]
    extra = {}
    if args.with_genome:
        fasta, lengths = track_hub.copy_genome(hub, genome, out)
        extra["genome"] = {"file": str(fasta), "bytes": fasta.stat().st_size, "sequences": [{"name": n, "length": n_} for n, n_ in lengths],
                           "from": track_hub.genome_source(hub, genome)}
    return answer(settings, caps=caps, folder=str(out), files=files, failed=failed, **extra)


# ---- tracks: recap, print, track-features, signal-regions (the Alignment view's actions on regions and tracks) -----------------

def track_editor(source, tracks=()):
    """An Editor with no window for `source` (a sequence file, or a DNAtelier Project with its display, tracks, their order,
    groups, look and highlighted regions, applied as the window applies it: exports.apply_project), with the track files
    `tracks` added at the end: (editor, [warnings]). What `print` and `recap` draw and count is what the window shows."""
    import exports
    from editor import Editor
    warnings, meta = [], None
    if exports.is_project(source):
        try:
            doc, meta = exports.open_project(source)
        except OSError as e:
            raise UserError(f"{source}: {e}") from None
        warnings += [f"{source}: {note}" for note in doc.notes]   # (what the window shows in About This File)
    else:
        doc = C.load(source)
    ed = Editor(doc, source)
    if meta is not None:
        missing, said, _ = exports.apply_project(ed, meta, source, adopt=False)
        warnings += [f"{m}: a track of the project, not found (moved or deleted)" for m in missing] + said
    for path in tracks or ():
        warnings += load_track(ed, path)[1]
    return ed, warnings


def load_track(editor, path):
    """A track file given on the command line, loaded on `editor` (track_files.load): (entry or None, [warnings])."""
    import track_files
    if not Path(path).is_file():
        raise UserError(f"Track file not found: {path}")
    return track_files.load(editor, path)


def spans_of(editor, text):
    """[(start, end)] (0-based, end excluded) of START..END or a feature's name (cli.target_range): two parts through the origin."""
    from editor import split_at_origin
    first, last = C.target_range(editor.doc, text)
    return split_at_origin(first - 1, last, editor.length)


def cmd_recap(args):
    """Every loaded track over regions (track_recap: what Recap Tracks Here shows): the place given, the regions of a BED file,
    else the project's highlighted regions."""
    import track_layout
    import track_recap
    ed, warnings = track_editor(args.source, args.track)
    if not (args.where or args.regions):
        regions = track_layout.named_pieces(ed.track_layout.regions, ed.length)
    else:
        regions = [(args.where, s, e) for s, e in spans_of(ed, args.where)] if args.where else []
    if args.regions:
        try:
            found, unread = track_layout.read_regions_bed(fileio.read_text(args.regions), ed.length)
        except OSError as e:
            raise UserError(f"cannot read {args.regions}: {e}") from None
        regions += track_layout.named_pieces(found)
        warnings += [f"{args.regions}: {u}" for u in unread]
    if not regions:
        raise UserError("no region: give START..END (or a feature's name), --regions FILE.bed, or a project with highlighted regions.")
    if not ed.loaded():
        warnings.append("no track loaded: add --track FILE, or give a project that has tracks")
    warnings += track_recap.per_base_skipped(regions, args.per_base)
    recaps = track_recap.recap(ed, regions, args.per_base)
    if args.tsv:
        for w in warnings:
            print(f"WARNING: {w}", file=sys.stderr)
        args.text = True
        return track_recap.tsv(track_recap.rows(recaps)).rstrip("\n")
    return answer({"recap": {"source": {"value": str(args.source)}, "per_base": {"value": bool(args.per_base)}}}, caps=warnings, regions=recaps)


def cmd_print(args):
    """The Alignment view over START..END as an image file (genome_view.write_region: what Export This Region as Image writes)."""
    from genome_view import REGION_WIDTH, write_region
    width = REGION_WIDTH if args.width is None else args.width
    ed, warnings = track_editor(args.source, args.track)
    spans = spans_of(ed, args.where)
    if len(spans) > 1:
        raise UserError(f"{args.where} runs through the origin: print the two parts one at a time.")
    out = new_path(args.out)
    try:
        write_region(ed, *spans[0], out, width)
    except (OSError, ValueError) as e:
        raise UserError(str(e)) from None
    shown = [k for k in ed.track_layout.keys() if ed.track_of(k) is not None and ed.track_layout.style(k).shown]
    return answer({"print": {"width": {"value": width, "source": "default" if args.width is None else "command line"}}}, caps=warnings, file=str(out), bytes=out.stat().st_size,
                  start=spans[0][0] + 1, end=spans[0][1], tracks_shown=len(shown), regions=len(ed.track_layout.regions))


def cmd_track_features(args):
    """A track's items as features of the sequence, written to a new GenBank file (track_features: what Copy to Features adds)."""
    import track_features
    ed, warnings = track_editor(args.genome)
    entry, said = load_track(ed, args.track_file)   # (this file's entry, never one of a project's tracks)
    warnings += said
    if entry is None or entry.kind != "track":
        raise UserError(f"{args.track_file} is not an annotation track of this sequence (GFF, GTF, BED, bigBed, VCF): " + "; ".join(warnings))
    if args.name_in not in track_features.NAME_FIELDS:
        raise UserError(f"--name-in is one of {', '.join(track_features.NAME_FIELDS)}.")
    spans = spans_of(ed, args.where) if args.where else [(0, ed.length)]
    out = new_path(args.out)
    feats, skipped, kind = track_features.copy_to_features(ed, [entry], spans, args.type, args.name_in)
    if feats:
        ed.doc.add_features(feats)
    ed.doc.write_genbank(str(out), None)
    return answer({"track-features": {"type": {"value": kind, "source": "command line" if args.type else "from the track's name"},
                                      "name_in": {"value": args.name_in}}},
                  caps=warnings + ([f"{plural(skipped, 'item')} already features of the sequence (same type, place and strand): not added again"] if skipped else []),
                  file=str(out), added=len(feats), skipped=skipped, features=len(doc_editor(ed.doc).features))


def cmd_signal_regions(args):
    """The stretches where a signal (bigWig, bedGraph, wig) is at least a threshold, as JSON and optionally BED (track_features:
    what Regions Above Threshold finds)."""
    import track_features
    import track_files
    if not Path(args.signal).is_file():
        raise UserError(f"File not found: {args.signal}")
    if track_files.track_kind(args.signal) != "signal":
        raise UserError(f"{args.signal} is not a signal track: give a bigWig, bedGraph or wig file.")
    try:
        signal = track_files.read(args.signal, "signal")
    except OSError as e:
        raise UserError(f"cannot read {args.signal}: {e}") from None
    lengths = dict(signal.sequences())
    seq = args.seq or (next(iter(lengths)) if len(lengths) == 1 else None)
    if seq not in lengths:
        raise UserError(f"name the sequence with --seq: one of {', '.join(list(lengths)[:10])}.")
    start, end, whole = 0, lengths[seq], not args.where
    if args.where:
        m = re.fullmatch(r"(\d+)\.\.(\d+)", args.where)
        if not m or not 1 <= int(m.group(1)) <= int(m.group(2)) <= lengths[seq]:
            raise UserError(f"{args.where!r}: give START..END with 1 <= START <= END <= {lengths[seq]:,}.")
        start, end = int(m.group(1)) - 1, int(m.group(2))
    least = track_features.MIN_LENGTH if args.min_length is None else args.min_length
    gap = track_features.GAP if args.gap is None else args.gap
    if least < 1 or gap < 0:
        raise UserError("--min-length is at least 1 and --gap at least 0 (bp).")
    out = new_path(args.out) if args.out else None
    found = track_features.signal_regions(signal, seq, start, end, args.threshold, least, gap)
    if out:
        out.write_text(track_features.regions_bed(found, seq, Path(args.signal).stem), encoding="utf-8")
    return answer({"signal-regions": {"threshold": {"value": args.threshold}, "min_length": {"value": least}, "gap": {"value": gap},
                                      "region": {"value": f"{start + 1}..{end}", "source": f"the whole of {seq}" if whole else "command line"}}},
                  caps=signal.notes, sequence=seq, regions=[{"start": s + 1, "end": e, "length": e - s, "mean": float(f"{mean:.6g}"),
                                                             "max": float(f"{top:.6g}")} for s, e, mean, top in found],
                  **({"file": str(out)} if out else {}))


def cmd_wsltools(args):
    """The tools that run beside DNAtelier (inside WSL on Windows): pLannotate and the Terminal's. `install` is what the Windows installer's
    optional task runs; it installs WSL itself never (that needs an administrator and a restart: the user does it)."""
    import plannotate_tool as P
    import wsl
    state, tools = P.tools_state()
    if state.state == "no_wsl":   # the note names the problem; "Install WSL…" is the window's button, so the command line's way is added
        note = state.text + (" Without the window: wsl --install -d Ubuntu in an administrator terminal, then restart."
                             if state.problem in wsl.FIXED_BY_INSTALL or not state.problem else "")
        if args.action == "install":
            raise UserError(note)
        return answer({}, wsl=False, plannotate={"state": "no_wsl", "problem": state.problem}, terminal_tools=tools, note=note)
    if args.action == "install":
        code = P.install(plannotate=args.only != "terminal", terminal=args.only != "plannotate")
        if code != 0:
            raise UserError(f"The install did not finish (exit code {code}); the text above says why. It is safe to run it again.")
        state, tools = P.tools_state()
    return answer({}, wsl=True, plannotate={"state": state.state, "version": state.version}, terminal_tools=tools)


def register(sub, cli):
    """Add the commands to the argument parser `sub`; `cli` is the cli module."""
    global C, UserError
    C, UserError = cli, cli.UserError
    s = sub.add_parser("sites", help="restriction sites (unique 6+ cutters by default) and the fragments of a digest")
    s.add_argument("file")
    s.add_argument("--enzymes", help="comma-separated names: only these (counted whatever their number of sites)")
    s.add_argument("--min-sites", type=int, help="list enzymes that cut at least this many times (default 1)")
    s.add_argument("--max-sites", type=int, help="list enzymes that cut at most this many times (default 1: unique cutters)")
    s.add_argument("--digest", help="comma-separated enzymes cut together: the fragments")
    s.set_defaults(run=cmd_sites)
    s = sub.add_parser("guides", help="Cas9/Cas12a guides ranked, with their off-target counts and a mark (Spacer Finder)")
    s.add_argument("file")
    s.add_argument("--nuclease", default="SpCas9", help="SpCas9 (default), SaCas9 or Cas12a")
    s.add_argument("--region", help="START..END (1-based) to look in (default: the whole sequence)")
    s.add_argument("--max-mm", type=int, help="count other sites up to this many mismatches (default 3)")
    s.add_argument("--top", type=int, help="how many of the best guides to report and check (default: 300)")
    s.add_argument("--no-genome", action="store_true", help="do not count sites in the background genome")
    s.set_defaults(run=cmd_guides)
    s = sub.add_parser("repeats", help="stretches shared by two files (or by one with itself): direct and inverted repeats")
    s.add_argument("file")
    s.add_argument("other", nargs="?", help="a second file (default: the first one again)")
    s.add_argument("--min-len", type=int, help="shortest shared stretch in bp (default 12)")
    s.add_argument("--mismatches", type=int, help="differences allowed inside a stretch (default 0)")
    s.set_defaults(run=cmd_repeats)
    s = sub.add_parser("synthesis", help="Synthesis Success Calculator (Halper, Hossain & Salis 2020): will a synthesis company make this fragment quickly? Needs ViennaRNA")
    s.add_argument("file")
    s.add_argument("--region", help="START..END (1-based) to test (default: the whole sequence)")
    s.set_defaults(run=cmd_synthesis)
    s = sub.add_parser("search", help="a DNA sequence (with IUPAC codes), a protein motif or a name, in the sequence and its features")
    s.add_argument("file")
    s.add_argument("query")
    s.add_argument("--fuzzy", type=int, help="mismatches allowed (default 0)")
    s.add_argument("--single-strand", action="store_true", help="do not look for the reverse complement")
    s.add_argument("--no-iupac", action="store_true", help="R, Y, N... in the query are letters, not codes for several bases")
    s.add_argument("--protein", action="store_true", help="also look for a protein motif in the six-frame translations")
    s.add_argument("--details", action="store_true", help="names match any qualifier of a feature, not just its name")
    s.add_argument("--enzymes", action="store_true", help="an enzyme name finds its sites")
    s.set_defaults(run=cmd_search)
    s = sub.add_parser("align", help="where a query (bases, or a file) matches the plasmid: pieces, strands, mismatches, structural changes (Local Align)")
    s.add_argument("file")
    s.add_argument("query", help="DNA text, or a GenBank/FASTA file")
    s.add_argument("--time-limit", type=float, help="seconds for the search, 0 = none (default: the window's setting, Local Align > Time limit)")
    s.add_argument("--threads", type=int, dest="cores", help="CPU cores to use (default: the window's setting, General > Performance)")
    s.set_defaults(run=cmd_align)
    s = sub.add_parser("split", help="write one file per record of a multi-FASTA or multi-record GenBank file (new folder)")
    s.add_argument("file")
    s.add_argument("--out", help="the new folder (default: next to the file, FILE_split)")
    s.set_defaults(run=cmd_split)
    s = sub.add_parser("merge", help="join sequences (files, or FILE#NAME records) into one multi-FASTA (.fasta) or multi-record GenBank (.gb) file")
    s.add_argument("files", nargs="+")
    s.add_argument("--names", help="the record names, comma separated, one per sequence in order (default: the record's own name, or its file's when it has none; a name taken gets _2, _3...)")
    s.add_argument("--out", required=True, help="the new file; its extension picks the format (.fasta/.fa keeps only the bases, anything else is GenBank)")
    s.set_defaults(run=cmd_merge)
    s = sub.add_parser("msa", help="multiple alignment of two or more sequences (files, or one file of several records), with identity and consensus")
    s.add_argument("files", nargs="+")
    s.add_argument("--out", help="also write the alignment as FASTA to this new file")
    s.set_defaults(run=cmd_msa)
    s = sub.add_parser("codon", help="recode CDS features for a codon usage table keeping the protein (check: report only; run: also write plasmids)")
    s.add_argument("action", choices=["check", "run"])
    s.add_argument("plasmid")
    s.add_argument("targets", help="CSV with the columns id,feature")
    s.add_argument("--out", help="run: a new output folder (default: PLASMID_codon next to the plasmid)")
    s.add_argument("--usage", help="a codon usage table: its name in DNAtelier, or a CSV file (default: the one chosen in DNAtelier)")
    s.add_argument("--method", help='"Frequency matched" (default) or "Highest frequency"')   # (help texts: codon_tools loads Qt; test_14_16 checks them)
    s.add_argument("--avoid", help="comma-separated enzymes whose sites must not appear")
    s.add_argument("--gc-low", type=int, help="lowest GC percent in every window (default 35)")
    s.add_argument("--gc-high", type=int, help="highest GC percent (default 65)")
    s.add_argument("--no-gc", action="store_true", help="no GC limits")
    s.add_argument("--window", type=int, help="bases per GC window (default 50)")
    s.add_argument("--max-run", type=int, help="longest run of one base (default 5)")
    s.add_argument("--no-rbs", action="store_true", help="allow an internal ribosome binding site")
    s.add_argument("--seed", type=int, default=1, help="the random draw of a frequency-matched recoding (default 1; the same seed gives the same sequence)")
    s.add_argument("--tries", type=int, default=1, help="try this many seeds (seed, seed+1, ...) and keep the recoding with the fewest rules not met (default 1; at most 50)")
    s.set_defaults(run=cmd_codon, returns_code=True)
    s = sub.add_parser("export", help="write the sequence as genbank, fasta, gff3, bed, tbl (NCBI feature table) or proteins (FASTA of the CDS)")
    s.add_argument("file")
    s.add_argument("format", choices=EXPORTS)
    s.add_argument("out", help="a new file (never overwritten)")
    s.set_defaults(run=cmd_export)
    s = sub.add_parser("order", help="a primer table (columns id,sequence) as an IDT plate or plain name,sequence order file")
    s.add_argument("primers")
    s.add_argument("out", help="a new file (never overwritten)")
    s.add_argument("--format", choices=["idt", "plain"], default="idt")
    s.add_argument("--scale", help="IDT synthesis scale (default: the window's first choice, 25nm)")
    s.add_argument("--purification", help="IDT purification (default: the window's first choice, STD)")
    s.set_defaults(run=cmd_order)
    s = sub.add_parser("variants", help="where the reads of a BAM file differ from the plasmid (SNPs, insertions, deletions, breaks); --apply writes a corrected copy")
    s.add_argument("file")
    s.add_argument("reads", help="a sorted, indexed BAM file mapped to this plasmid")
    s.add_argument("--seqid", help="the BAM's name for this plasmid (default: the one that matches its name, or the only one)")
    s.add_argument("--min-depth", dest="min_depth", type=int, help="fewest reads to count a position (default: the Alignments setting, 5)")
    s.add_argument("--variant-pct", dest="variant_pct", type=int, help="percent of reads that must differ (setting default 20)")
    s.add_argument("--consensus-pct", dest="consensus_pct", type=int, help="percent of reads that make a change a consensus change (setting default 80)")
    s.add_argument("--min-baseq", dest="min_baseq", type=int, help="lowest base quality counted (setting default 13)")
    s.add_argument("--min-mapq", dest="min_mapq", type=int, help="lowest mapping quality counted (setting default 0)")
    s.add_argument("--apply", help="write a copy of the plasmid with the consensus changes applied to this new GenBank file")
    s.set_defaults(run=cmd_variants)
    s = sub.add_parser("annotate", help="find known parts (promoters, terminators, origins, resistance genes...) in the plasmid (Detect Features); --add writes a copy with them annotated")
    s.add_argument("file")
    s.add_argument("--kinds", help="comma-separated feature types to look for (promoter, terminator, CDS, rep_origin...)")
    s.add_argument("--min-dna", dest="min_dna", type=int, help="minimum DNA identity in percent (the Detect Features setting, 95)")
    s.add_argument("--min-protein", dest="min_protein", type=int, help="minimum protein identity of a CDS in percent (90)")
    s.add_argument("--min-length", dest="min_length", type=int, help="ignore parts shorter than this many bp (15)")
    s.add_argument("--no-plannotate", action="store_true", help="search only DNAtelier's Features Database, not pLannotate (which is used when it is installed)")
    s.add_argument("--add", help="write a copy of the plasmid with the parts not annotated yet added as features, to this new GenBank file")
    s.set_defaults(run=cmd_annotate)
    s = sub.add_parser("wsltools", help="status of pLannotate and of the Terminal's tools (WSL on Windows); install: set them up (several hundred MB, a few minutes)")
    s.add_argument("action", choices=["status", "install"])
    s.add_argument("--only", choices=["plannotate", "terminal"], help="install: only pLannotate (with its databases), or only the Terminal's tools (default: both)")
    s.set_defaults(run=cmd_wsltools)
    s = sub.add_parser("checkup", help="for each CDS: should it be expressed? promoters, RBS, terminators, transcription units (Plasmid Checkup)")
    s.add_argument("file")
    s.add_argument("--min-promoter", dest="min_promoter", type=int, help="predicted promoter: minimum score (the Plasmid Checkup setting, 10)")
    s.add_argument("--min-stem", dest="min_stem", type=int, help="predicted terminator: minimum stem score (18)")
    s.add_argument("--rbs-reach", dest="rbs_reach", type=int, help="an RBS counts within this many bp of the start codon (20)")
    s.add_argument("--no-predict", action="store_true", help="use only annotated features and library parts, no motif prediction")
    s.add_argument("--no-library", action="store_true", help="do not use library parts")
    s.add_argument("--no-plannotate", action="store_true", help="do not use pLannotate's parts")
    s.set_defaults(run=cmd_checkup)
    s = sub.add_parser("gibson", help="Gibson / HiFi assembly of fragments in a table (source file, region, orientation): primers with overlaps, checks and the assembled plasmid")
    s.add_argument("action", choices=["check", "run"])
    s.add_argument("fragments", help="CSV with the columns id,source (and optionally region,orientation), one row per fragment, in order")
    s.add_argument("--out", help="run: a new output folder (default: next to the table, FRAGMENTS_gibson)")
    s.add_argument("--name", default="assembly", help="run: name of the assembled plasmid's file (default assembly)")
    s.add_argument("--linear", action="store_true", help="the product is linear (default: circular, the last fragment joins the first)")
    s.add_argument("--min-overlap", dest="min_overlap", type=int, help="shortest overlap in bp (default 20)")
    s.add_argument("--max-overlap", dest="max_overlap", type=int, help="longest overlap in bp (default 40)")
    s.add_argument("--overlap-tm", dest="overlap_tm", type=float, help="the overlap's lowest Tm in deg C (default 52)")
    s.add_argument("--tm", type=float, help="annealing Tm of the primers in deg C (default 60)")
    s.set_defaults(run=cmd_gibson)
    s = sub.add_parser("ncbi", help="search NCBI Nucleotide or Protein, or fetch one record as a GenBank (nucleotide) or FASTA (protein) file; sends only the query to NCBI")
    s.add_argument("action", choices=["search", "get"])
    s.add_argument("query", help="search words, or (get) an accession such as NC_000913.3 or J01749")
    s.add_argument("--db", choices=["nuccore", "protein"], default="nuccore")
    s.add_argument("--limit", type=int, help="search: how many records (default 25)")   # ncbi.MAX_RESULTS (not imported here: 0.17 s on every command; test_14 checks)
    s.add_argument("--out", help="get: the new file to write")
    s.add_argument("--allow-large", action="store_true", help="get: a record of more than 20 million bases (ncbi.WARN_BASES) not in the cache yet")
    s.set_defaults(run=cmd_ncbi)
    s = sub.add_parser("hub", help="a UCSC track hub: list its tracks (groups, labels, types, hidden at first), or copy their files into a new folder")
    s.add_argument("action", choices=["list", "get"])
    s.add_argument("source", help="the hub: a URL of its hub.txt, a hub.txt, or a folder holding one")
    s.add_argument("--genome", help="which genome of the hub (needed when it has several)")
    s.add_argument("--out", help="get: a new folder for the files")
    s.add_argument("--with-genome", dest="with_genome", action="store_true",
                   help="get: also the hub's genome as a FASTA file in the folder (its .2bit file, or UCSC's when the hub names none; can be gigabytes)")
    s.set_defaults(run=cmd_hub)
    s = sub.add_parser("structure", help="a 3D structure for one CDS as the 3D structure window gets it (cache, AlphaFold DB, PDB, ESMFold): the PDB file and what the database says; sends the sequence or accession to the service")
    s.add_argument("file")
    s.add_argument("--cds", required=True, help="the CDS: its label, or #INDEX")
    s.add_argument("--out", required=True, help="the folder for the PDB file (made if needed; a file of that name is never overwritten)")
    s.add_argument("--source", choices=["auto", "pdb", "alphafold", "esmfold"], default="auto",
                   help="auto (default: cache, AlphaFold DB with an accession, PDB, ESMFold), pdb (best entry of 90 %% identity or more), alphafold, esmfold (up to 400 amino acids)")
    s.add_argument("--accession", help="a UniProt accession for AlphaFold DB (default: the CDS's UniProt db_xref)")
    s.add_argument("--pdb", help="fetch this PDB entry (a code such as 1BTL) instead of searching")
    s.set_defaults(run=cmd_structure)
    s = sub.add_parser("match", help="the UniProt entry with exactly the protein of a CDS (or of every CDS), by checksum as Match to UniProt does; --write saves a copy with the accessions as db_xref; sends only checksums. "
                                     "--similar (one CDS) lists the most similar Swiss-Prot proteins instead, by BLAST at EMBL-EBI: it SENDS THE PROTEIN SEQUENCE and a contact email address to EBI")
    s.add_argument("file")
    s.add_argument("--cds", help="one CDS: its label, or #INDEX")
    s.add_argument("--all", action="store_true", help="every CDS of the file (those with a UniProt db_xref are left as they are)")
    s.add_argument("--similar", action="store_true", help="with --cds: no exact match but the 10 most similar Swiss-Prot proteins (BLAST at EMBL-EBI; sends the protein sequence and a contact email address, takes under a minute)")
    s.add_argument("--email", help="with --similar: the contact email address EBI requires (default: the one saved in Settings > Protein; never saved by this option)")
    s.add_argument("--pick", help="with --cds: the accession to store when several identical entries are listed (with --similar: the hit to store as a similarity note)")
    s.add_argument("--write", help="write a copy of the file with the matched accessions added as db_xref (with --similar --pick: the pick added as an inference note) to this new GenBank file")
    s.set_defaults(run=cmd_match)
    s = sub.add_parser("domains", help="the UniProt and Pfam domains of a CDS's protein, placed on its codons, as the Protein view's Domains… button gets them; --write saves a copy with them as features; sends the UniProt accession (or, to find it, the protein's checksum)")
    s.add_argument("file")
    s.add_argument("--cds", required=True, help="the CDS: its label, or #INDEX")
    s.add_argument("--accession", help="the UniProt accession to use (default: the CDS's UniProt db_xref; else the exact match by checksum is run first)")
    s.add_argument("--no-uniprot", dest="no_uniprot", action="store_true", help="leave out the domains of UniProt (default: as set in Settings > Protein)")
    s.add_argument("--no-pfam", dest="no_pfam", action="store_true", help="leave out the Pfam domains (default: as set in Settings > Protein)")
    s.add_argument("--write", help="write a copy of the file with the domains as features (and the matched accession as db_xref) to this new GenBank file")
    s.set_defaults(run=cmd_domains)
    tracks_help = "a track file to add (annotation, signal or BAM); several --track for several"
    s = sub.add_parser("recap", help="what every track holds over a region (items, signal mean / min / max / sum, depth), as Recap Tracks Here")
    s.add_argument("source", help="a sequence file, or a DNAtelier Project (.dnatelier) with its tracks and highlighted regions")
    s.add_argument("where", nargs="?", help="START..END (1-based) or a feature's name; none: --regions, else the project's highlighted regions")
    s.add_argument("--track", action="append", help=tracks_help)
    s.add_argument("--regions", help="a BED file of regions to recap, each on its own")
    s.add_argument("--per-base", dest="per_base", action="store_true", help="signals: the value at every base too (regions up to 1,000 bp)")
    s.add_argument("--tsv", action="store_true", help="one tab-separated row per region and track (and per group: the mean of its tracks) instead of JSON")
    s.set_defaults(run=cmd_recap)
    s = sub.add_parser("print", help="the Alignment view over START..END as an SVG or PNG file, as the project shows its tracks")
    s.add_argument("source", help="a DNAtelier Project (.dnatelier: its tracks, order, looks, highlights) or a sequence file with --track")
    s.add_argument("where", help="START..END (1-based) or a feature's name")
    s.add_argument("out", help="the new image file: .svg (vector), .png or .tif")
    s.add_argument("--track", action="append", help=tracks_help)
    s.add_argument("--width", type=int, help="the image's width in pixels, 200 to 20,000 (default: that of Export This Region as Image)")
    s.set_defaults(run=cmd_print)
    s = sub.add_parser("track-features", help="a track's items as features of the sequence, in a new GenBank file (as Copy to Features)")
    s.add_argument("genome", help="the sequence (GenBank)")
    s.add_argument("track_file", metavar="track", help="the annotation track (GFF, GTF, BED, bigBed, VCF)")
    s.add_argument("where", nargs="?", help="only the items overlapping START..END (1-based) or a feature (default: the whole sequence)")
    s.add_argument("--out", required=True, help="the new GenBank file")
    s.add_argument("--type", help="the features' type (default: CDS for a track named *_CDS, else misc_feature)")
    s.add_argument("--name-in", dest="name_in", default="label", help="the qualifier the item's name goes in (label, gene, locus_tag, product, note)")
    s.set_defaults(run=cmd_track_features)
    s = sub.add_parser("signal-regions", help="the stretches where a signal track (bigWig, bedGraph, wig) is at least a threshold, optionally as BED")
    s.add_argument("signal")
    s.add_argument("--threshold", type=float, required=True, help="the lowest value of a stretch")
    s.add_argument("--min-length", dest="min_length", type=int, help="leave out stretches shorter than this (bp; default: keep every stretch)")
    s.add_argument("--gap", type=int, help="join stretches this close or closer (bp; default: only those that touch)")
    s.add_argument("--seq", help="the sequence of the file (needed when it has several)")
    s.add_argument("--region", dest="where", help="only START..END (1-based)")
    s.add_argument("--out", help="a new BED file of the stretches")
    s.set_defaults(run=cmd_signal_regions)
