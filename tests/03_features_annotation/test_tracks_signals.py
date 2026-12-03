"""Annotation tracks (GFF, BED) and signal files (bigWig, bedGraph, wig): parsing, queries and density."""

import random
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[2]

import dnatelier_core as core


@pytest.fixture(scope="module")
def track_of_many(tmp_path_factory):
    rng = random.Random(71)
    path = tmp_path_factory.mktemp("track") / "many.bed"
    rows = []
    for i in range(400):
        s = rng.randrange(0, 9_000)
        rows.append((s, s + rng.randint(1, 600), f"feat{i}"))
    path.write_text("".join(f"chr1\t{s}\t{e}\t{n}\n" for s, e, n in rows))
    return core.Track(str(path)), rows


def test_03_09_signal_files_bigwig_bedgraph_and_wig_read_the_same_values(tmp_path):
    """A signal track reads the same values from a bigWig (through the bigtools library, the demo hub's plus.bw: 10 over [0,2000),
    30 over [2000,4000), 20 to 5,936) as from a bedGraph and a wig of the same values (read by DNAtelier's own parser): bin means and
    highest values agree at every zoom, and a file is told apart by its contents and name (track_kind)."""
    import track_files
    bw = ROOT / "demo" / "hub" / "pBAD30_eilR" / "plus.bw"
    (tmp_path / "same.bedGraph").write_text("track type=bedGraph\npBAD30_eilR\t0\t2000\t10\npBAD30_eilR\t2000\t4000\t30\npBAD30_eilR\t4000\t5936\t20\n")
    # wig: fixedStep (1-based) over the first 4,000 bases in 2 steps of 2,000, then variableStep for the rest
    (tmp_path / "same.wig").write_text("fixedStep chrom=pBAD30_eilR start=1 step=2000 span=2000\n10\n30\nvariableStep chrom=pBAD30_eilR span=1936\n4001 20\n")
    signals = [core.Signal(str(p)) for p in (bw, tmp_path / "same.bedGraph", tmp_path / "same.wig")]
    assert [s.bigwig for s in signals] == [True, False, False] and all(s.sequences() == [("pBAD30_eilR", 5936)] for s in signals)
    for start, end, n in ((0, 5936, 1), (0, 5936, 7), (0, 5936, 1000), (1990, 2010, 4), (3999, 4001, 2)):
        got = [s.bins("pBAD30_eilR", start, end, n) for s in signals]
        assert got[0] == got[1] == got[2], (start, end, n)
    assert signals[0].bins("pBAD30_eilR", 0, 5936, 1) == [(20.0, 30.0)]   # (2000 x 10 + 2000 x 30 + 1936 x 20) / 5936
    # exact sums (the recap) and the stretches over a threshold (Regions Above Threshold) agree between the three files too:
    # [1000, 4500) holds 1000 bases at 10, 2000 at 30, 500 at 20 -> 80,000
    assert [s.stats("pBAD30_eilR", 1000, 4500) for s in signals] == [(3500.0, 80000.0, 10.0, 30.0)] * 3
    assert [s.runs("pBAD30_eilR", 0, 5936, 20) for s in signals] == [[(2000, 5936)]] * 3
    assert [s.runs("pBAD30_eilR", 100, 3000, 25) for s in signals] == [[(2000, 3000)]] * 3
    # what the window reads each file as: by name, and a bigWig by its contents whatever its name
    renamed = tmp_path / "plus.dat"
    renamed.write_bytes(bw.read_bytes())
    assert [track_files.track_kind(p) for p in (bw, tmp_path / "same.bedGraph", tmp_path / "same.wig", renamed, ROOT / "demo" / "hub" / "pBAD30_eilR" / "sites.bb",
                                         "x.bed", "x.BAM")] == ["signal", "signal", "signal", "signal", "track", "track", "bam"]
    with pytest.raises(OSError, match="not valid bedGraph or wig"):
        (tmp_path / "bad.wig").write_text("variableStep span=3\n")
        core.Signal(str(tmp_path / "bad.wig"))
    # several files read side by side: each as read alone does, in the order given; a file that cannot be read gives its error
    files = [bw, tmp_path / "same.bedGraph", tmp_path / "missing.bed", ROOT / "demo" / "hub" / "pBAD30_eilR" / "sites.bb"]
    many = track_files.read_many(files)
    assert list(many) == files and [type(v).__name__ for v in many.values()] == ["Signal", "Signal", "FileNotFoundError", "Track"]
    assert isinstance(many[files[2]], OSError)
    assert many[bw].sequences() == [("pBAD30_eilR", 5936)]


def test_03_08_tracks_gff_bed_parsing_query_density_and_search(track_of_many, tmp_path):
    """GFF3 / GTF / BED tracks: escaped attributes, names, coordinates, 3 to 12 BED columns, headers, malformed lines refused;
    every type counted (a whole-sequence region flagged) and only the kept ones queried; a feature across the origin is one item
    on a circle and left out (counted) on a linear sequence; colours read in every way files write them; query equals a
    brute-force overlap (and the limit flag), density bins equal the overlap count, search is case-insensitive and limited."""
    # --- gff3 escaped attributes names and coordinates ---
    path = tmp_path / "t.gff3"
    path.write_text("##gff-version 3\n"
                    "chr1\tsrc\tregion\t1\t1000\t.\t+\t.\tID=chr1\n"                              # whole-sequence: not ticked at import
                    "chr1\tsrc\tgene\t10\t100\t.\t+\t.\tID=g1;Name=big%2Cgene\n"                   # %2C = comma
                    "chr1\tsrc\tgene\t120\t180\t.\t-\t.\tID=g2;Name=a%3Bb%3Dc\n"                   # ; and = escaped
                    "chr1\tsrc\tgene\t200\t300\t.\t.\t.\tName=100%25 %C3%A9\n"                      # %25 = %, %C3%A9 = e acute
                    "chr1\tsrc\tCDS\t310\t320\t.\t+\t0\tID=c1;gene=araC\n"
                    "chr1\tsrc\texon\t330\t340\t.\t+\t.\tID=e1;gene_name=bad%ZZ;note=x\n"           # a bad escape stays as written
                    "chr1\tsrc\tmRNA\t350\t360\t.\t+\t.\tgene_id \"x1\"; transcript_id \"t1\"; Name \"gtfname\"\n"   # GTF quoting, Name first
                    "chr1\tsrc\ttRNA\t370\t380\t.\t+\t.\tcolor=red\n"                              # no name at all: the type
                    "chr1\tsrc\tgene\t400\t400\t.\t+\t.\tName=onebase\n"                            # one base long
                    "##FASTA\n>chr1\nACGT\n")
    t = core.Track(str(path))
    assert ("region", 1, True) in t.types() and ("gene", 4, False) in t.types()
    assert t.colors() == [("red", 1)] and t.field_counts() == (1, 1), "one colour; one note, written in lower case (note=x on the exon)"
    assert t.keep([k for k, _, whole in t.types() if not whole], "chr1") == 0
    items, more = t.query("chr1", 0, 1000, 100)
    assert not more
    assert [i[3] for i in items] == ["big,gene", "a;b=c", "100% é", "araC", "bad%ZZ", "gtfname", "tRNA", "onebase"], "in start order"
    by_name = {i[3]: i for i in items}
    assert by_name["big,gene"][:3] == (9, 100, 1), "1-based inclusive 10..100 is 0-based 9..100"
    assert by_name["a;b=c"][:3] == (119, 180, -1)
    assert by_name["100% é"][2] == 0, "'.' strand is unknown"
    assert by_name["araC"][4] == "CDS" and by_name["araC"][:3] == (309, 320, 1), "no Name: the gene attribute names it"
    assert by_name["gtfname"][:3] == (349, 360, 1)
    assert by_name["tRNA"][4] == "tRNA"
    assert by_name["onebase"][:2] == (399, 400)
    assert t.sequences() == [("chr1", len(items))]
    assert not [i for i in items if i[4] in ("region", "chromosome", "source")]
    # Name beats gene_name, gene, locus_tag, gene_id, ID, transcript_id: the order of the preference list
    order = ["Name", "gene_name", "gene", "locus_tag", "gene_id", "ID", "transcript_id"]
    for k in range(len(order)):
        attrs = ";".join(f"{key}=v_{key}" for key in reversed(order[k:]))
        p = tmp_path / f"o{k}.gff3"
        p.write_text(f"c\ts\tgene\t1\t5\t.\t+\t.\t{attrs}\n")
        assert core.Track(str(p)).query("c", 0, 10)[0][0][3] == f"v_{order[k]}"
    # --- gff malformed lines are errors not crashes ---
    for i, line in enumerate(["chr1\ts\tgene\t0\t5\t.\t+\t.\tName=x",        # GFF is 1-based: 0 is no position
                              "chr1\ts\tgene\tten\t20\t.\t+\t.\tName=x",     # not a number
                              "chr1\ts\tgene\t1\t20\t.\t+",                  # too few columns
                              "just some text"]):
        p = tmp_path / f"bad{i}.gff3"
        p.write_text("##gff-version 3\n" + line + "\n")
        with pytest.raises(OSError):
            core.Track(str(p))
    with pytest.raises(OSError):
        core.Track(str(tmp_path / "no_such_file.gff3"))
    # a bad line among good ones is skipped and said: the count and the first one named; a clean file has no notes
    p = tmp_path / "mixed.gff3"
    p.write_text("##gff-version 3\nchr1\ts\tgene\t1\t20\t.\t+\t.\tName=ok\nchr1\ts\tgene\tten\t5\t.\t+\t.\tName=x\nchr1\ts\tgene\t0\t5\t.\t+\t.\tName=y\n")
    mixed = core.Track(str(p))
    assert [i[3] for i in mixed.query("chr1", 0, 100)[0]] == ["ok"]
    assert mixed.notes == ["2 lines were skipped as not valid GFF/GTF (first: line 3, start is not a number)."]
    # --- an end before the start: the feature crosses the origin. One item on a circle (its end past the length), found from
    # either side of the origin; left out and counted on a linear sequence ---
    p.write_text("c\ts\tregion\t950\t50\t.\t.\t.\tName=wraps;color=%23B91515\nc\ts\tregion\t100\t200\t.\t.\t.\tName=in\n")
    ring = core.Track(str(p))
    assert ring.sequences() == [("c", 2)] and ring.keep(["region"], "c", 1000) == 0
    assert [i[:2] for i in ring.query("c", 990, 1000)[0]] == [(949, 1050)] and ring.query("c", 1000, 1010)[0][0][3] == "wraps"
    line = core.Track(str(p))
    assert line.keep(["region"], "c") == 1 and [i[3] for i in line.query("c", 0, 2000)[0]] == ["in"]
    # --- colours, in every way a file writes one; one that cannot be read is None (drawn in the track's colour) ---
    import track_import
    for raw, want in [("#257215", "#257215"), ("#2a1", "#22aa11"), ("B91515", "#b91515"), ("0xB91515", "#b91515"), ("185,21,21", "#b91515"),
                      ("185 21 21", "#b91515"), ("rgb(185, 21, 21)", "#b91515"), ("darkgreen", "#006400"), ("2", "#ff0000"),
                      ("17", "#ffbfbf"), ("18", None), ("300,0,0", None), ("green-ish", None), ("000000", "#000000"), ("112233", "#112233")]:
        assert track_import.read_color(raw) == want, raw
    assert track_import.colors_of(ring) == ({"#B91515": "#b91515"}, "")
    bed = tmp_path / "mixed.bed"
    bed.write_text("chr1\t5\t3\nchr1\t1\t9\tgood\n")
    assert core.Track(str(bed)).notes == ["1 line was skipped as not valid BED (first: line 1, end before start)."]
    bed.write_text("chr1\t1\t9\tgood\n")
    assert core.Track(str(bed)).notes == []
    # --- bed with 3 to 12 columns ---
    full = ["chr1", "100", "200", "geneX", "500", "-", "110", "190", "255,0,0", "2", "10,20", "0,80"]
    for columns in range(3, 13):
        p = tmp_path / f"t{columns}.bed"
        p.write_text("\t".join(full[:columns]) + "\n" + " ".join(["chr2", "5", "15"] + full[3:columns]) + "\n")   # tabs, then spaces
        t = core.Track(str(p))
        (a,) = t.query("chr1", 0, 1000)[0]
        assert (a[0], a[1], a[4]) == (100, 200, "bed"), f"{columns} columns: BED is 0-based, end-exclusive: used as written"
        assert a[3] == ("geneX" if columns >= 4 else ""), f"{columns} columns: the name is column 4"
        assert a[2] == (-1 if columns >= 6 else 0), f"{columns} columns: the strand is column 6"
        (b,) = t.query("chr2", 0, 1000)[0]
        assert (b[0], b[1], b[2], b[3]) == (5, 15, a[2], a[3]), f"{columns} columns: space separated gives the same"
        assert t.sequences() == [("chr1", 1), ("chr2", 1)], columns
    # --- bed headers comments blank lines zero length and errors ---
    p = tmp_path / "t.bed"
    p.write_text("track name=x\nbrowser position chr1:1-100\n# comment\n\nchr1\t10\t10\tempty\nchr1\t20\t30\tn\t0\t.\nchr1\t40\t50\tp\t0\t+\n")
    t = core.Track(str(p))
    items = t.query("chr1", 0, 100)[0]
    assert [(i[0], i[1], i[2], i[3]) for i in items] == [(10, 10, 0, "empty"), (20, 30, 0, "n"), (40, 50, 1, "p")]
    # a zero-length feature is found in a window that contains its position, not in one that starts at it
    assert [i[3] for i in t.query("chr1", 5, 15)[0]] == ["empty"]
    assert t.query("chr1", 10, 20)[0] == []
    assert [i[3] for i in t.query("chr1", 0, 11)[0]] == ["empty"]
    # ... except at the two ends of the sequence, which no window can contain: the site before the first base is in the windows that
    # start at 0, and the whole sequence (what "Add as Feature" asks for) also holds the site after the last base
    import track_features
    from types import SimpleNamespace
    p.write_text("chr1\t0\t0\tfirst\nchr1\t10\t10\tmiddle\nchr1\t50\t50\tlast\nchr1\t50\t60\tpast\n")
    ends = core.Track(str(p))
    assert [i[3] for i in ends.query("chr1", 0, 5)[0]] == ["first"] and ends.query("chr1", 1, 5)[0] == []
    entry = SimpleNamespace(track=ends, seqid="chr1")
    assert [i[3] for i in track_features.items_in(entry, [(0, 50)], 50)] == ["first", "middle", "last"], "the sites at 0 and at 50 of a 50-base sequence"
    assert [i[3] for i in track_features.items_in(entry, [(0, 50)])] == ["first", "middle"], "50 is only the end of the window"
    assert [i[3] for i in track_features.items_in(entry, [(10, 50)], 50)] == ["last"], "the edge rule holds inside the sequence"
    import track_recap
    recapped = track_recap._track(SimpleNamespace(track=ends, seqid="chr1", kind="track"), 0, 50, False, 50)["items"]
    assert [i["name"] for i in recapped] == ["first", "middle", "last"], "the recap of the whole sequence has the last site too"
    # Previous Item under a long item: the nearest start before the cursor, not the long item that merely reaches the window looked at
    p.write_text("chr1\t0\t100000\tlong\nchr1\t50000\t50010\tnear\nchr1\t90000\t90010\tahead\n")
    covered = SimpleNamespace(track=core.Track(str(p)), seqid="chr1")
    assert [track_features.next_item(covered, at, forward=False)[3] for at in (80000, 50000, 95000)] == ["near", "long", "ahead"]
    assert track_features.next_item(covered, 0, forward=False) is None and track_features.next_item(covered, 0)[3] == "near"
    for bad in ("chr1\tnot-a-number\t10\n", "chr1\t30\t10\n", "chr1\t30\n"):
        p.write_text(bad)
        with pytest.raises(OSError):
            core.Track(str(p))
    # --- track query equals a brute force overlap and the limit flag ---
    t, rows = track_of_many
    for start, end in ((0, 10_000), (1000, 1100), (4321, 4322), (8900, 9700), (20_000, 30_000)):
        expect = sorted(n for s, e, n in rows if s < end and e > start)
        items, more = t.query("chr1", start, end, 100_000)
        assert sorted(i[3] for i in items) == expect and not more
        assert [i[0] for i in items] == sorted(i[0] for i in items), "start order"
    everything = t.query("chr1", 0, 10_000, 100_000)[0]
    assert len(everything) == 400
    # limit: exactly `limit` items, and the flag says whether there were more
    items, more = t.query("chr1", 0, 10_000, 399)
    assert len(items) == 399 and more is True
    items, more = t.query("chr1", 0, 10_000, 400)
    assert len(items) == 400 and more is False
    assert t.query("chr1", 0, 10_000, 1)[1] is True
    assert t.query("chr2", 0, 10_000) == ([], False), "unknown sequence: nothing, no error"
    # default limit is 5000: the 400 come in one piece
    assert len(t.query("chr1", 0, 10_000)[0]) == 400
    # an empty Name= is no name: the gene attribute, then the ID, names the feature
    p = tmp_path / "empty_name.gff3"
    p.write_text("##gff-version 3\nc\ts\tgene\t10\t50\t.\t+\t.\tID=g1;Name=;gene=lacZ\n"
                 "c\ts\tgene\t60\t90\t.\t+\t.\tID=g2;Name=\n")
    assert [i[3] for i in core.Track(str(p)).query("c", 0, 100, 10)[0]] == ["lacZ", "g2"]
    # --- track density bins equal the overlap count and sum to the item count ---
    t, rows = track_of_many
    # Each bin counts the items overlapping it, so an item over several bins is counted in each of them
    for start, end, bins in ((0, 10_000, 100), (0, 10_000, 7), (2000, 6000, 40)):
        width = (end - start) / bins
        expect = [sum(1 for s, e, _ in rows if s < start + (b + 1) * width and e > start + b * width) for b in range(bins)]
        got = t.density("chr1", start, end, bins)
        assert got == expect, (start, end, bins)
        assert len(got) == bins
    # Items that each sit inside one bin: the bins add up to the number of items
    p = tmp_path / "tidy.bed"
    p.write_text("".join(f"c\t{s}\t{s + 5}\tf{s}\n" for s in range(2, 1000, 10)))      # 100 items of 5 bases in bins of 10
    tidy = core.Track(str(p))
    assert sum(tidy.density("c", 0, 1000, 100)) == 100
    assert tidy.density("c", 0, 1000, 100) == [1] * 100
    # No items in a window, no bins, an empty window
    assert tidy.density("c", 2000, 3000, 4) == [0, 0, 0, 0] and tidy.density("c", 0, 100, 0) == []
    assert tidy.density("c", 50, 50, 3) == [0, 0, 0]
    assert tidy.density("nope", 0, 100, 2) == [0, 0]
    # --- track search is case insensitive and limited ---
    p = tmp_path / "s.bed"
    p.write_text("chr1\t0\t10\tLacZ\nchr1\t20\t30\tlacY\nchr2\t0\t5\tÉCOLI-gene\nchr2\t10\t15\tother\n" + "".join(f"chr3\t{i}\t{i + 1}\tx{i}lac\n" for i in range(10)),
                 encoding="utf-8")
    t = core.Track(str(p))
    for needle in ("lac", "LAC", "LaC"):
        got = t.search(needle, 100)
        assert sorted(g[4] for g in got) == sorted(["LacZ", "lacY"] + [f"x{i}lac" for i in range(10)]), needle
    assert [g[4] for g in t.search("écoli", 10)] == ["ÉCOLI-gene"], "unicode case folding too"
    assert t.search("ecoli", 10) == [], "no accent folding"
    assert len(t.search("lac", 3)) == 3 and len(t.search("lac")) == 12
    # on one sequence: the limit counts only its items, in order of start (not the first matches of whichever sequence comes first)
    assert [(g[0], g[1]) for g in t.search("lac", 3, "chr3")] == [("chr3", 0), ("chr3", 1), ("chr3", 2)]
    assert [g[4] for g in t.search("lac", 100, "chr1")] == ["LacZ", "lacY"] and t.search("lac", 100, "nope") == []
    row = t.search("lacz")[0]
    assert row == ("chr1", 0, 10, 0, "LacZ", "bed")
    assert t.search("zzz") == []
