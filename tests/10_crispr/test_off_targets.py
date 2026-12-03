"""Off-target search against every record of a reference genome."""

import os
import random
import tempfile
from pathlib import Path
import pytest

os.environ["DNATELIER_DATA_DIR"] = tempfile.mkdtemp(prefix="dnatelier_test_")

from dnatelier_core import Document
import cas9
import primer_panel
import reference
import tool_settings
from primer_db import BINDING
from editor import Editor, reverse_complement as rc
from reference import Reference

rng = random.Random(5)
ACGT = "ACGT"


def dna(n):
    return "".join(rng.choice(ACGT) for _ in range(n))


def write_fasta(path, records, width=60):
    with open(path, "w", newline="") as fh:
        for name, seq in records:
            fh.write(f">{name} test\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def other(c):
    return ACGT[(ACGT.index(c) + 1) % 4]

PRIMER = dna(24)


@pytest.fixture
def genome(tmp_path, monkeypatch):
    """A 3-record FASTA: chr1 has nothing, chr2 the whole primer (top strand), chr3 its reverse complement; and the options
    (a throw-away settings file) that point the checks at it."""
    chr1 = dna(900)
    chr2 = dna(500) + PRIMER + dna(400)
    chr3 = dna(300) + rc(PRIMER) + dna(700)
    path = tmp_path / "genome.fa"
    write_fasta(path, [("chr1", chr1), ("chr2", chr2), ("chr3", chr3)])
    primer_panel._genomes.clear()
    with tool_settings.override({(BINDING, "genome_check"): True, (BINDING, "genome"): str(path),
                                 (BINDING, "homology_seed"): 12, (BINDING, "homology_mismatches"): 0}):
        yield path, (chr1, chr2, chr3)
    primer_panel._genomes.clear()


def plasmid_editor(seq):
    return Editor(Document.new_sequence("plasmid", seq, True), Path("p.gb"))


def genome_check(ed, primer):
    return {n: (lv, t) for n, lv, t in primer_panel.primer_checks(ed, primer)}["Non-specific (genome)"]


def test_10_04_off_target_search_covers_every_record(genome, tmp_path, monkeypatch):
    """The off-target check of a primer sees copies on the second and third record and never compares the open record with
    itself; a search that ran out of time or was cancelled is not conclusive (yellow, never green); a 3' copy is yellow and a
    clean primer green. A multi-record GenBank reference is read one record at a time; the guide finder counts the sites of every
    record; a long record searched in overlapping windows neither loses nor doubles a site."""
    # --- copies on the second and third record
    path, (chr1, chr2, chr3) = genome
    ed = plasmid_editor(dna(300) + PRIMER + dna(300))
    level, text = genome_check(ed, PRIMER)
    assert level == "bad", "the whole primer is on chr2 and chr3, not in the first record"
    assert "chr2:" in text and "chr3:" in text and "chr1:" not in text and "501–524" in text
    ref = primer_panel.genome()
    assert ref.count == 3 and ref.label().startswith("3 sequences, ")

    # --- the open record is never compared with itself
    open_chr2 = Editor(Document.from_fasta(str(path), "chr2"), path)
    level, text = genome_check(open_chr2, PRIMER)
    assert level == "bad" and "chr3:" in text and "chr2:" not in text
    one = path.with_name("one.fa")
    write_fasta(one, [("chr2", chr2)])
    with tool_settings.override({(BINDING, "genome"): str(one)}):
        assert genome_check(open_chr2, PRIMER) == ("info", "this sequence is the genome")

    # --- out of time or cancelled
    primer_panel._genomes.clear()
    ref = primer_panel.genome()
    slow = ref.search(PRIMER, PRIMER, 0, 12, seconds=-1)   # no time at all
    assert slow.stopped == "time" and slow.searched == 0 and not slow.complete
    seen = []
    stopped = Reference(path).search(PRIMER, PRIMER, 0, 12, progress=lambda *a: seen.append(a), cancel=lambda: len(seen) >= 2)
    assert stopped.stopped == "cancelled" and stopped.searched < 3 and seen[0][2] == "chr1" and seen[0][4] == 3
    ed = plasmid_editor(dna(300) + PRIMER + dna(300))
    ref._cache.clear()
    ref._cache[ref.cache_key(PRIMER, PRIMER, 0, 12, ("plasmid", ed.length), primer_panel.tm_rule())] = slow
    level, text = genome_check(ed, PRIMER)
    assert level == "warn" and "0 of 3" in text and "not conclusive" in text

    # --- a 3' copy is yellow, a clean primer green (rewrites the genome file)
    copy3 = "".join(other(c) for c in "TCA") + PRIMER[-14:]            # three other bases, then the 3' end of the primer
    write_fasta(path, [("chr1", chr1), ("chr2", dna(500)), ("chr3", dna(200) + copy3 + dna(300))])
    primer_panel._genomes.clear()
    level, text = genome_check(ed, PRIMER)
    assert level == "warn" and "chr3:" in text and "chr2:" not in text
    write_fasta(path, [("chr1", chr1), ("chr2", dna(500)), ("chr3", dna(500))])
    primer_panel._genomes.clear()
    level, text = genome_check(ed, PRIMER)
    assert level == "ok" and "3 sequences" in text

    # --- a multi-record GenBank reference
    a = Document.new_sequence("recA", dna(400), True)
    b = Document.new_sequence("recB", dna(300) + PRIMER + dna(300), False)
    a.save_genbank(tmp_path / "a.gb")
    b.save_genbank(tmp_path / "b.gb")
    both = tmp_path / "both.gb"
    both.write_text((tmp_path / "a.gb").read_text() + (tmp_path / "b.gb").read_text())
    ref = Reference(both)
    assert ref.count == 2 and [r[0] for r in ref.records] == ["recA", "recB"] and ref.records[0][2] is True
    r = ref.search(PRIMER, PRIMER, 0, 12)
    assert [h[0] for h in r.whole] == ["recB"] and r.searched == 2 and r.complete
    assert [n for n, _, _ in ref.sequences()] == ["recA", "recB"]
    both.write_text(both.read_text().rstrip().removesuffix("//") + "\n")   # the last record has lost its "//"
    r = Reference(both).search(PRIMER, PRIMER, 0, 12)
    assert [h[0] for h in r.whole] == ["recB"] and r.searched == 2, "a last record without // is still searched"
    # --- a multi-record EMBL reference: every record is listed and searched too (it was refused, and shown as no genome)
    record = lambda name, seq, topology: (f"ID   {name}; SV 1; {topology}; genomic DNA; STD; PRO; {len(seq)} BP.\nXX\n"
                                          f"SQ   Sequence {len(seq)} BP;\n     {seq.lower()}        {len(seq)}\n//\n")
    embl = tmp_path / "both.embl"
    embl.write_text(record("recA", dna(400), "circular") + record("recB", dna(300) + PRIMER + dna(300), "linear"))
    ref = Reference(embl)
    assert ref.records == [("recA", 400, True), ("recB", 600 + len(PRIMER), False)]
    assert [h[0] for h in ref.search(PRIMER, PRIMER, 0, 12).whole] == ["recB"] and [n for n, _, _ in ref.sequences()] == ["recA", "recB"]

    # --- the guide finder counts the sites of every record
    guide = "GACTCGTACGTAGCATCGAT"
    sp = cas9.NUCLEASES["SpCas9 (NGG, 20 nt)"]
    filler = lambda n: "".join(rng.choice("AT") for _ in range(n))
    seq = filler(30) + guide + "TGG" + filler(30)
    (g,) = [x for x in cas9.candidates(seq, False, sp) if x.guide == guide]
    gpath = tmp_path / "g.fa"
    write_fasta(gpath, [("c1", filler(100)), ("c2", filler(40) + guide + "AGG" + filler(40)), ("c3", filler(40) + guide + "CGG" + filler(40))])
    (spec,) = cas9.scan(seq, False, "plasmid", [g], sp, 2, Reference(gpath))
    assert spec.genome[0] == 2 and spec.genome_name == "3 sequences", "one perfect copy on c2 and one on c3"
    assert cas9.verdict(spec, g)[0] == "bad"

    # --- overlapping windows
    seq = dna(1000)
    seq = seq[:395] + PRIMER + seq[419:]             # spans the window edge at 400
    seq = seq[:700] + rc(PRIMER) + seq[724:]
    wpath = tmp_path / "w.fa"
    write_fasta(wpath, [("chrW", seq)])
    whole = Reference(wpath).search(PRIMER, PRIMER, 0, 12)
    monkeypatch.setattr(reference, "WINDOW", 100)    # ten windows
    windowed = Reference(wpath).search(PRIMER, PRIMER, 0, 12)
    assert sorted(windowed.whole) == sorted(whole.whole) and len(windowed.whole) == 2
    assert sorted(windowed.hits) == sorted(whole.hits)
    assert [h[1] for h in sorted(windowed.whole)] == [395, 700]
    # --- a one-record FASTA is circular: a site across the origin (the primer cut at 14|10) is found once, in the windowed search too;
    # the same file tagged [topology=linear] has no such site
    wrap = PRIMER[10:] + dna(976) + PRIMER[:10]
    write_fasta(wpath, [("chrW", wrap)])
    assert [(h[1], h[2]) for h in Reference(wpath).search(PRIMER, PRIMER, 0, 12).whole] == [(990, 1014)]
    write_fasta(wpath, [("chrW [topology=linear]", wrap)])
    assert Reference(wpath).search(PRIMER, PRIMER, 0, 12).whole == []
