"""The list of the records of a multi-record file: placed chromosomes first, the other sequences grouped, a filter, three orders."""
import records_list as rl

HUMAN = [("chrUn_KI270302v1", 2274), ("chr10", 133797422), ("chr2", 242193529), ("chrM", 16569), ("chr1", 248956422),
         ("chr1_KI270706v1_random", 175055), ("chrX", 156040895), ("chrY", 57227415), ("chrEBV", 171823)]
OTHERS = {"chrUn_KI270302v1", "chr1_KI270706v1_random", "chrEBV"}


def names(lines):
    return [x[1] for x in lines if x[0] == "rec"]


def test_01_55_placed_chromosomes_come_first_the_others_are_grouped_and_never_hidden():
    """Without it a human genome's 700 contigs bury chr1..chrY in the Map list, or hide behind a button."""
    flat = rl.arranged(HUMAN, "file", collapse_above=30)
    assert [x[0] for x in flat] == ["rec"] * 6 + ["group"] + ["rec"] * 3, "a small file: placed, then a heading, then the others, all shown"
    assert flat[6] == ("group", 3, True)
    assert names(flat)[:6] == ["chr10", "chr2", "chrM", "chr1", "chrX", "chrY"], "file order inside the placed group"
    assert set(names(flat)[6:]) == OTHERS
    shut = rl.arranged(HUMAN, "file", collapse_above=5)
    assert shut[-1] == ("group", 3, False) and names(shut) == names(flat)[:6], "above the limit the others are one collapsed line"
    assert set(names(rl.arranged(HUMAN, "file", other_open=True, collapse_above=5))) == set(n for n, _ in HUMAN), "opened: every record is there"
    assert names(rl.arranged([("a", 1), ("b", 2)], "file")) == ["a", "b"], "no placed name: the list is flat"
    assert all(x[0] == "rec" for x in rl.arranged([("chr1", 1), ("chr2", 2)], "file")), "only placed names: no group"
    assert rl.is_placed("1") and rl.is_placed("MT") and not rl.is_placed("GL000207.1") and not rl.is_placed("x", "(")


def test_01_56_the_list_sorts_naturally_or_by_size_and_a_filter_keeps_matches_and_opens_the_group():
    """Natural order puts chr2 before chr10; size puts the largest first; typing chr1 finds chr1 and chr10 and the contig named after chr1."""
    assert names(rl.arranged(HUMAN, "natural", collapse_above=30))[:6] == ["chr1", "chr2", "chr10", "chrM", "chrX", "chrY"]
    assert names(rl.arranged(HUMAN, "size", collapse_above=30))[:3] == ["chr1", "chr2", "chrX"]
    found = rl.arranged(HUMAN, "file", query="CHR1", collapse_above=2)
    assert names(found) == ["chr10", "chr1", "chr1_KI270706v1_random"] and ("group", 1, True) in found, "case-blind; the group opens for a match"
    assert rl.neighbour(HUMAN, "chrY", 1, sort="file") == "chrUn_KI270302v1" and rl.neighbour(HUMAN, "chr10", -1, sort="file") == "chrEBV", "wraps"
    assert rl.neighbour([("chr1", 1)], "chr1", 1) is None
