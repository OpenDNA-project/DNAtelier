"""Which cell a promoter or terminator works in: the names the Plasmid Checkup knows, classified from the names and
descriptions in pLannotate's database (the lists were reviewed by the maintainer: docs/checkup_review_tables.md). A part is
looked up by its name with the word "promoter" / "terminator" dropped ("CMV promoter" and "CMV" are the same), and, for the
labels people write themselves, by the patterns of FAMILIES. A promoter nobody knows is a bacterial one (the sigma-70
rules are the only ones the checkup can predict)."""
import re
from types import SimpleNamespace

BACTERIA, ANIMAL, YEAST, PLANT = "Bacteria", "Animal cells", "Yeast / fungi", "Plant cells"
EUKARYOTES = (ANIMAL, YEAST, PLANT)   # (animal covers mammals, insects and worms: the rules are the same)
BACTERIAL, PHAGE, POL2, POL3 = "bacterial", "phage", "Pol II", "Pol III"   # the polymerase: the phage ones (T7, T3, SP6) are in bacteria

# (host, polymerase, names) of pLannotate's promoters.
PROMOTERS = [
    (BACTERIA, BACTERIAL, [
        'AmpR', 'EM7', 'J23119', 'J23119(SpeI)', 'Pc', 'Pm', 'PLtetO-1', 'T5', 'araBAD', 'cat', 'cspA', 'dsbA',
        'gapdh', 'lac UV5', 'lac', 'lacI', 'lacIq', 'rhaB', 'recA (ΔLexA)', 'rpsL', 'sacB', 'tac', 'tet', 'tetA',
        'tetR/tetA promoters', 'trc']),
    (BACTERIA, PHAGE, [
        'SP6', 'T3', 'T7', 'T7 Φ3.8']),
    (ANIMAL, POL2, [
        'CMV IE94', 'CMV', 'CMVd1', 'CMVd2', 'CMVd3', 'CaMKII', 'EF-1α core', 'EF-1α', 'HSV TK', 'IL-2', 'Mecp2',
        'Mini-TK', 'PGK', 'RSV', 'SFFV', 'SRα', 'SV40', 'TBG', 'UbC', 'chicken β-actin', 'hPGK', 'hSyn', 'mCMV',
        'mEF-1α', 'minimal CMV', 'TRE3G BI', 'TRE3G', 'TRE3GS', 'TRE3GV', 'bidirectional TRE', 'tight TRE', 'Ac5',
        'IE0', 'IE1', 'MT', 'OpIE-1', 'OpIE-2', 'basic protein', 'copia', 'gp64', 'hsp70', 'p10', 'p6.9',
        'polyhedrin', 'eft-3', 'hsp16-48', 'minP']),
    (ANIMAL, POL3, [
        'H1', 'H1-2O2', 'U6', 'TREmod/U6', 'dU6-1', 'dU6-2', 'dU6-3', 'CeU6']),
    (YEAST, POL2, [
        'ADE2', 'ADH1', 'AOX1', 'ARG4', 'CUP1', 'FLD1', 'GAL1', 'GAL1,10', 'GAL10', 'GAP', 'HIS3', "LAC4 (3')",
        "LAC4 (5')", 'LEU2', 'LYS2', 'MET17', 'PpADE2 HC', 'PpADE2 LC', 'PpTRP2', 'TEF', 'TEF1', 'TPGI', 'TRP1',
        'URA3', 'adh1', 'gpdA', 'nmt1', 'nmt1 P41', 'nmt1 P81', 'rrk1', 'trpC', 'urg1']),
    (YEAST, POL3, [
        'RPR1', 'SNR52']),
    (PLANT, POL2, [
        '35SPPDK', 'Act1', 'CaMV 35S', 'CaMV 35S (enhanced)', 'MAS', 'NOS', 'Ubi', 'minimal CaMV 35S']),
    (PLANT, POL3, [
        'AtU6', 'AtU6-1', 'OsU3']),
]

# (host, names) of pLannotate's terminators.
TERMINATORS = [
    (YEAST, [
        'ADH1', 'ADH2', 'AOX1', 'CYC1', 'PGK1', 'LAC4', 'TEF', 'trpC', 'RPR1', 'SUP4']),
    (PLANT, [
        'E9', 'HSP', 'MAS', 'NOS', 'OCS', 'gene 7']),
    (ANIMAL, [
        'IE1', 'tbb-2']),
    (BACTERIA, [
        'T3Te', 'T7', 'T7Te', 'bacterial', 'fd', 'his operon', 'lambda t0', 'rrnB T1', 'rrnB T2', 'rrnG', 'soxR',
        'tonB', 'λ tL3']),
]

# For the labels people write themselves: (pattern, host, polymerase), the first that matches (as a word) wins.
FAMILIES = [
    (r"\bU6\b|\bH1\b|\b7SK\b|\bdU6", ANIMAL, POL3),
    (r"\b(?:At|Os)U[36]\b", PLANT, POL3),
    (r"\bCeU6\b", ANIMAL, POL3),
    (r"\bSNR52\b|\bRPR1\b", YEAST, POL3),
    (r"\bGAL1|\bGAL10\b|\bTEF1?\b|\bADH[12]?\b|\bCYC1\b|\bGPD\b|\bGAP\b|\bTDH3\b|\bAOX1\b|\bPGK1\b|\bLEU2\b|\bURA3\b|\bHIS3\b|\bTRP1\b",
     YEAST, POL2),
    (r"\b35S\b|\bCaMV\b|\bNOS\b|\bOCS\b|\bMAS\b", PLANT, POL2),
    (r"\bCMV\b|\bSV40\b|(?<![A-Za-z])[mh]?EF-?1|\bCAG\b|\bPGK\b|\bUbC\b|\bRSV\b|\bCaMKII|\bsynapsin|\bhSyn|\bGFAP\b|"
     r"\bpolyhedrin|\bOpIE|\bp10\b|\bgp64\b", ANIMAL, POL2),
]


# Selection genes (docs/checkup_review_tables.md, section 4): only a curated list. Each row is (names matched in the label / gene
# qualifier, product names matched in the product qualifier, the drug, the cells it selects in); the first row that matches wins, so
# the specific rows (kanMX, NeoR/KanR) come before the plain ones. A note is never read, and neither is the word "resistance" or a drug's
# name on its own (the names are gene symbols and enzyme or protein names, plus the one misspelling "Ampicilin" that a file carries): a gene that none of these names calls by its label, gene or product (a product only from its first words) is not found (the checkup then warns that none was
# recognised, which is the cue to look). Auxotrophy genes select in yeast only.
ALL = (BACTERIA, ANIMAL, YEAST, PLANT)
SELECTION = [
    (r"\bkanMX\d*\b", "", "G418", (YEAST, BACTERIA)),
    (r"\bhphMX\d*\b", "", "hygromycin B", (YEAST, BACTERIA)),
    (r"\bnatMX\d*\b|\bNrsR\b|\bNatR\b|\bnat1\b", "", "nourseothricin", (YEAST,)),
    (r"\bAurR\b|\baur1-R\b|\baurA-R\b", "", "aureobasidin A", (YEAST,)),
    (r"\bbleMX\d*\b", "", "phleomycin", (YEAST,)),
    (r"\bpatMX\d*\b", "", "bialaphos", (YEAST,)),
    (r"(?!)", r"\bpyrithiamine\b", "pyrithiamine", (YEAST,)),   # (by product only: the E. coli gene ptrA is protease III)
    (r"\bNeoR\b|\bnptII\b|\bneo\b", r"\bneomycin phospho[- ]?transferase\b", "neomycin, kanamycin, G418", ALL),
    (r"\bBSD\b|\bbsr\b|\bBsdR\b|\bBlastR\b", r"\bblasticidin S[- ]deaminase\b", "blasticidin", (ANIMAL,)),
    (r"\bBleoR\b|\bble\b|\bZeoR\b", "", "bleomycin, phleomycin, zeocin", (BACTERIA, ANIMAL, YEAST)),
    (r"\bHygR\b|\bHygroR\b|\bhph\b|\bhyg\b", r"\bhygromycin(?: B)? phospho[- ]?transferase\b", "hygromycin B", ALL),
    (r"\bPuroR\b|\bpac\b", r"\bpuromycin N-acetyl[- ]?transferase\b", "puromycin", (ANIMAL,)),
    (r"\bBlpR\b|\bbar\b|\bpat\b", "", "bialaphos, phosphinothricin", (PLANT,)),
    (r"\bAmpR\b|\bbla\b|\bblaTEM-?\d*\b|\bApR\b|\bAmpicilin\b", r"\b(?:beta|β)-lactamase\b", "ampicillin", (BACTERIA,)),
    (r"\bKanR\b|\bKmR\b|\bkan\b|\baph\b|\bnptI\b", r"\baminoglycoside\W.{0,12}phospho[- ]?transferase\b", "kanamycin", (BACTERIA,)),
    (r"\bCmR\b|\bCm\(R\)|\bCamR\b|\bcat\b", r"\bchloramphenicol (?:O-)?acetyl[- ]?transferase\b", "chloramphenicol", (BACTERIA,)),
    (r"\bTcR\b|\btetA\b|\btet\(A\)", r"\btetracycline (?:efflux|resistance)(?:/(?:efflux|resistance))? protein\b", "tetracycline", (BACTERIA,)),
    (r"\bSmR\b|\bSpcR\b|\bSpecR\b|\bStrR\b|\baadA\d*\b", r"\bstreptomycin 3(?:''|\")?-adenylyl[- ]?transferase\b", "spectinomycin, streptomycin", (BACTERIA,)),
    (r"\bGmR\b|\bGentR\b|\baacC1\b", "", "gentamicin", (BACTERIA,)),
    (r"(?-i:\bTpR\b)|\bdfrA\d*\b", "", "trimethoprim", (BACTERIA,)),   # (case matters: the E. coli gene tpr is a protamine-like protein)
    (r"\bApmR\b", "", "apramycin", (BACTERIA,)),
    (r"\b(?:URA3|LEU2|HIS3|TRP1|ADE2|LYS2|ARG4|PpADE2|PpHIS4|PpTRP2|his5|ura4)\b", "", "auxotrophy", (YEAST,)),
]
NOT_SELECTION = r"\b(?:SacB|HSV TK|TK|TetR|mEos4[ab]|Peredox|vermilion)\b|DHFR"   # (negative selection, a repressor, a look-alike, a drug-target marker)


def selection(qualifiers):
    """SimpleNamespace(drug, cells) when the CDS with these (key, value) qualifiers is a selection gene: a curated name or alias in its label
    or gene, or a curated product name at the start of its product (see SELECTION: a "metallo-beta-lactamase", or an enzyme with
    several activities, is not one); never from a note, a drug's name or the word "resistance"; else None."""
    named = " ".join(v or "" for k, v in qualifiers if k in ("label", "gene"))
    product = " ".join(v or "" for k, v in qualifiers if k == "product")
    if re.search(NOT_SELECTION, named, re.IGNORECASE):
        return None
    for names, products, drug, cells in SELECTION:
        if re.search(names, named, re.IGNORECASE) or (products and re.match(products, product.strip(), re.IGNORECASE)):
            return SimpleNamespace(drug=drug, cells=cells)
    return None


def placeholder_name(label):
    """True for the name of a CDS that names nothing: empty, or "unkgene", "unknown protein", "hypothetical protein", "orf12", "CDS 1", "Feature 3"."""
    return not label or bool(re.fullmatch(r"unk\w*|(?:unknown|hypothetical|putative)(?: \w+)?|(?:orf|cds|gene|feature|misc[_ ]?feature|protein)[ _-]?\d*", label.strip(), re.IGNORECASE))


def key(label):
    """A label as the tables spell it: lower case, "promoter" / "terminator" left out."""
    return re.sub(r"\s+", " ", re.sub(r"\b(?:promoters?|terminators?)\b|/leader", " ", label or "", flags=re.I)).strip().lower()


_PROMOTER = {key(n): (host, pol) for host, pol, names in PROMOTERS for n in names}
_TERMINATOR = {key(n): host for host, names in TERMINATORS for n in names}


def _promoter_row(label):
    """(host, polymerase) when the name is a table name or a family, else None."""
    if key(label) in _PROMOTER:
        return _PROMOTER[key(label)]
    return next(((host, pol) for pattern, host, pol in FAMILIES if re.search(pattern, label or "", re.IGNORECASE)), None)


def knows_promoter(label):
    """Whether a promoter's name is one promoter_host knows (a table name or a family), not its default of a bacterial promoter."""
    return _promoter_row(label) is not None


def knows_terminator(label):
    """Whether a terminator's name is one terminator_host knows."""
    return key(label) in _TERMINATOR or knows_promoter(label)


def promoter_host(label):
    """(host, polymerase) of a promoter by its name: the cell it works in (BACTERIA when it is not known) and its polymerase."""
    return _promoter_row(label) or (BACTERIA, BACTERIAL)


def terminator_host(label):
    """The cell a terminator works in by its name (BACTERIA when it is not known)."""
    if key(label) in _TERMINATOR:
        return _TERMINATOR[key(label)]
    host, pol = promoter_host(label)   # (a yeast CYC1 or a plant NOS is named like its promoter)
    return host
