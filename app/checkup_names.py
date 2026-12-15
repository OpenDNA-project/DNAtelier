"""Which cell a promoter or terminator works in: the names the Plasmid Checkup knows, classified from the names and
descriptions in pLannotate's database (the lists were reviewed by the maintainer: docs/checkup_review_tables.md). A part is
looked up by its name with the word "promoter" / "terminator" dropped ("CMV promoter" and "CMV" are the same), and, for the
labels people write themselves, by the patterns of FAMILIES. A promoter nobody knows is a bacterial one (the sigma-70
rules are the only ones the checkup can predict)."""
import re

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


def key(label):
    """A label as the tables spell it: lower case, "promoter" / "terminator" left out."""
    return re.sub(r"\s+", " ", re.sub(r"\b(?:promoters?|terminators?)\b|/leader", " ", label or "", flags=re.I)).strip().lower()


_PROMOTER = {key(n): (host, pol) for host, pol, names in PROMOTERS for n in names}
_TERMINATOR = {key(n): host for host, names in TERMINATORS for n in names}


def promoter_host(label):
    """(host, polymerase) of a promoter by its name: the cell it works in (BACTERIA when it is not known) and its polymerase."""
    if key(label) in _PROMOTER:
        return _PROMOTER[key(label)]
    for pattern, host, pol in FAMILIES:
        if re.search(pattern, label or "", re.IGNORECASE):
            return host, pol
    return BACTERIA, BACTERIAL


def terminator_host(label):
    """The cell a terminator works in by its name (BACTERIA when it is not known)."""
    if key(label) in _TERMINATOR:
        return _TERMINATOR[key(label)]
    host, pol = promoter_host(label)   # (a yeast CYC1 or a plant NOS is named like its promoter)
    return host
