"""Exact UniProt match of a CDS's protein, by sequence checksum: the lookup behind the Protein view's "Match to UniProt" button (and,
the command line's `match`). No window code.

Flow: the protein (from the start to the first stop, stop removed, upper case) is hashed with MD5 and searched in UniParc by checksum
(`checksum:<MD5>`): UniParc has no sequence search, so the checksum is the only exact-sequence key and **the sequence never leaves the
computer**. The answer is zero or one UniParc record; the active UniProtKB entries of that record are then listed with a UniProtKB search on
its identifier (reviewed ones first). `choose` applies the selection rule: one entry, store it; several, the reviewed ones first; more than
one reviewed, the one whose organism is the file's; otherwise the user picks. The match is kept on the CDS as a db_xref
(`UniProtKB/Swiss-Prot:<accession>` or `UniProtKB/TrEMBL:<accession>`), which `structure.accession_of` reads.
The network call is `structure.fetch` (replaced in the tests), so a lookup runs in a worker thread of the caller.
"""
import hashlib
import json
import re
import time
from collections import Counter
from dataclasses import dataclass, field
from urllib.parse import quote

import structure
from structure import StructureError

UNIPARC = "https://rest.uniprot.org/uniparc/search"
UNIPROTKB = "https://rest.uniprot.org/uniprotkb/search"
FIELDS = "accession,id,reviewed,protein_name,organism_name,gene_names,length"
LISTED = 100            # entries of one lookup kept for the user to choose among (UniProt may hold more)
PAUSE = 0.5             # seconds between two requests of a batch
NOTICE = ("Only the MD5 checksum of each protein (32 letters and digits: not the sequence itself) is sent, to UniProt (rest.uniprot.org). "
          "Nothing else leaves your computer, and nothing is sent until you press the button.")


@dataclass
class Entry:
    """One active UniProtKB entry: `name` is the protein's recommended (or submitted) name in readable words (see `readable`)."""
    accession: str
    name: str
    organism: str
    reviewed: bool
    entry_name: str = ""    # UniProt's mnemonic (BLAT_ECOLX)
    gene: str = ""          # the first gene name (bla)
    length: int = 0         # amino acids

    @property
    def xref(self):
        return f"UniProtKB/{'Swiss-Prot' if self.reviewed else 'TrEMBL'}:{self.accession}"

    @property
    def status(self):
        return "Swiss-Prot, reviewed" if self.reviewed else "TrEMBL, not reviewed"

    @property
    def url(self):
        return f"https://www.uniprot.org/uniprotkb/{self.accession}/entry"

    @property
    def species(self):
        """The organism without its strain in brackets ("Escherichia fergusonii (strain ATCC 35469 / DSM 13698)" -> "Escherichia fergusonii")."""
        return re.sub(r"\s*\(.*\)\s*$", "", self.organism) or self.organism


@dataclass
class Match:
    """What the lookup of one protein gave. status: matched (`entry` is to be stored), choose (`entries` to pick from), none (no
    exact match), obsolete (known to UniParc, to no active UniProtKB entry), skipped (not searched: `reason`), linked (the CDS has
    a UniProt db_xref already: `reason` is its accession)."""
    status: str
    entry: Entry = None
    entries: list = field(default_factory=list)
    reason: str = ""

    def outcome(self):
        """What happened to the CDS, as a short sentence for a table."""
        if self.status == "matched":
            return "Stored"
        if self.status == "choose":
            return "Not stored: several identical entries, none chosen"
        if self.status == "none":
            return "Not stored: no exact match in UniProt"
        if self.status == "obsolete":
            return "Not stored: only an obsolete record (no active entry)"
        if self.status == "skipped":
            return f"Skipped: {self.reason}"
        return "Kept: it already has a UniProt cross-reference"

    def describe(self):
        if self.status == "matched":
            return f"{self.entry.xref} ({self.entry.name or 'no name'}, {self.entry.organism or 'no organism'})"
        if self.status == "choose":
            return f"{len(self.entries)} identical entries: choose one"
        if self.status == "none":
            return "no exact match"
        if self.status == "obsolete":
            return "known to UniParc, but to no active UniProtKB entry (an obsolete record)"
        if self.status == "skipped":
            return f"skipped: {self.reason}"
        return f"already linked to UniProt ({self.reason})"


@dataclass
class Target:
    """A CDS to match: its protein, or the reason it is not searched (`reason`), or the UniProt accession it already has (`linked`)."""
    feature: object
    protein: str = ""
    reason: str = ""
    linked: str = ""


def checksum(protein):
    """The MD5 UniParc searches by: of the upper-case amino acids, in capitals."""
    return hashlib.md5(protein.upper().encode()).hexdigest().upper()


def protein_problem(protein):
    """Why `protein` (a translation, its final stop already removed) is not searched, or ''."""
    if not protein:
        return "no amino acids"
    if "*" in protein:
        return "an internal stop codon"
    try:
        structure.clean(protein)
    except StructureError:
        return "unknown residues (" + ", ".join(sorted(set(protein) - structure.AMINO)) + ")"
    return ""


def query(doc, f):
    """(the protein of CDS `f`, its final stop removed; the reason it is not searched, or '')."""
    from exports import protein_of   # here: exports imports the views
    try:
        protein = protein_of(doc, f)
    except Exception as e:   # a CDS the view cannot show must not stop a batch
        return "", f"it cannot be translated ({e})"
    return protein, protein_problem(protein)


def targets(doc, features):
    """A `Target` for each CDS of `features`, in order."""
    out = []
    for f in features:
        linked = structure.accession_of(f.qualifiers)
        out.append(Target(f, linked=linked) if linked else Target(f, *query(doc, f)))
    return out


def source_organism(doc):
    """The organism the file's source feature names, or ''."""
    for f in doc.features():
        if f.kind == "source":
            for key, value in f.qualifiers:
                if key == "organism" and value:
                    return value
    return ""


def readable(name):
    """A protein name in readable words: underscores and doubled spaces gone, no trailing punctuation, a capital first letter
    ("beta-lactamase" -> "Beta-lactamase"); '' stays ''."""
    text = " ".join(name.replace("_", " ").split()).strip(" ;,.:")
    return text[:1].upper() + text[1:]


def species(name):
    """The first two words of an organism's name without the parenthesised part, in lower case ("Escherichia coli (strain K12)" and
    "Escherichia coli str. K-12 substr. MG1655" are both "escherichia coli")."""
    words = "".join(" " if c in "()" else c for c in name.lower()).split()
    return " ".join(words[:2])


def same_organism(entry, organism):
    """The entry's organism is the file's (same genus and species)."""
    return bool(organism) and species(entry.organism) == species(organism)


def ordered(entries, organism=""):
    """`entries` for a list the user reads: reviewed first, then those of the file's organism, then by accession."""
    return sorted(entries, key=lambda e: (not e.reviewed, not same_organism(e, organism), e.accession))


def choose(entries, organism=""):
    """Apply the selection rule to the active `entries` of a UniParc record: a `Match`."""
    if len(entries) == 1:
        return Match("matched", entries[0])
    reviewed = [e for e in entries if e.reviewed]
    if len(reviewed) == 1:
        return Match("matched", reviewed[0])
    pool = reviewed or entries
    same = [e for e in reviewed if organism and species(e.organism) == species(organism)]
    if len(same) == 1:
        return Match("matched", same[0])
    return Match("choose", entries=pool)


def _search(url, query, **params):
    reply = structure.fetch(url + "?" + "&".join(f"{k}={quote(str(v), safe=':,')}" for k, v in {"query": query, **params, "format": "json"}.items()))
    try:
        return json.loads(reply)["results"]
    except (ValueError, KeyError, TypeError):
        raise StructureError("UniProt's answer was not understood.") from None


def _entries(upi, reviewed_only):
    query = f"uniparc:{upi}" + (" AND reviewed:true" if reviewed_only else "")
    out = []
    try:
        for r in _search(UNIPROTKB, query, fields=FIELDS, size=LISTED):
            kind = r.get("entryType", "")
            if kind.startswith("Inactive"):
                continue
            names = r.get("proteinDescription", {})
            full = (names.get("recommendedName") or (names.get("submissionNames") or [{}])[0]).get("fullName", {})
            genes = [g.get("geneName", {}).get("value") or next(iter((g.get("orfNames") or g.get("orderedLocusNames") or [{}])), {}).get("value")
                     for g in r.get("genes", [])]
            out.append(Entry(r["primaryAccession"], readable(full.get("value", "")), r.get("organism", {}).get("scientificName", ""),
                             kind.startswith("UniProtKB reviewed"), r.get("uniProtkbId", ""), " ".join(next((g for g in genes if g), "").split()),
                             r.get("sequence", {}).get("length", 0)))
    except (KeyError, AttributeError, TypeError):
        raise StructureError("UniProt's answer was not understood.") from None
    return out


def lookup(protein, organism="", wait=0):
    """The `Match` of `protein` (clean, see protein_problem); `organism` is the file's. `wait`: seconds before each request after the first.
    StructureError when UniProt cannot be reached or answers badly."""
    found = _search(UNIPARC, f"checksum:{checksum(protein)}", fields="upi", size=1)
    if not found:
        return Match("none")
    upi = found[0]["uniParcId"]
    time.sleep(wait)
    entries = _entries(upi, True)
    if not entries:   # no reviewed entry: every active one (the first LISTED)
        time.sleep(wait)
        entries = _entries(upi, False)
    return choose(entries, organism) if entries else Match("obsolete")


def run(items, organism="", progress=None, cancelled=None, wait=PAUSE):
    """The `Match` of each `Target` of `items`, in order (a protein met twice is asked once); the skipped and the linked ones are not
    sent. `progress(done, total)` is called before each request; `cancelled()` true stops it: None is returned. StructureError as lookup."""
    todo = sum(1 for t in items if t.protein and not t.reason and not t.linked)
    out, seen, done = [], {}, 0
    for t in items:
        if t.linked:
            out.append(Match("linked", reason=t.linked))
        elif t.reason or not t.protein:
            out.append(Match("skipped", reason=t.reason))
        else:
            if t.protein not in seen:
                if cancelled and cancelled():
                    return None
                if progress:
                    progress(done, todo)
                if seen:
                    time.sleep(wait)
                seen[t.protein] = lookup(t.protein, organism, wait)
            done += 1
            out.append(seen[t.protein])
    return out


def summary(matches):
    """"12 matched, 3 to choose, 5 with no exact match, 2 skipped" for the `Match`es of a batch (a part with none is left out)."""
    n = Counter(m.status for m in matches)
    parts = [(n["matched"], "matched"), (n["choose"], "to choose"), (n["none"], "with no exact match"),
             (n["obsolete"], "known only as obsolete records"), (n["skipped"], "skipped"), (n["linked"], "already linked to UniProt")]
    return ", ".join(f"{k} {text}" for k, text in parts if k) or "nothing to match"


def sentences(matches):
    """What a batch did, in plain sentences (one per kind of outcome that occurred), for the `Match`es of its CDS."""
    n = Counter(m.status for m in matches)

    def say(kind, one, many):
        return f"{n[kind]} CDS " + (one if n[kind] == 1 else many) if n[kind] else None
    texts = [say("matched", "matched exactly one UniProt entry and its cross-reference was stored.",
                 "matched exactly one UniProt entry each and their cross-references were stored."),
             say("choose", "has several identical entries and none was chosen, so nothing was stored for it.",
                 "have several identical entries and none was chosen, so nothing was stored for them."),
             say("none", "has no exact match in UniProt.", "have no exact match in UniProt."),
             say("obsolete", "matches only an obsolete record: UniParc knows the sequence but no active UniProtKB entry has it.",
                 "match only obsolete records: UniParc knows the sequences but no active UniProtKB entry has them."),
             say("skipped", "was skipped because its translation cannot be searched (the table says why).",
                 "were skipped because their translation cannot be searched (the table says why)."),
             say("linked", "already had a UniProt cross-reference and was left as it is.",
                 "already had a UniProt cross-reference and were left as they are.")]
    return [t for t in texts if t] or ["There was nothing to match."]


def with_xref(qualifiers, entry):
    """`qualifiers` of a CDS with the db_xref of `entry` added."""
    return list(qualifiers) + [("db_xref", entry.xref)]


def changes(rows):
    """The edit (`Document.edit_features`: [(feature index, (kind, location, qualifiers))]) that stores the entry of each matched
    (Target, Match) of `rows`: what the window makes one undo step and the command writes to a new file."""
    return [(t.feature.index, (t.feature.kind, t.feature.location, with_xref(t.feature.qualifiers, m.entry))) for t, m in rows if m.status == "matched"]
