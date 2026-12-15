"""Domains of a protein, from UniProt and Pfam: the lookup behind the Protein view's "Domains…" button and the command line's `domains`,
the mapping of amino-acid ranges to DNA, the bars both views draw, and the way a written domain is stored in a GenBank file. No window code.

Data (both public, fetched by the UniProt accession only: the sequence is never sent):
* UniProt (rest.uniprot.org): the entry's typed features (`UNIPROT_TYPES`: domain, repeat, zinc finger, DNA binding, motif, signal and transit
  peptides, transmembrane regions; not region, coiled coil, compositional bias or single-residue sites) and its reference sequence.
* Pfam through InterPro (www.ebi.ac.uk/interpro): the Pfam entries of the protein of the types domain, repeat and motif (not family: a
  family covers the whole protein), on the UniProt numbering.
The UniProt reference sequence is lined up with the CDS's protein (`structure.similarity`, the logic used for PDB chains): the same protein
keeps its numbering; a typed accession that is not an exact match is mapped residue by residue, with its identity said and a warning when low.
Answers are kept `CACHE_DAYS` days in the `domains` folder of the local data folder.

A domain (`Domain`) lies on the amino acids of one CDS. `codon_places` gives the bases of each codon of a CDS (a join, the strand, the origin
of a circle are handled there and nowhere else), `bars` turns domains into bars (lane, first and last amino acid, and the DNA
runs they cover) so both views draw from one answer.

How a written domain is stored (so any GenBank reader accepts it): a `misc_feature` over the codons of the domain, on the CDS's strand,
joined where the CDS is, with
    /label="Beta-lactamase enzyme family"
    /note="Pfam domain PF13354, amino acids 33-286 of CDS bla; data from Pfam, through InterPro"                (plain words)
    /db_xref="PFAM:PF13354"  /db_xref="InterPro:IPR045155"                                                      (standard)
    /DNAtelier_domain="source=Pfam;acc=PF13354;type=domain;aa=33-286;cds=bla"                                   (for this program)
Other programs show an ordinary annotated feature; this program draws it as a domain (`feature_domain`). Like the guide sites' qualifier,
`DOMAIN_KEY` is left out of the NCBI feature table and the GFF3 (exports.py).
"""
import json
import re
import time
from dataclasses import dataclass, field, replace
from difflib import SequenceMatcher
from html import escape

import genetic_code
import structure
import tool_settings
import units
from storage import local_dir
from structure import StructureError

TOOL = "Domains"
SOURCES = ("UniProt", "Pfam")
tool_settings.register(TOOL, [
    tool_settings.Param("uniprot", "UniProt domains", True,
                        tip="Fetch (and show) the domains UniProt lists for the protein: domain, repeat, zinc finger, DNA binding, motif, signal and transit "
                            "peptide, transmembrane regions. Used by Domains… in the Protein view and by the domains command."),
    tool_settings.Param("pfam", "Pfam domains", True,
                        tip="Fetch (and show) the Pfam domains, repeats and motifs that InterPro lists for the protein (families are left out)."),
])
tool_settings.PAGE_OF[TOOL] = "Protein"
KEY = {"UniProt": "uniprot", "Pfam": "pfam"}      # source -> its setting

DOMAIN_KEY = "DNAtelier_domain"                   # the program-specific qualifier of a written domain (like cut_sites.CAS9_KEY)
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/{}.json?fields=accession,id,sequence,ft_domain,ft_repeat,ft_zn_fing,ft_dna_bind,ft_motif,ft_signal,ft_transit,ft_transmem"
INTERPRO_URL = "https://www.ebi.ac.uk/interpro/api/entry/pfam/protein/uniprot/{}?page_size=200"
UNIPROT_TYPES = {"Domain": "domain", "Repeat": "repeat", "Zinc finger": "zinc finger", "DNA binding": "DNA binding", "Motif": "motif",
                 "Signal": "signal peptide", "Transit peptide": "transit peptide", "Transmembrane": "transmembrane"}   # UniProt's name -> ours
PFAM_TYPES = ("domain", "repeat", "motif")
# These types are named by their kind: UniProt's description ("Helical") says how, not what.
NAMED_BY_TYPE = {"signal peptide", "transit peptide", "transmembrane"}
COLORS = {"UniProt": "#2E9E8F", "Pfam": "#8F6FC4"}   # by source: mid tones, readable in both themes (the text colour follows the fill), apart from the CDS orange
CACHE_DAYS = 30
LOW_IDENTITY = 0.9      # below this a typed accession is not the CDS's protein: the PDB search's own limit
NOTICE = ("Only the UniProt accession {accession} (not the sequence) is sent: to UniProt (rest.uniprot.org){pfam}. Answers are kept {days} days on "
          "this computer.")
TIP = ("Fetch the domains of this protein from UniProt and Pfam (see Settings > Protein). Pressing the button sends only the UniProt accession of "
       "the CDS (its db_xref; not the sequence) to UniProt (rest.uniprot.org) and, for Pfam, to InterPro (www.ebi.ac.uk/interpro). With no accession, "
       "the exact match runs first: it sends only the MD5 checksum of the protein. Answers are kept {days} days on this computer. To use another "
       "entry, put its accession in the CDS's db_xref.").format(days=CACHE_DAYS)


@dataclass
class Domain:
    """One domain on the amino acids of a CDS: `start` to `end` (1-based, inclusive, on the CDS's protein, the first residue is 1).
    `accession` is the Pfam accession, or the UniProt entry's for a UniProt feature; `cds` the label of the CDS of a written one."""
    name: str
    source: str
    accession: str
    type: str
    start: int
    end: int
    xref: str = ""          # the InterPro entry that integrates a Pfam one (IPR045155)
    detail: str = ""        # what UniProt says of the feature besides its name
    cds: str = ""
    written: bool = False   # a feature of the file (else a fetched preview)

    @property
    def key(self):
        """What makes two domains the same (a fetched one that is in the file as a feature is not shown twice)."""
        return self.source, self.accession, self.type, self.start, self.end

    @property
    def what(self):
        return f"{self.source} {self.type}"

    @property
    def length(self):
        return self.end - self.start + 1

    @property
    def url(self):
        if self.source == "Pfam":
            return f"https://www.ebi.ac.uk/interpro/entry/pfam/{self.accession}/"
        return f"https://www.uniprot.org/uniprotkb/{self.accession}/entry"


@dataclass
class Found:
    """What one lookup gave: the `domains` (on the CDS's protein), the entry they come from, and how well its sequence matches the protein."""
    accession: str
    domains: list = field(default_factory=list)
    entry: str = ""             # UniProt's entry name (BLAT_ECOLX)
    identity: float = 1.0       # of the entry's sequence against the protein (1: the same protein)
    covered: float = 1.0
    warnings: list = field(default_factory=list)
    cached: bool = True         # every answer came from the cache


@dataclass
class Preview:
    """The domains fetched for the CDS of a label and not written to the file (held by the editor, see Editor.domain_previews): `protein` is what they
    were fetched for; once the CDS's protein is another they are hidden."""
    protein: str
    domains: list


# ---- settings ------------------------------------------------------------------------------------------------------------------------


def enabled():
    """The sources switched on in Settings, in SOURCES' order."""
    return [s for s in SOURCES if tool_settings.value(TOOL, KEY[s])]


def notice(accession, sources):
    """What a fetch of `sources` sends (the accession only), to which services."""
    return NOTICE.format(accession=accession, days=CACHE_DAYS, pfam=" and to the EBI's InterPro (www.ebi.ac.uk/interpro, for Pfam)"
                         if "Pfam" in sources else "")


# ---- the answers of the services -----------------------------------------------------------------------------------------------------


def valid_accession(text):
    """The UniProt accession `text` names (capitals, trimmed); StructureError when it is not one."""
    acc = text.strip().upper()
    if not re.fullmatch(r"[A-Z0-9]{6,10}", acc):
        raise StructureError("A UniProt accession is 6 to 10 letters and digits (such as P62593).")
    return acc


def _bad(service):
    raise StructureError(f"{service}'s answer was not understood.") from None


def parse_uniprot(text):
    """(entry name, the entry's sequence, [Domain]) of UniProt's answer for one entry (the amino-acid ranges are the entry's own)."""
    try:
        data = json.loads(text)
        entry, sequence, found = data["uniProtkbId"], data["sequence"]["value"], []
        for f in data.get("features", []):
            kind = UNIPROT_TYPES.get(f["type"])
            start, end = f["location"]["start"].get("value"), f["location"]["end"].get("value")
            if kind is None or not start or not end:   # (a type left out, or a position UniProt does not know)
                continue
            detail = " ".join((f.get("description") or "").split())
            name = detail if detail and detail != "Approximate" and kind not in NAMED_BY_TYPE else kind.capitalize()
            found.append(Domain(name, "UniProt", data["primaryAccession"], kind, int(start), int(end), detail=detail if detail != name else ""))
        return entry, sequence, found
    except (ValueError, KeyError, TypeError, AttributeError):
        _bad("UniProt")


def parse_interpro(text):
    """[Domain] of InterPro's answer for the Pfam entries of one protein (empty text: InterPro has none); on the UniProt entry's numbering."""
    if not text.strip():
        return []
    try:
        found = []
        for r in json.loads(text)["results"]:
            meta = r["metadata"]
            if meta["type"] not in PFAM_TYPES:
                continue
            for p in r["proteins"]:
                for place in p["entry_protein_locations"]:
                    ends = [(int(x["start"]), int(x["end"])) for x in place["fragments"]]   # (a domain in pieces: one range from the first to the last)
                    found.append(Domain(meta["name"], "Pfam", meta["accession"], meta["type"], min(s for s, _ in ends), max(e for _, e in ends),
                                        xref=meta.get("integrated") or ""))
        return found
    except (ValueError, KeyError, TypeError, AttributeError):
        _bad("InterPro")


def now():
    """The time as the cache reads it (one place, so a test can move it)."""
    return time.time()


def cache_dir():
    """The folder of the cached answers."""
    path = local_dir() / "domains"
    path.mkdir(exist_ok=True)
    return path


def _cached_answer(kind, accession, url, parse):
    """(the service's answer, from the cache?) for `accession`: the cache when it holds one newer than CACHE_DAYS, else the service (the
    answer is kept once it parses). `parse` checks an answer."""
    path = cache_dir() / f"{kind}_{accession}.json"
    try:
        kept = json.loads(path.read_text(encoding="utf-8"))
        if now() - kept["time"] < CACHE_DAYS * 86400:
            parse(kept["reply"])
            return kept["reply"], True
    except (OSError, ValueError, KeyError, TypeError, StructureError):
        pass
    reply = structure.fetch(url.format(accession)).decode("utf-8", "replace")
    parse(reply)
    try:
        path.write_text(json.dumps({"time": now(), "reply": reply}), encoding="utf-8")
    except OSError:   # a cache that cannot be written is only slower
        pass
    return reply, False


def position_map(reference, protein):
    """{position in `reference` (1-based): position in `protein`} of the residues the two sequences share a place for (identical or
    replaced one for one); None when they are the same sequence (every position keeps its number)."""
    if reference == protein:
        return None
    places = {}
    for op, a1, a2, b1, b2 in SequenceMatcher(None, reference, protein, autojunk=False).get_opcodes():
        if op == "equal" or (op == "replace" and a2 - a1 == b2 - b1):
            places.update({a1 + k + 1: b1 + k + 1 for k in range(a2 - a1)})
    return places


def on_protein(domain, places, length):
    """`domain` on the protein's own numbering (a copy), or None when none of its residues is in the protein."""
    if places is None:
        mapped = [domain.start, domain.end] if domain.start <= length else []
    else:
        mapped = [places[p] for p in range(domain.start, domain.end + 1) if p in places]
    if not mapped:
        return None
    return replace(domain, start=min(mapped), end=min(max(mapped), length))


def find(protein, accession, sources=None):
    """The `Found` domains of the amino acids `protein` (a CDS's, up to its first stop) from the UniProt entry `accession`, in `sources`
    (default: those switched on in Settings). StructureError when a service cannot be reached or answers badly: nothing is partly returned."""
    acc = valid_accession(accession)
    sources = enabled() if sources is None else list(sources)
    if not sources:
        raise StructureError("Both sources of domains (UniProt, Pfam) are switched off in Settings > Protein.")
    reply, cached = _cached_answer("uniprot", acc, UNIPROT_URL, parse_uniprot)   # (always asked: its sequence gives the numbering)
    entry, reference, features = parse_uniprot(reply)
    domains = features if "UniProt" in sources else []
    if "Pfam" in sources:
        reply, kept = _cached_answer("interpro", acc, INTERPRO_URL, parse_interpro)
        domains, cached = domains + parse_interpro(reply), cached and kept
    found = Found(acc, entry=entry, cached=cached)
    places = position_map(reference, protein)
    if places is not None:
        found.identity, found.covered = structure.similarity(protein, reference)
        low = found.identity < LOW_IDENTITY or found.covered < 0.5
        found.warnings.append(f"{acc} ({entry}) is not {'this protein' if low else 'exactly this protein'}: {found.identity:.0%} identical over "
                              f"{found.covered:.0%} of it. Its domains are placed where the sequences line up" + ("; check them before relying on them." if low else "."))
    mapped = [on_protein(d, places, len(protein)) for d in domains]
    dropped = sum(d is None for d in mapped)
    if dropped:
        found.warnings.append(f"{dropped} domain{'s' if dropped > 1 else ''} of {acc} lie{'' if dropped > 1 else 's'} outside this protein and "
                              f"{'were' if dropped > 1 else 'was'} left out.")
    found.domains = sorted((d for d in mapped if d), key=lambda d: (d.start, -d.end, d.source, d.accession))
    return found


# ---- from amino acids to DNA ---------------------------------------------------------------------------------------------------------


def codon_places(spans, strand, frame=0):
    """[(base, base, base)] of each codon of a CDS in reading order: `spans` its parts as `units.spans` gives them (a part across the origin of
    a circle goes on past the length), `strand` its strand, `frame` the bases before the first codon (/codon_start - 1). The one place a join,
    the strand and the origin are dealt with; bases are not reduced modulo the length."""
    positions = [p for s, e in spans for p in range(s, e)]
    if strand < 0:
        positions.reverse()
    return [tuple(positions[i:i + 3]) for i in range(frame, len(positions) - 2, 3)]


def places_of(doc, f):
    """codon_places of CDS feature `f` of `doc`, read the way its annotation says."""
    return codon_places(units.spans(f, doc.length, doc.circular), f.strand, genetic_code.cds_plan(doc, f).frame)


def runs_of(places, first, last, length=0):
    """[(start, end)] (0-based, end excluded, in sequence order: past `length` across the origin of a circle, never starting past it) of the
    bases of amino acids `first` to `last` (0-based, inclusive) of a CDS whose codons are `places`: one run for a CDS in one piece, several
    for a join."""
    cells = sorted(p for cod in places[first:last + 1] for p in cod)
    out = []
    for p in cells:
        if out and out[-1][1] == p:
            out[-1][1] = p + 1
        else:
            out.append([p, p + 1])
    return [(s - length, e - length) if length and s >= length else (s, e) for s, e in out]


@dataclass
class Bar:
    """One domain as it is drawn: in `lane` (0 is the first), over amino acids `first` to `last` (0-based, inclusive), `runs` the bases."""
    domain: Domain
    lane: int
    first: int
    last: int
    runs: list
    strand: int


def bars(domains, places, strand, length=0):
    """The `Bar`s of `domains` on a CDS whose codons are `places` (see codon_places) of a sequence of `length` bases: each domain cut to the
    protein, overlapping ones in extra lanes (the first lane that is free where it starts), longer ones first among those that start together."""
    out, lane_ends = [], []
    for d in sorted(domains, key=lambda d: (d.start, -d.end)):
        first, last = d.start - 1, min(d.end, len(places)) - 1
        if first < 0 or last < first:
            continue
        lane = next((i for i, end in enumerate(lane_ends) if end < first), None)
        if lane is None:
            lane_ends.append(last)
            lane = len(lane_ends) - 1
        else:
            lane_ends[lane] = last
        out.append(Bar(d, lane, first, last, runs_of(places, first, last, length), strand))
    return out


def lane_count(bar_list):
    """How many lanes the bars of `bars` fill."""
    return 1 + max((b.lane for b in bar_list), default=-1)


# ---- the file: a written domain ------------------------------------------------------------------------------------------------------


def _word(text):
    """`text` as one word of a qualifier value (no quotes, semicolons or spaces: a GenBank writer breaks a line at a space)."""
    return re.sub(r"[\s;\"]+", "_", str(text))


def qualifier_value(d, cds=""):
    """The value of the /DNAtelier_domain qualifier: what is needed to draw the domain again, `key=value` pairs."""
    return f"source={d.source};acc={_word(d.accession)};type={_word(d.type)};aa={d.start}-{d.end}" + (f";cds={_word(cds)}" if cds else "")


def parse_qualifier(value):
    """{source, acc, type, start, end, cds (a word, see _word)} a /DNAtelier_domain value says, or None if it is not a usable one (damaged by hand)."""
    try:
        d = dict(part.split("=", 1) for part in (value or "").split(";"))
        start, end = (int(x) for x in d["aa"].split("-"))
        if d["source"] not in SOURCES or not d["acc"] or start < 1 or end < start:
            return None
        return {"source": d["source"], "acc": d["acc"], "type": d.get("type", "domain").replace("_", " "), "start": start, "end": end,
                "cds": d.get("cds", "")}   # (the CDS's label as `_word` wrote it: compare with _word(label), never turn "_" back into spaces: a label may hold one)
    except (KeyError, ValueError):
        return None


def qualifiers(d, cds=""):
    """The qualifiers of the feature that writes domain `d` of the CDS labelled `cds`."""
    note = f"{d.source} {d.type} {d.accession}, amino acids {d.start}-{d.end}" + (f" of CDS {cds}" if cds else "") + (f" ({d.detail})" if d.detail else "")
    note += "; data from UniProt" if d.source == "UniProt" else "; data from Pfam, through InterPro"
    out = [("label", d.name), ("note", note)]
    if d.source == "Pfam":
        out.append(("db_xref", f"PFAM:{d.accession}"))   # (INSDC's name for it: the submission tools know PFAM, not Pfam)
        if d.xref:
            out.append(("db_xref", f"InterPro:{d.xref}"))
    return out + [(DOMAIN_KEY, qualifier_value(d, cds))]


def location(runs, strand, length):
    """GenBank location text of `runs` (see runs_of; a run may go on past `length`: it is cut at the origin of a circle)."""
    parts = []
    for s, e in runs:
        parts += [(s, length), (0, e - length)] if e > length else [(s, e)]
    text = ",".join(f"{s + 1}..{e}" for s, e in parts)
    text = f"join({text})" if len(parts) > 1 else text
    return f"complement({text})" if strand < 0 else text


def features_of(bar_list, cds, length):
    """[(kind, location, qualifiers)] that write `bar_list` (the bars of one CDS, labelled `cds`) as features (Document.add_features)."""
    return [("misc_feature", location(b.runs, b.strand, length), qualifiers(b.domain, cds)) for b in bar_list]


def overlay_of(bar_list, cds):
    """[(kind, spans, strand, qualifiers)] for Editor.set_overlay: the same features, shown without being added."""
    return [("misc_feature", b.runs, b.strand, qualifiers(b.domain, cds)) for b in bar_list]


def said_by(f):
    """What the /DNAtelier_domain qualifier of feature `f` says (see parse_qualifier), or None when it is not a domain."""
    return parse_qualifier(next((v for k, v in f.qualifiers if k == DOMAIN_KEY), None))


def feature_domain(f, places, length, cds=""):
    """The written `Domain` a feature of the file holds, when it is one lying on the CDS whose codons are `places` (in a sequence of `length`
    bases) and that is labelled `cds`
    (a domain says which CDS it is of: another one's is not this one's); else None. The amino acids are read from the bases the feature
    covers, so an edit that moves the CDS keeps the domain right."""
    said = said_by(f)
    if said is None or (said["cds"] and cds and said["cds"] != _word(cds)):
        return None
    index = {p % length: k for k, cod in enumerate(places) for p in cod}   # (a part across the origin goes on past the length: read modulo it)
    covered = {index[p] for s, e in units.pieces(f, length, True) for p in range(s, e) if p in index}
    if not covered:
        return None
    xref = next((v.split(":", 1)[1] for k, v in f.qualifiers if k == "db_xref" and v.startswith("InterPro:")), "")
    return Domain(f.label, said["source"], said["acc"], said["type"], min(covered) + 1, max(covered) + 1, xref=xref, cds=cds, written=True)


def written_on(features, f, places, length, cds=""):
    """The written `Domain`s of `features` that lie on CDS `f` (see feature_domain)."""
    return [d for g in features if g.index != f.index and (d := feature_domain(g, places, length, cds))]


def new_domains(domains, written):
    """The `domains` that are not among the `written` ones (a fetched one that is in the file as a feature already is not shown twice)."""
    known = {d.key for d in written}
    return [d for d in domains if d.key not in known]


def nothing_new(found, fresh, sources):
    """The sentence that says why a lookup `found` leaves nothing to show when `fresh` (its domains not in the file yet) is empty, else ''."""
    if not found.domains:
        return f"{found.accession} has no domain of the sources used ({' and '.join(sources)})."
    return "" if fresh else "Every domain listed is in the file as a feature already: nothing new."


def sends_text(accession, sources, matched):
    """What a lookup sends, for the command line's answer: the accession (after a match by checksum, when `matched`), or only the checksum."""
    first = "First only the MD5 checksum of the protein (32 letters and digits, not the sequence), to UniProt (rest.uniprot.org), to find its entry. Then: "
    return (first if matched else "") + (notice(accession, sources) if accession else "only the MD5 checksum of the protein, to UniProt (rest.uniprot.org)")


def of_cds(features, f, places, length, protein, previews, cds=""):
    """(domains, stale) to show for CDS `f` of a sequence of `length` bases whose codons are `places` and whose protein (up to the first stop) is `protein`: the written ones
    (the features of `features` that are domains lying on it), then the preview of `previews` ({CDS label: Preview}) without those already
    written; `stale` is True when a preview was fetched for this CDS and its protein is not the one shown any more (hidden: it would be wrong)."""
    written = written_on(features, f, places, length, cds)
    preview = previews.get(f.label)
    stale = preview is not None and preview.protein != protein
    on = enabled()
    fresh = [] if preview is None or stale else new_domains([d for d in preview.domains if d.source in on], written)
    return written + fresh, stale


def feature_tip(f):
    """The tooltip (rich text) of a feature that is a domain, else None."""
    said = said_by(f)
    if said is None:
        return None
    xrefs = [v for k, v in f.qualifiers if k == "db_xref"]
    temporary = getattr(f, "temporary", False)
    lines = [f"<b>{escape(f.label)}</b> &nbsp;<i>{escape(said['source'])} {escape(said['type'])}</i>",
             f"{escape(said['acc'])}" + (f" · {escape(', '.join(xrefs))}" if xrefs else ""),
             f"amino acids {said['start']:,}–{said['end']:,} ({said['end'] - said['start'] + 1:,} aa)" + (f" of CDS {escape(said['cds'])}" if said["cds"] else "")]
    if temporary:
        lines.append("<i>Fetched, not in the file yet (Add Domains as Features in the Protein view)</i>")
    return "<br>".join(lines)


def domain_tip(d):
    """The tooltip (rich text) of a domain bar of the Protein view."""
    lines = [f"<b>{escape(d.name)}</b> &nbsp;<i>{escape(d.what)}</i>",
             escape(d.accession) + (f" · InterPro {escape(d.xref)}" if d.xref else ""),
             f"amino acids {d.start:,}–{d.end:,} ({d.length:,} aa)"]
    if d.detail:
        lines.append(escape(d.detail))
    lines.append("In the file as a feature" if d.written else "<i>Fetched, not in the file yet</i>")
    return "<br>".join(lines)


def rows(domains):
    """The domains as the command prints them (plain values)."""
    return [{"name": d.name, "source": d.source, "type": d.type, "accession": d.accession, "interpro": d.xref or None, "start": d.start, "end": d.end,
             "url": d.url, **({"detail": d.detail} if d.detail else {})} for d in domains]
