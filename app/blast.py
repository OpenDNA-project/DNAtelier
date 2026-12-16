"""Similar proteins by BLAST at EMBL-EBI: the lookup behind the Protein view's "Find Similar Proteins…" and the command line's `match --similar`. No window code.

Unlike the exact match (uniprot_match: only a checksum leaves the computer), **the protein sequence itself is sent** to EMBL-EBI's BLAST service
(www.ebi.ac.uk/Tools/services/rest/ncbiblast), with a contact **email address**, which EBI requires with every job (the user's setting, or `--email`).
One submission, a question "is it done?" every `POLL` seconds, then the results (JSON); `search` runs in the caller's worker thread and can be cancelled.
A pick is kept on the CDS as `/inference="similar to AA sequence:UniProtKB:ACCESSION"`, never as a UniProt db_xref, which says "is" where this says
"resembles". The network call is `structure.fetch` (replaced in the tests).
"""
import json
import re
import time
from dataclasses import dataclass
from urllib.parse import urlencode

import structure
import tool_settings
from structure import StructureError
from uniprot_match import Entry, readable

EBI = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast/"
PROGRAM, DATABASE = "blastp", "uniprotkb_swissprot"
SHOWN = 10          # hits kept for the user to read
EXPECT = "1e-3"     # e-value limit of the search (EBI accepts a fixed list): a weaker hit is noise, not a relative
POLL = 5            # seconds between two questions "is it done?" (EBI: a few seconds at least)
MAX_WAIT = 600      # seconds after which the search is given up (it usually takes under half a minute)
STEP = 0.25         # a wait is made of steps this long, so that Cancel acts at once
PREFIX = "similar to AA sequence:UniProtKB:"
TOOL = "Similar proteins"
tool_settings.register(TOOL, [
    tool_settings.Param("email", "Contact email address", "",
                        tip="EMBL-EBI's BLAST service requires an email address with every search (it is used only to contact you if a search misbehaves). "
                            "Used by Find Similar Proteins… in the Protein view and by match --similar; asked for the first time you search."),
])
tool_settings.PAGE_OF[TOOL] = "Protein"
NOTICE = ("The protein SEQUENCE (not a checksum) and your contact email address (EBI requires one) are sent to EMBL-EBI's BLAST service (www.ebi.ac.uk). "
          "Nothing is sent until you press the button. The search usually takes under a minute, in the background.")
SENDS = ("the protein sequence itself (not a checksum) and a contact email address (EBI requires one) to EMBL-EBI's BLAST service (www.ebi.ac.uk)")


@dataclass
class Hit(Entry):
    """One Swiss-Prot protein that resembles the query: an `Entry` (always reviewed) with BLAST's figures. Never stored as `xref`: a hit is
    similar, not identical, and goes to the CDS as `inference`."""
    identity: float = 0.0   # % of the aligned positions that are the same (of the best alignment)
    coverage: float = 0.0   # % of the query inside an alignment with the hit
    evalue: float = 0.0     # the chance of a hit this good by luck: the smaller, the better
    bits: float = 0.0

    @property
    def inference(self):
        return PREFIX + self.accession

    @property
    def evalue_text(self):
        return "0.0" if self.evalue == 0 else f"{self.evalue:.0e}"


def email_problem(email):
    """Why `email` cannot be sent as the contact address, or ''."""
    return "" if re.fullmatch(r"[^@\s]+@[^@\s.]+(\.[^@\s.]+)+", email.strip()) else "EBI's BLAST service needs a contact email address (name@example.org)."


def contact():
    """The saved contact email address ('' when there is none yet)."""
    return str(tool_settings.value(TOOL, "email")).strip()


def _call(path, data=None):
    """One request to EBI (`data`: the fields of a POST); the answer text."""
    try:
        return structure.fetch(EBI + path, urlencode(data).encode() if data else None, None, 60).decode("utf-8", "replace").strip()
    except StructureError as e:
        if re.search(r"answered (429|5\d\d)", str(e)):
            raise StructureError(f"{e} The BLAST service is busy: try again in a few minutes.") from None
        raise


def submit(protein, email):
    """The job id of the search of `protein` (clean: see uniprot_match.protein_problem) with contact address `email`."""
    problem = email_problem(email)
    if problem:
        raise StructureError(problem)
    job = _call("run", {"email": email.strip(), "program": PROGRAM, "stype": "protein", "database": DATABASE, "sequence": protein,
                        "alignments": SHOWN, "scores": SHOWN, "exp": EXPECT})
    if not re.fullmatch(r"ncbiblast-\S+", job):
        raise StructureError("The BLAST service did not accept the search (it may be busy): try again in a few minutes.")
    return job


def _spans(hsps):
    """The positions of the query that lie in any of `hsps` (hsp_query_from..hsp_query_to, 1-based), counted once."""
    covered = set()
    for h in hsps:
        covered.update(range(h["hsp_query_from"], h["hsp_query_to"] + 1))
    return len(covered)


def parse(reply):
    """The `Hit`s of EBI's JSON answer, the best first, at most `SHOWN`. StructureError when it is not understood."""
    try:
        found = json.loads(reply)
        length, out = found["query_len"], []
        for h in found.get("hits", []):
            best = max(h["hit_hsps"], key=lambda x: x["hsp_bit_score"])
            name = h.get("hit_uni_de") or h["hit_desc"].split(" OS=")[0]
            out.append(Hit(h["hit_acc"], readable(name), h.get("hit_uni_os") or h.get("hit_os", ""), True, entry_name=h.get("hit_id", ""),
                           length=h.get("hit_len", 0), identity=float(best["hsp_identity"]), coverage=min(100.0, 100 * _spans(h["hit_hsps"]) / length),
                           evalue=min(x["hsp_expect"] for x in h["hit_hsps"]), bits=best["hsp_bit_score"]))
    except (ValueError, KeyError, IndexError, TypeError, ZeroDivisionError):
        raise StructureError("The BLAST service's answer was not understood.") from None
    return sorted(out, key=lambda x: (x.evalue, -x.bits, x.accession))[:SHOWN]


def _wait(seconds, cancelled):
    """Sleep `seconds` in short steps; False when `cancelled()` became true meanwhile."""
    for _ in range(round(seconds / STEP)):
        if cancelled and cancelled():
            return False
        time.sleep(STEP)
    return not (cancelled and cancelled())


def search(protein, email, progress=None, cancelled=None, poll=POLL):
    """The `Hit`s of `protein` (see `parse`; [] when BLAST finds none), or None when `cancelled()` became true. `email`: the contact address EBI
    requires. `progress(text)` says what is happening (for a window). `poll`: seconds between two questions. StructureError when EBI cannot be reached,
    is busy, fails, or has not answered after `MAX_WAIT` seconds."""
    def say(text):
        if progress:
            progress(text)
    job = submit(protein, email)
    say(f"Sent to the EBI BLAST service (job {job}); waiting for the search to run…")
    waited, began = 0, time.monotonic()   # (`waited` counts the pauses: the limit; the text shows the real time)
    while True:
        if not _wait(poll, cancelled):
            return None
        waited += poll
        state = _call(f"status/{job}")
        if state == "FINISHED":
            break
        if state not in ("RUNNING", "QUEUED", "PENDING"):
            raise StructureError("The BLAST service " + ("failed to run the search." if state in ("FAILED", "ERROR") else "no longer knows the search (its results expired)."))
        if waited >= MAX_WAIT:
            raise StructureError(f"The BLAST service has not finished after {MAX_WAIT // 60} minutes: it is busy, try again later.")
        say(f"The BLAST service is still searching… ({round(time.monotonic() - began)} s)")
    say("Reading the results…")
    return parse(_call(f"result/{job}/json"))


def change(feature, hit):
    """The edit (`Document.edit_features`) that stores `hit` on CDS `feature` in place of an earlier note of the same kind (one similar protein is kept):
    one undo step in the window, a new file for the command line."""
    kept = [q for q in feature.qualifiers if not (q[0] == "inference" and q[1].startswith(PREFIX))]
    return [(feature.index, (feature.kind, feature.location, kept + [("inference", hit.inference)]))]
