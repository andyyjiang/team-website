"""How official mpstruc writes a listing's bibliography, learned from the official listings.

    python -m mpstruc.field_rules build              # -> field_rules.json (counts and decisions)
    python -m mpstruc.field_rules refresh [--guard]  # rebuild; a decision changes only if the guard allows it
    python -m mpstruc.field_rules score [--split train|heldout|guard] [--json]
                                                      # draft bibliographies vs official ones

The draft's bibliography (listing.build) is written from the PDB's primary citation.
Official mpstruc writes it as PubMed does: the NLM journal abbreviation ('Proc Natl Acad
Sci U S A', not the PDB's 'Proc.Natl.Acad.Sci.USA'), PubMed's issue (the PDB has none),
volume, pages ('157-167.e5', not '157'), publication year, author list and title, with
PubMed's '(x)' sub/superscript marks dropped ('K(+)' -> 'K+', 'Na(V)1.5' -> 'NaV1.5').

What this module learns, per paper (one count per DOI / PubMed ID, not per entry), on
official entries of papers from SINCE_YEAR on, without

* the 150 entries of listing_eval's guard sample and their related structures,
* the blind rounds' held-out (test) structures (data/learning/blind.jsonl), and
* the structures and papers of the learning dataset's held-out weeks (pairs.jsonl,
  split.json cut-off),

is, for every bibliography field, how often the PDB's value and how often PubMed's
value equal the official text. A field is taken from PubMed (`usePubmed`) when PubMed
was right in at least MIN_RATE of at least MIN_N papers and more often than the PDB.
Also learned: which kinds of PubMed '(x)' marks curators drop from titles
(`titleMarks`), what they do with PubMed's 'Pt 6' issues (`issuePart`), and, for a
draft whose paper has no PubMed record yet, the official journal name per PDB journal
abbreviation (`journals`, kept when seen for >= 2 papers with >= MIN_RATE agreeing).

`apply` (called by automation.add_listings) looks the drafts' papers up in PubMed (by
PubMed ID, or by DOI when the PDB has no PubMed ID yet; cached, never fails a run) and
rewrites the draft bibliographies with the learned decisions. `refresh` (weekly job)
re-counts on the growing official copy; when a decision would change, the guard sample's
bibliographies are scored with the old and the new table and the new one is kept only
when no field gets worse. Otherwise, or when PubMed cannot be reached, the saved
decisions stay.
"""
from __future__ import annotations

import argparse
import functools
import html
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

from .report import ROOT

RULES_PATH = ROOT / "field_rules.json"
SITE_JSON = ROOT.parent / "data" / "mpstruc.json"
LEARN = ROOT.parent / "data" / "learning"
SINCE_YEAR = "2023"
MIN_N = 30
MIN_RATE = 0.6
FIELDS = ("authors", "title", "journal", "year", "volume", "issue", "pages")
ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
RECORD_AGE_S = 7 * 86400     # a record without volume / issue / pages yet is fetched again after a week
DOI_MISS_RETRY_S = 6 * 86400  # a DOI not in PubMed yet is looked for again by next week's run

# PDB expression hosts that name no species: an expression vector, a class or a genus. Curators
# write the cells the vector was used in ('Mammalian expression vector ...-pcDNA3.1' -> 'HEK293
# cells'); which organism each kind stands for is learned (`hostClasses`).
HOST_CLASSES = {
    "mammalian": re.compile(r"^mammal", re.I),                      # Mammalia, Mammalian expression vector ...
    "insect": re.compile(r"^(?:baculovir|insect\b)|^spodoptera\b(?!\s+frugiperda\b)", re.I),
    "eukaryote": re.compile(r"^eukaryot", re.I),                    # Eukaryota, Eukaryota sp.
}
HOST_SINCE = 2020
MIN_HOST = 5

# PubMed's '(x)' marks for a sub- or superscript in a title, by kind.
MARKS = {
    "charge": r"[+-]|\d{1,2}[+-]",                       # K(+), Ca(2+), Cl(-), HCO(3)(-)
    "number": r"\d{1,2}(?:/\d{1,2})?",                    # PIP(2), b(6)f, F(1)Fo, Galpha(12/13)
    "mixed": r"\d{1,2}[A-Za-z\u03b1-\u03c9]{1,2}",          # A(2A), 5-HT(1A)R, F(2alpha)
    "letters": r"(?!s\))(?![IVX]+\))[A-Za-z]{1,4}\d?|[IVX]{1,4}(?=\)\d)",  # Na(V)1.5, K(Ca), G(i1); not '(s)'
    "roman": r"[IVX]{1,4}(?!\)\d)",                       # Fe(II), complex(I): a roman numeral, no digit after
}
MARK_RE = {k: re.compile(rf"(?<=[A-Za-z0-9\]\)\u0391-\u03c9])\(({v})\)") for k, v in MARKS.items()}


# ---------------------------------------------------------------- the table

def _path(path: str | Path | None = None) -> Path:
    return Path(path or os.environ.get("MPSTRUC_FIELD_RULES") or RULES_PATH)


@functools.lru_cache(maxsize=4)
def _load(path: str) -> dict:
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def load(path: str | Path | None = None) -> dict:
    return _load(str(_path(path)))


def write(table: dict, path: Path | None = None) -> None:
    path = path or RULES_PATH
    path.write_text(json.dumps(table, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    _load.cache_clear()


def decisions(table: dict) -> dict:
    """The parts of the table that change drafts (what refresh compares)."""
    return {"usePubmed": table.get("usePubmed") or {}, "titleMarks": table.get("titleMarks") or {},
            "issuePart": table.get("issuePart"), "journals": table.get("journals") or {},
            "hostClasses": table.get("hostClasses") or {}, "pageRanges": table.get("pageRanges")}


# ---------------------------------------------------------------- formatting

def norm(s: str | None) -> str:
    """Compare as text: entities resolved ('&ouml;' = 'ö', '&amp;' = '&'), spaces collapsed."""
    s = html.unescape(html.unescape(s or ""))
    return re.sub(r"\s+", " ", s.replace(" ", " ").replace(" ", " ").replace("\xa0", " ")).strip()


def authors_text(names: list[str] | None) -> str | None:
    """['Kallure GS', 'Pal K', 'Chowdhury S'] -> 'Kallure GS, Pal K, & Chowdhury S' (mpstruc style)."""
    names = [n.strip() for n in names or [] if n and n.strip()]
    if not names:
        return None
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + ", & " + names[-1]


def title_text(title: str | None, marks: dict | None = None) -> str | None:
    """PubMed's title with the '(x)' marks of the kinds curators drop written plainly."""
    if not title:
        return title
    for kind, rx in MARK_RE.items():
        if (marks or {}).get(kind) == "drop":
            title = rx.sub(r"\1", title)
    return title


def issue_text(issue: str | None, part: str | None) -> str | None:
    if issue and part == "number":
        m = re.fullmatch(r"Pt\s+(\S+)", issue.strip())
        if m:
            return m.group(1)
    return issue or None


def pages_text(pages: str | None, ranges: str | None) -> str | None:
    """PubMed shortens a page range ('1318-20', '1898-903'); written in full ('1318-1320')
    when the table learned that curators do (`pageRanges` = 'full')."""
    m = re.fullmatch(r"(\d+)-(\d+)", (pages or "").strip())
    if ranges == "full" and m and len(m.group(2)) < len(m.group(1)):
        a, b = m.groups()
        return f"{a}-{a[:len(a) - len(b)]}{b}"
    return pages or None


def journal_text(pdb_journal: str | None, journals: dict | None) -> str | None:
    """A PDB journal abbreviation as official mpstruc writes the journal (learned table)."""
    if not pdb_journal:
        return pdb_journal
    return (journals or {}).get(pdb_journal, pdb_journal)


def host_class(host: str | None) -> str | None:
    """The kind of a PDB expression host that names no species ('mammalian', 'insect', ...)."""
    h = (host or "").strip()
    return next((k for k, rx in HOST_CLASSES.items() if rx.search(h)), None)


def host_organism(host: str | None, table: dict | None = None) -> str | None:
    """The organism curators take such a host for (learned), else None: the host stays as it is."""
    k = host_class(host)
    if not k:
        return None
    table = table if table is not None else load()
    return (table.get("hostClasses") or {}).get(k)


def trim(rec: dict | None) -> dict | None:
    """The parts of a PubMed esummary record a bibliography needs."""
    if not rec or rec.get("error") or not rec.get("uid"):
        return None
    doi = next((a.get("value") for a in rec.get("articleids") or [] if a.get("idtype") == "doi"), None)
    return {"pmid": str(rec["uid"]), "source": rec.get("source") or None,
            "year": (rec.get("pubdate") or "")[:4] or None,
            "authors": [a.get("name") for a in rec.get("authors") or []
                        if a.get("name") and a.get("authtype", "Author") == "Author"],
            "title": rec.get("title") or None, "volume": rec.get("volume") or None,
            "issue": rec.get("issue") or None, "pages": rec.get("pages") or None, "doi": doi}


def pubmed_fields(rec: dict | None, table: dict | None = None) -> dict:
    """Bibliography fields (plain text) as PubMed gives them, written with the learned conventions."""
    if not rec:
        return {}
    table = table if table is not None else load()
    return {"authors": authors_text(rec.get("authors")),
            "title": title_text(rec.get("title"), table.get("titleMarks")),
            "journal": rec.get("source"), "year": rec.get("year"), "volume": rec.get("volume"),
            "issue": issue_text(rec.get("issue"), table.get("issuePart")),
            "pages": pages_text(rec.get("pages"), table.get("pageRanges"))}


def merge(bib: dict | None, rec: dict | None, table: dict | None = None) -> dict:
    """A draft bibliography (raw markup, as listing.build writes it) with the fields the
    table takes from PubMed replaced by PubMed's, and the journal name of a paper PubMed
    does not have yet mapped with the learned table. Fields PubMed leaves empty keep the PDB's."""
    table = table if table is not None else load()
    out = dict(bib or {})
    use = table.get("usePubmed") or {}
    pm = pubmed_fields(rec, table)
    for f in FIELDS:
        v = pm.get(f)
        if use.get(f) and v:
            out[f] = html.escape(v, quote=False) if f in ("authors", "title", "journal") else v
    if not (use.get("journal") and pm.get("journal")) and out.get("journal"):
        out["journal"] = html.escape(journal_text(html.unescape(out["journal"]), table.get("journals")), quote=False)
    if rec:
        out["pubMedId"] = out.get("pubMedId") or rec.get("pmid")
        out["doi"] = out.get("doi") or rec.get("doi")
    return out


# ---------------------------------------------------------------- PubMed (cached; never raises)

def _cache_dir() -> Path:
    from .rcsb import CACHE_DIR
    return CACHE_DIR


def _post(url: str, data: dict, timeout: int = 60) -> dict:
    body = urllib.parse.urlencode(data).encode()
    req = urllib.request.Request(url, data=body, headers={"User-Agent": "mpstruc-curation-tool"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.load(r)
        except Exception:
            if attempt == 2:
                raise
            time.sleep(2 ** (attempt + 1))
    return {}


def records(pmids: list[str], fetch: bool = True, batch: int = 200) -> dict[str, dict | None]:
    """{pmid: trimmed PubMed record or None}. Cached in pubmed_records.json; a record that
    still lacks volume, issue or pages is fetched again after RECORD_AGE_S. A failed
    fetch keeps what the cache has."""
    path = _cache_dir() / "pubmed_records.json"
    try:
        cache = json.loads(path.read_text()) if path.exists() else {}
    except (OSError, ValueError):
        cache = {}
    now = time.time()
    want = sorted({str(p).strip() for p in pmids if p and str(p).strip().isdigit() and int(p) > 0})

    def stale(p: str) -> bool:
        hit = cache.get(p)
        if not hit:
            return True
        rec = hit.get("rec")
        complete = rec and rec.get("volume") and rec.get("issue") and rec.get("pages")
        return not complete and now - hit.get("at", 0) > RECORD_AGE_S

    todo = [p for p in want if stale(p)] if fetch else []
    changed = False
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        try:
            res = _post(ESUMMARY, {"db": "pubmed", "retmode": "json", "id": ",".join(chunk)}).get("result") or {}
        except Exception as err:
            print(f"field_rules: PubMed not reached ({err}); cached records only", file=sys.stderr)
            break
        for p in chunk:
            cache[p] = {"rec": trim(res.get(p)), "at": now}
        changed = True
        time.sleep(0.4)  # NCBI allows 3 requests/s without an API key
    if changed:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(cache))
    return {p: (cache.get(p) or {}).get("rec") for p in want}


def pmids_for_dois(dois: list[str], fetch: bool = True, batch: int = 40) -> dict[str, str | None]:
    """{doi: PubMed ID} for papers the PDB gives a DOI but no PubMed ID yet (the PDB fills
    PubMed IDs in late). Cached in pubmed_dois.json; a miss is looked for again after
    DOI_MISS_RETRY_S."""
    path = _cache_dir() / "pubmed_dois.json"
    try:
        cache = json.loads(path.read_text()) if path.exists() else {}
    except (OSError, ValueError):
        cache = {}
    now = time.time()
    want = sorted({d.strip().lower() for d in dois if d and d.strip()})
    todo = [d for d in want if d not in cache or (not cache[d].get("pmid") and now - cache[d].get("at", 0) > DOI_MISS_RETRY_S)]
    todo = todo if fetch else []
    changed = False
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        try:
            term = " OR ".join(f'"{d}"[doi]' for d in chunk)
            ids = (_post(ESEARCH, {"db": "pubmed", "retmode": "json", "retmax": 200, "term": term})
                   .get("esearchresult") or {}).get("idlist") or []
            recs = records(ids) if ids else {}
        except Exception as err:
            print(f"field_rules: PubMed not reached ({err}); cached DOIs only", file=sys.stderr)
            break
        by_doi = {(r.get("doi") or "").lower(): p for p, r in recs.items() if r and r.get("doi")}
        for d in chunk:
            cache[d] = {"pmid": by_doi.get(d), "at": now}
        changed = True
        time.sleep(0.4)
    if changed:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(cache))
    return {d: (cache.get(d) or {}).get("pmid") for d in want}


def apply(props: list[dict], fetch: bool | None = None, table: dict | None = None) -> int:
    """Rewrite the drafts' bibliographies (p['mp']['bibliography']) with PubMed's fields
    as learned. Returns how many drafts were changed. Never raises: without PubMed the
    PDB's citation stays (with the learned journal names)."""
    if fetch is None:
        fetch = os.environ.get("MPSTRUC_PUBMED", "1") != "0"
    table = table if table is not None else load()
    try:
        bibs = [(p, (p.get("mp") or {}).get("bibliography")) for p in props]
        bibs = [(p, b) for p, b in bibs if b]
        missing = [b.get("doi") for _, b in bibs if not b.get("pubMedId") and b.get("doi")]
        found = pmids_for_dois(missing, fetch=fetch) if missing else {}
        pm = {id(b): b.get("pubMedId") or found.get((b.get("doi") or "").strip().lower()) for _, b in bibs}
        recs = records([x for x in pm.values() if x], fetch=fetch)
        n = 0
        for p, b in bibs:
            new = merge(b, recs.get(str(pm[id(b)] or "")), table)
            if new != b:
                p["mp"]["bibliography"] = new
                n += 1
        return n
    except Exception as err:  # a draft without the PubMed fields is still a draft
        print(f"field_rules: bibliographies left as the PDB gives them ({err})", file=sys.stderr)
        return 0


# ---------------------------------------------------------------- learning

def excluded(doc: dict, learn: Path = LEARN) -> dict[str, set[str]]:
    """PDB IDs (and held-out papers' DOIs) the counts must not see."""
    guard = set()
    try:
        guard = set(json.loads((ROOT / "guard_sample.json").read_text(encoding="utf-8")).get("pdbs") or [])
    except (OSError, ValueError):
        pass
    for e in _entries(doc):
        if e.get("pdb", "").upper() in guard:
            guard |= {r.upper() for r in e.get("rel") or []}
    test, held = set(), set()
    try:
        for line in (learn / "blind.jsonl").read_text(encoding="utf-8").splitlines():
            r = json.loads(line)
            if r.get("split") == "heldout":
                test.add(r["pdb"].upper())
    except (OSError, ValueError):
        pass
    try:
        from .learnset import split_of
        cut = json.loads((learn / "split.json").read_text(encoding="utf-8")).get("cutoff")
        for line in (learn / "pairs.jsonl").read_text(encoding="utf-8").splitlines():
            r = json.loads(line)
            if r.get("type") in ("pair", "miss", "change") and split_of(r.get("snapshot"), cut) == "heldout":
                held.add(r["pdb"].upper())
                held |= {x.upper() for x in ((r.get("official") or {}).get("related") or [])}
    except (OSError, ValueError, ImportError):
        pass
    dois = {(_bib(e).get("doi") or "").lower() for e in _entries(doc) if e.get("pdb", "").upper() in held} - {""}
    return {"guard": guard, "blindTest": test, "heldout": held, "heldoutPapers": dois}


def _entries(doc: dict):
    for g in doc.get("groups") or []:
        for sg in g.get("subgroups") or []:
            for p in sg.get("parents") or []:
                yield p
                yield from p.get("d") or []


def _bib(e: dict) -> dict:
    """An entry's primary bibliography in the site JSON, with the XML's field names."""
    b = (e.get("bib") or [{}])[0] or {}
    return {"authors": b.get("authors"), "title": b.get("title"), "journal": b.get("journal"), "year": b.get("year"),
            "volume": b.get("volume"), "issue": b.get("issue"), "pages": b.get("pages"), "doi": b.get("doi"),
            "pubMedId": b.get("pmid")}


def pdb_fields(det: dict | None) -> dict:
    """The bibliography listing.build writes from the PDB's primary citation (plain text)."""
    from .listing import _authors
    cit = (det or {}).get("rcsb_primary_citation") or {}
    if not cit:
        return {}
    pages = "-".join(dict.fromkeys(p for p in (cit.get("page_first"), cit.get("page_last")) if p)) or None
    j = cit.get("journal_abbrev")
    return {"authors": _authors(cit.get("rcsb_authors")), "title": cit.get("title"),
            "journal": j if j and j != "To Be Published" else None,
            "year": str(cit["year"]) if cit.get("year") else None, "volume": cit.get("journal_volume"),
            "issue": cit.get("journal_issue"), "pages": pages}


def papers(doc: dict, skip: dict[str, set[str]], since: str = SINCE_YEAR) -> list[dict]:
    """One official bibliography per paper (keyed by DOI, else PubMed ID), with the PDB IDs listed for it."""
    out: dict[str, dict] = {}
    held = set().union(skip.get("guard", set()), skip.get("blindTest", set()), skip.get("heldout", set()))
    for e in _entries(doc):
        pdb = (e.get("pdb") or "").upper()
        b = _bib(e)
        if pdb in held or not (b.get("year") or "") >= since:
            continue
        key = (b.get("doi") or "").lower() or (b.get("pubMedId") or "")
        if not key or key in skip.get("heldoutPapers", set()):
            continue
        out.setdefault(key, {"bib": b, "pdbs": []})["pdbs"].append(pdb)
    return [out[k] for k in sorted(out)]


def count(items: list[dict]) -> dict:
    """items: [{"bib": official, "pdb": PDB fields, "rec": trimmed PubMed record or None}]."""
    fields = {f: Counter() for f in FIELDS}
    marks = {k: Counter() for k in MARKS}
    part = Counter()
    ranges = Counter()
    jmap: dict[str, Counter] = defaultdict(Counter)
    for it in items:
        off, pdbf, rec = it["bib"], it.get("pdb") or {}, it.get("rec")
        raw = pubmed_fields(rec, {"titleMarks": {}, "issuePart": None, "pageRanges": None}) if rec else {}
        for f in FIELDS:
            o = norm(off.get(f))
            if not o:
                continue
            c = fields[f]
            c["n"] += 1
            c["pdb"] += norm(pdbf.get(f)) == o
            if rec:
                c["withRecord"] += 1
                c["pubmed"] += norm(raw.get(f)) == o
                c["pdbWithRecord"] += norm(pdbf.get(f)) == o
        if rec and rec.get("title") and off.get("title"):
            o, t = norm(off["title"]), rec["title"]
            kinds = [k for k, rx in MARK_RE.items() if rx.search(t)]
            fits = []  # the sets of kinds whose marks, dropped, make PubMed's title the official one
            for mask in range(1 << len(kinds)):
                drop = {k for i, k in enumerate(kinds) if mask >> i & 1}
                if norm(title_text(t, {k: "drop" for k in drop})) == o:
                    fits.append(drop)
            for k in kinds:
                marks[k]["n"] += 1
                if fits and all(k in d for d in fits):
                    marks[k]["drop"] += 1
                elif fits and all(k not in d for d in fits):
                    marks[k]["keep"] += 1
        if rec and rec.get("issue") and re.fullmatch(r"Pt\s+\S+", rec["issue"].strip()) and off.get("issue"):
            o = norm(off["issue"])
            part["n"] += 1
            part["asPubmed"] += o == norm(rec["issue"])
            part["number"] += o == rec["issue"].split()[-1]
        if rec and off.get("pages"):
            m = re.fullmatch(r"(\d+)-(\d+)", (rec.get("pages") or "").strip())
            if m and len(m.group(2)) < len(m.group(1)):
                ranges["n"] += 1
                ranges["full"] += norm(off["pages"]) == pages_text(rec["pages"], "full")
                ranges["asPubmed"] += norm(off["pages"]) == rec["pages"].strip()
        if pdbf.get("journal") and off.get("journal"):
            jmap[pdbf["journal"]][norm(off["journal"])] += 1
    return {"fields": {f: dict(c) for f, c in fields.items()}, "titleMarks": {k: dict(c) for k, c in marks.items()},
            "issuePart": dict(part), "pageRanges": dict(ranges),
            "journalCounts": {j: dict(c) for j, c in jmap.items()}}


def decide(counts: dict) -> dict:
    use = {}
    for f, c in counts["fields"].items():
        n = c.get("withRecord", 0)
        use[f] = bool(n >= MIN_N and c.get("pubmed", 0) >= MIN_RATE * n and c.get("pubmed", 0) > c.get("pdbWithRecord", 0))
    marks = {}
    for k, c in counts["titleMarks"].items():
        d, kp = c.get("drop", 0), c.get("keep", 0)
        marks[k] = "drop" if d + kp >= 5 and d >= MIN_RATE * (d + kp) else "keep"
    p = counts["issuePart"]
    part = "number" if p.get("n", 0) >= 3 and p.get("number", 0) >= MIN_RATE * p["n"] else None
    journals = {}
    for j, c in sorted(counts["journalCounts"].items()):
        tot = sum(c.values())
        best, k = max(c.items(), key=lambda x: (x[1], x[0]))
        if tot >= 2 and k >= MIN_RATE * tot and best != j:
            journals[j] = best
    r = counts.get("pageRanges") or {}
    ranges = "full" if r.get("n", 0) >= 3 and r.get("full", 0) >= MIN_RATE * r["n"] else None
    return {"usePubmed": use, "titleMarks": marks, "issuePart": part, "journals": journals, "pageRanges": ranges}


def first_host(det: dict | None) -> tuple[str | None, str | None]:
    """(PDB host, source organism) of the first protein entity that has a host."""
    for x in (det or {}).get("polymer_entities") or []:
        hs = [o.get("ncbi_scientific_name") for o in x.get("rcsb_entity_host_organism") or [] if o.get("ncbi_scientific_name")]
        if hs:
            ss = [o.get("ncbi_scientific_name") for o in x.get("rcsb_entity_source_organism") or []
                  if o.get("ncbi_scientific_name")]
            return hs[0], (ss[0] if ss else None)
    return None, None


def count_hosts(items: list[dict]) -> dict:
    """items: [{"host": PDB host, "official": official host text}] -> per host kind, the
    official organisms (template_rules.organism_key; '' for a blank host) and their spellings."""
    from .template_rules import organism_key, _plain
    out: dict[str, dict] = {}
    for it in items:
        k = host_class(it.get("host"))
        if not k:
            continue
        rec = out.setdefault(k, {"papers": 0, "organisms": Counter(), "forms": Counter()})
        rec["papers"] += 1
        off = _plain(it.get("official"))
        rec["organisms"][organism_key(off) if off else ""] += 1
        if off:
            rec["forms"][off] += 1
    return {k: {"papers": v["papers"], "organisms": dict(v["organisms"].most_common()),
                "forms": dict(v["forms"].most_common(8))} for k, v in sorted(out.items())}


def decide_hosts(counts: dict) -> dict:
    """{host kind: organism} for kinds seen in >= MIN_HOST papers whose official host was
    one organism in >= MIN_RATE of them."""
    from .template_rules import CELL_LINES, organism_key
    out = {}
    for k, c in counts.items():
        n = c["papers"]
        orgs = {o: m for o, m in c["organisms"].items() if o}
        if n < MIN_HOST or not orgs:
            continue
        best, m = max(orgs.items(), key=lambda x: (x[1], x[0]))
        if m < MIN_RATE * n:
            continue
        # the organism's name: a full binomial among the spellings, else the cell line's organism
        name = next((f for f in c["forms"] if organism_key(f) == best and re.fullmatch(r"[A-Z][a-z]+ [a-z]+", f)), None)
        name = name or next((o.capitalize() for o in CELL_LINES.values() if organism_key(o) == best), None)
        if name:
            out[k] = name
    return out


def host_items(doc: dict, skip: dict) -> list[dict]:
    """One (PDB host, official host) per paper of HOST_SINCE on (first listed entry)."""
    from . import rcsb
    held = set().union(skip.get("guard", set()), skip.get("blindTest", set()), skip.get("heldout", set()))
    first: dict[str, dict] = {}
    for e in _entries(doc):
        pdb = (e.get("pdb") or "").upper()
        b = _bib(e)
        key = (b.get("doi") or "").lower() or b.get("pubMedId") or pdb
        if pdb in held or (e.get("year") or 0) < HOST_SINCE or key in skip.get("heldoutPapers", set()):
            continue
        first.setdefault(key, e)
    det = rcsb.entry_details(sorted({e["pdb"].upper() for e in first.values()})) if first else {}
    return [{"host": first_host(det.get(e["pdb"].upper()))[0], "official": e.get("host")} for e in first.values()]


def gather(doc: dict, skip: dict, fetch: bool = True) -> list[dict]:
    """The learning items: official bibliography, PDB citation and PubMed record per paper."""
    from . import rcsb
    ps = papers(doc, skip)
    det = rcsb.entry_details(sorted({x["pdbs"][0] for x in ps})) if ps else {}
    return items_for([(x["pdbs"][0], x["bib"]) for x in ps], det, fetch)


def production_pmid(det: dict | None, found: dict) -> str | None:
    """The PubMed ID `apply` can use for a draft: the PDB citation's own, else the one PubMed
    gives for the PDB citation's DOI. Never the official mpstruc PubMed ID (that is the answer)."""
    cit = (det or {}).get("rcsb_primary_citation") or {}
    pm = cit.get("pdbx_database_id_PubMed")
    try:
        if pm and int(pm) > 0:
            return str(int(pm))
    except (TypeError, ValueError):
        pass
    doi = str(cit.get("pdbx_database_id_DOI") or "").strip().lower()
    return found.get(doi) if doi else None


def items_for(rows: list[tuple[str, dict]], det: dict, fetch: bool = True) -> list[dict]:
    """Scoring / learning items (official bibliography, PDB citation, PubMed record), the record
    looked up the way production does (production_pmid)."""
    no_pm = [str(((det.get(p) or {}).get("rcsb_primary_citation") or {}).get("pdbx_database_id_DOI") or "")
             for p, _ in rows if not production_pmid(det.get(p), {})]
    no_pm = [d for d in no_pm if d]
    found = pmids_for_dois(no_pm, fetch=fetch) if no_pm else {}
    pm = {p: production_pmid(det.get(p), found) for p, _ in rows}
    recs = records([x for x in pm.values() if x], fetch=fetch)
    return [{"bib": b, "pdb": pdb_fields(det.get(p)), "rec": recs.get(str(pm[p] or ""))} for p, b in rows]


def build(doc: dict | None = None, learn: Path = LEARN, fetch: bool = True, items: list[dict] | None = None,
          hosts: list[dict] | None = None) -> dict:
    doc = doc if doc is not None else json.loads(SITE_JSON.read_text(encoding="utf-8"))
    skip = excluded(doc, learn)
    items = items if items is not None else gather(doc, skip, fetch)
    counts = count(items)
    hc = count_hosts(hosts if hosts is not None else host_items(doc, skip))
    meta = doc.get("meta") or {}
    return {
        "about": "Learned by `python -m mpstruc.field_rules build` (see mpstruc/field_rules.py). Counts only, one per "
                 f"paper: official mpstruc bibliographies of papers from {SINCE_YEAR} on, without the guard sample "
                 "(+ related), the blind test split and the learning dataset's held-out weeks and papers, against "
                 "the PDB's primary citation and PubMed's record. A field comes from PubMed when PubMed matched in "
                 f">= {MIN_RATE:.0%} of >= {MIN_N} papers and more often than the PDB.",
        "source": {"lastEdit": meta.get("lastEdit"), "papers": len(items),
                   "withRecord": sum(1 for x in items if x.get("rec"))},
        "excluded": {k: len(v) for k, v in skip.items()},
        "counts": {**{k: v for k, v in counts.items() if k != "journalCounts"}, "hostClasses": hc},
        **decide(counts),
        "hostClasses": decide_hosts(hc),
    }


# ---------------------------------------------------------------- scoring and the guard

def score(items: list[dict], table: dict) -> dict:
    """Per field: official bibliographies matched by the PDB citation alone (before) and by
    the draft as `merge` writes it with `table` (after)."""
    out = {f: {"n": 0, "pdb": 0, "draft": 0, "blankPdbFilled": 0, "blankDraftFilled": 0} for f in FIELDS}
    for it in items:
        listing_bib = {f: (html.escape(v, quote=False) if v and f in ("authors", "title", "journal") else v)
                       for f, v in (it.get("pdb") or {}).items()}
        got = merge(listing_bib, it.get("rec"), table)
        for f in FIELDS:
            o = norm(it["bib"].get(f))
            if not o:  # official left it blank: count drafts that fill it anyway
                out[f]["blankPdbFilled"] += bool(norm(listing_bib.get(f)))
                out[f]["blankDraftFilled"] += bool(norm(got.get(f)))
                continue
            out[f]["n"] += 1
            out[f]["pdb"] += norm(listing_bib.get(f)) == o
            out[f]["draft"] += norm(got.get(f)) == o
    return out


def guard_items(doc: dict | None = None, fetch: bool = True) -> list[dict]:
    """The guard sample's papers (listing_eval's 150 entries; never counted by `build`)."""
    from . import rcsb
    doc = doc if doc is not None else json.loads(SITE_JSON.read_text(encoding="utf-8"))
    try:
        guard = set(json.loads((ROOT / "guard_sample.json").read_text(encoding="utf-8")).get("pdbs") or [])
    except (OSError, ValueError):
        return []
    seen, rows = set(), []
    for e in _entries(doc):
        pdb = (e.get("pdb") or "").upper()
        b = _bib(e)
        key = (b.get("doi") or "").lower() or b.get("pubMedId")
        if pdb in guard and key and key not in seen:
            seen.add(key)
            rows.append((pdb, b))
    det = rcsb.entry_details(sorted(p for p, _ in rows)) if rows else {}
    return items_for(rows, det, fetch)


def not_worse(new: dict, old: dict) -> bool:
    return all(new[f]["n"] == old[f]["n"] and new[f]["draft"] >= old[f]["draft"] for f in FIELDS)


def guard_hosts(path: Path) -> dict | None:
    """listing_eval's host scores with the table at `path` (None when the guard cannot run)."""
    import subprocess
    env = dict(os.environ, MPSTRUC_FIELD_RULES=str(path))
    try:
        out = subprocess.run([sys.executable, "-m", "mpstruc.listing_eval", "--json"], cwd=ROOT, env=env,
                             capture_output=True, text=True, timeout=int(os.environ.get("FIELD_GUARD_TIMEOUT", "1500")))
        if out.returncode != 0:
            return None
        h = json.loads(out.stdout)["all"]["host"]
        return {"n": h["n"], "exact": h["exact"], "same": h.get("same", 0), "all_rows_exact": h.get("all_rows_exact", 0)}
    except Exception:
        return None


def hosts_not_worse(new: dict, old: dict) -> bool:
    return new["n"] == old["n"] and all(new[k] >= old[k] for k in ("exact", "same", "all_rows_exact"))


def refresh(guard: bool = True, listing_guard: bool = False, log=print) -> dict:
    """Rebuild the counts. Changed decisions are applied only when the guard is not worse:
    the guard sample's bibliographies (fast, always run), and for a changed host kind the
    listing_eval guard's hosts (slow; only with `listing_guard`, else host kinds stay)."""
    import tempfile
    old = _load.__wrapped__(str(RULES_PATH)) if RULES_PATH.exists() else {}
    doc = json.loads(SITE_JSON.read_text(encoding="utf-8"))
    new = build(doc)
    if not new["source"]["withRecord"]:
        log("field_rules: no PubMed records (offline?); saved table kept")
        return {"applied": False, "changed": []}
    changed = sorted(k for k, v in decisions(new).items() if old and decisions(old).get(k) != v)
    if not changed or not old:
        write(new)
        log(f"field_rules: counts refreshed; from PubMed: {', '.join(f for f, v in new['usePubmed'].items() if v)}")
        return {"applied": True, "changed": changed}
    verdict = None
    if guard:
        items = guard_items(doc)
        if items:
            before, after = score(items, old), score(items, new)
            verdict = {"before": {f: v["draft"] for f, v in before.items()},
                       "after": {f: v["draft"] for f, v in after.items()},
                       "n": {f: v["n"] for f, v in after.items()}, "ok": not_worse(after, before)}
        if verdict and "hostClasses" in changed:
            hv = None
            if listing_guard:
                with tempfile.TemporaryDirectory() as tmp:
                    cand = Path(tmp) / "field_rules.json"
                    write(new, cand)
                    hb, ha = guard_hosts(RULES_PATH), guard_hosts(cand)
                    if hb and ha:
                        hv = {"before": hb, "after": ha, "ok": hosts_not_worse(ha, hb)}
            verdict["hosts"] = hv
            verdict["ok"] = bool(verdict["ok"] and hv and hv["ok"])
    if verdict and verdict["ok"]:
        new["guard"] = verdict
        write(new)
        log(f"field_rules: decisions changed ({', '.join(changed)}); guard {verdict['before']} -> {verdict['after']}")
        return {"applied": True, "changed": changed, "guard": verdict}
    kept = {**new, **decisions(old)}
    if verdict:
        kept["guard"] = verdict
    write(kept)
    log(f"field_rules: decisions not changed ({', '.join(changed)}): "
        + ("the guard got worse" if verdict else "the guard could not run") + "; new counts recorded")
    return {"applied": False, "changed": changed, "guard": verdict}


# ---------------------------------------------------------------- held-out / train scoring

def split_items(split: str, fetch: bool = True) -> list[dict]:
    """train: the papers `build` counts; heldout: papers first listed in the held-out weeks
    (one per paper, as `papers`); guard: the guard sample's papers."""
    doc = json.loads(SITE_JSON.read_text(encoding="utf-8"))
    if split == "guard":
        return guard_items(doc, fetch)
    skip = excluded(doc)
    if split == "train":
        return gather(doc, skip, fetch)
    from . import rcsb
    out: dict[str, tuple[str, dict]] = {}
    for e in _entries(doc):
        pdb = (e.get("pdb") or "").upper()
        b = _bib(e)
        key = (b.get("doi") or "").lower() or b.get("pubMedId")
        if pdb in skip["heldout"] and key and pdb not in skip["guard"]:
            out.setdefault(key, (pdb, b))
    det = rcsb.entry_details(sorted(p for p, _ in out.values())) if out else {}
    return items_for(list(out.values()), det, fetch)


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.field_rules")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build")
    r = sub.add_parser("refresh")
    r.add_argument("--guard", action="store_true", help="(default) score the guard before changing a decision")
    r.add_argument("--no-guard", action="store_true")
    r.add_argument("--listing-guard", action="store_true",
                   help="run listing_eval (slow) when a host kind would change; without it host kinds stay")
    s = sub.add_parser("score")
    s.add_argument("--split", choices=("train", "heldout", "guard"), default="train")
    s.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    if a.cmd == "build":
        t = build()
        write(t)
        print(json.dumps(decisions(t)["usePubmed"]))
    elif a.cmd == "refresh":
        refresh(guard=not a.no_guard, listing_guard=a.listing_guard)
    else:
        items = split_items(a.split)
        res = score(items, load())
        if a.json:
            print(json.dumps({"papers": len(items), "withRecord": sum(1 for x in items if x.get("rec")), "fields": res}, indent=1))
        else:
            print(f"{a.split}: {len(items)} papers ({sum(1 for x in items if x.get('rec'))} with a PubMed record)")
            print("| Field | Papers with it | PDB citation (before) | Draft (after) | Blank in mpstruc, filled before / after |\n"
                  "|---|---|---|---|---|")
            for f, v in res.items():
                print(f"| {f} | {v['n']} | {v['pdb']} | {v['draft']} | {v['blankPdbFilled']} / {v['blankDraftFilled']} |")


if __name__ == "__main__":
    main(sys.argv[1:])
