"""Blind curation harness: curate from PDB data alone, then compare with mpstruc.

    python -m mpstruc.blind prepare [--refresh]
    python -m mpstruc.blind kb <split> "<query>" [--limit 10] [--full] [--json]
    python -m mpstruc.blind kb <split> --pdb 9XYZ | --subfamily "<name>" | --uniprot P12345
    python -m mpstruc.blind score <split> <decisions.json> [--out json] [--label X]
    python -m mpstruc.blind merge <split> <label>
    python -m mpstruc.blind automation <split> [--no-score]

The goal: a curator (human or AI) looks only at PDB/UniProt facts about new
releases (the *dossiers*), decides what mpstruc should list and how, and is
then compared with what mpstruc's curators actually did. The same comparison
is run on the weekly automation (`automation`), so its mistakes can be fixed
in code.

Splits (`prepare`, frozen in cache/blind/splits.json)
-----------------------------------------------------
* Weeks: the 24 PDB release weeks (Wednesday releases) from 7 Jan to 17 Jun
  2026. mpstruc lags the PDB; the copies of mpstruc kept in this repository
  (2 Oct, 5 Nov, 12 Nov, 18 Nov and 25 Nov 2026) list the same number of
  Jan-Jun 2026 releases except for 2 May structures (+2 of 339), while
  releases from September on were still being added, so Jan-Jun 2026 is
  taken as fully curated (`prepare` recomputes this check and stores it).
* The weeks form 4 blocks of 6 consecutive weeks; each block goes to a split
  (r1, r2, r3, test) in the order of a SHA-1 hash of its first week (salted
  with SALT), so the assignment is stable and not chosen by hand.
* Papers: a structure's paper is its PDB primary citation (DOI, else PubMed;
  a listed structure without one falls back to mpstruc's citation; otherwise
  the structure is its own paper). A paper belongs to the split of the
  earliest chosen week in which one of its structures was released, so no
  paper crosses splits; structures of a week whose paper belongs to an earlier
  block's split are left out of that week's SCREEN set (counted).
* SCREEN: every release in 2 of the split's weeks (the 2 with the lowest
  hash), membrane or not. Weeks with more than PREFILTER_ABOVE releases drop
  entries with no protein entity (counted).
* LISTING: every structure mpstruc lists from the split's papers (all 6 weeks;
  released inside the weeks or not), plus the paper's unlisted PDB entries
  (role 'sibling', so whole papers are seen together).
* Truth (cache/blind/<split>/truth.json): {pdb: record}; see truth_record.
  Inclusion: listed in mpstruc = 'membrane'; not listed but tagged by PDBTM,
  MemProtMD or OPM (transmembrane) or scored >= UNCERTAIN_SCORE by the
  membrane model = 'uncertain' (not scored, reported separately); otherwise
  'not'.
* Dossiers (cache/blind/<split>/dossiers.json and slice-<i>.json): PDB and
  UniProt facts only; nothing from mpstruc. Slices hold at most SLICE_MAX
  SCREEN structures each, a paper's structures always in the same slice.
* KB (cache/blind/<split>/kb.json): mpstruc (25 Nov 2026 copy,
  ../data/mpstruc.json) without any structure of the split's papers and
  without every entry released on or after the split's first week (curators
  then did not have them). `kb` is the only way a blind curator sees mpstruc.

Decision format (a JSON list; one object per structure decided)
---------------------------------------------------------------
    {"pdb": "9ABC",
     "include": true,                 # should mpstruc list it?
     "include_confidence": 0.9,       # 0-1, how sure (used for precision/recall curves)
     "reason": "7 TM helices resolved; GPCR",
     # listing fields, needed only when include is true:
     "family": "Alpha-helical transmembrane",   # or "Beta-barrel transmembrane", "Monotopic"
     "subfamily": "G Protein-Coupled Receptors (GPCRs): Class A",  # mpstruc subfamily name
     "kind": "parent" | "daughter" | "related",
     "master_pdb": "1ABC" | null,     # daughter: its parent protein; related: the entry it is
                                      # listed under; new parent: null
     "name": "...", "species": "...", "domain": "E" | "B" | "A" | "V",
     "host": "..." | null,            # expressedInSpecies as mpstruc writes it
     "resolution": "3.10",            # text as mpstruc writes it
     "method": "cryo-EM structure",   # first description line as mpstruc writes it
     "related": [{"pdb": "9ABD", "what": "in complex with X", "res": "3.20"}]}

`related` holds the lines written under this entry ("what, res Å: PDB"). A
structure decided as kind 'related' may carry its own line as
related: [{"pdb": <itself>, ...}] when its entry is an existing mpstruc entry.
A structure with no decision counts as include=false.

Scoring (`score`)
-----------------
SCREEN inclusion: precision / recall / F1 over 'membrane' vs 'not' (uncertain
ones are reported separately), and at include_confidence cut-offs.
LISTING (structures mpstruc lists), field by field: family, subfamily
(mpstruc name, or matched by its words), kind, master, name (exact after
normalising markup and whitespace, plus token F1), species, domain letter,
host, resolution text, method line, related-line placement (the line sits under
the right entry) and wording (exact and token F1). Per-structure errors, with
both texts side by side, go to cache/blind/<split>/errors-<label>.json.
"""
from __future__ import annotations

import argparse
import dataclasses
import datetime as dt
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

from . import rcsb
from .model import Bibliography, Database, Entry, Group, Related, Subgroup
from .report import ROOT

SPLITS = ("r1", "r2", "r3", "test")
FIRST_WEEK = "2026-01-07"
N_WEEKS = 24
BLOCK_WEEKS = 6
SCREEN_WEEKS = 2
SALT = "mpstruc-blind-v1"
SLICE_MAX = 70
PREFILTER_ABOVE = 350
UNCERTAIN_SCORE = 0.5
INCLUDE_AT = 0.5  # fallback cut-off when model.json has no tuned 'threshold' (the weekly run's default)
SITE_JSON = ROOT.parent / "data" / "mpstruc.json"
BLIND_DIR = rcsb.CACHE_DIR / "blind"
REPORT_DIR = ROOT / "reports" / "blind"
LETTER = {"Eukaryota": "E", "Bacteria": "B", "Archaea": "A", "Viruses": "V"}
TOPOLOGIES = ("Monotopic", "Beta-barrel transmembrane", "Alpha-helical transmembrane")


# ---------------------------------------------------------------- weeks, splits, papers

def weeks(first: str = FIRST_WEEK, n: int = N_WEEKS) -> list[str]:
    d = dt.date.fromisoformat(first)
    return [(d + dt.timedelta(days=7 * i)).isoformat() for i in range(n)]


def week_end(week: str) -> str:
    return (dt.date.fromisoformat(week) + dt.timedelta(days=6)).isoformat()


def _h(*parts: str) -> str:
    return hashlib.sha1("|".join((SALT,) + parts).encode()).hexdigest()


def assign_blocks(ws: list[str], splits=SPLITS, block: int = BLOCK_WEEKS) -> dict[str, list[str]]:
    """{split: [weeks]}: consecutive blocks of `block` weeks, given to the splits in the
    order of the hash of each block's first week."""
    blocks = [ws[i:i + block] for i in range(0, len(ws), block)]
    order = sorted(blocks, key=lambda b: _h("block", b[0]))
    out: dict[str, list[str]] = {s: [] for s in splits}
    for i, b in enumerate(order):
        out[splits[i % len(splits)]] += b
    return {s: sorted(v) for s, v in out.items()}


def screen_weeks(split_weeks: list[str], n: int = SCREEN_WEEKS) -> list[str]:
    return sorted(sorted(split_weeks, key=lambda w: _h("screen", w))[:n])


def paper_of(pdb: str, cit: dict | None, mp_bib: tuple[str | None, str | None] | None = None) -> str:
    """'doi:...' / 'pmid:...' from the PDB's primary citation, else from mpstruc's citation
    (listed structures only), else 'pdb:<ID>' (a structure without a paper is its own paper)."""
    from .siblings import paper_key
    cit = cit or {}
    key = paper_key(cit.get("pdbx_database_id_DOI"), cit.get("pdbx_database_id_PubMed"))
    if not key and mp_bib:
        key = paper_key(*mp_bib)
    return key or f"pdb:{pdb.upper()}"


def citation_keys(cit: dict | None, mp_bibs: list | None = None) -> list[str]:
    """Every key a structure's paper is known by: the PDB citation's DOI and PubMed ID; for
    listed structures without a PDB citation, mpstruc's."""
    from .siblings import paper_key
    cit = cit or {}
    out = [k for k in (paper_key(cit.get("pdbx_database_id_DOI")), paper_key(None, cit.get("pdbx_database_id_PubMed"))) if k]
    if not out:
        for doi, pmid in mp_bibs or []:
            out += [k for k in (paper_key(doi), paper_key(None, pmid)) if k]
    return sorted(set(out))


def paper_groups(keys: dict[str, list[str]], links: list[list[str]] = ()) -> dict[str, str]:
    """{key: group root}: keys of one structure are one paper, and structures linked
    together (mpstruc's entry + related lines) are one paper; a structure with no key is
    'pdb:<ID>'. The root is the smallest key of the group (stable)."""
    parent: dict[str, str] = {}

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    own = {p: (ks or [f"pdb:{p.upper()}"]) for p, ks in keys.items()}
    for p, ks in own.items():
        for k in ks:
            union(ks[0], k)
    for a, b in links:
        if a in own and b in own:
            union(own[a][0], own[b][0])
    return {k: find(k) for k in list(parent)}


def paper_root(pdb: str, keys: list[str], root: dict[str, str]) -> str:
    ks = keys or [f"pdb:{pdb.upper()}"]
    return min(root.get(k, k) for k in ks)


def assign_papers(week_ids: dict[str, list[str]], week_split: dict[str, str],
                  paper: dict[str, str]) -> dict[str, str]:
    """{paper: split}: the split of the earliest week in which the paper has a release."""
    out: dict[str, str] = {}
    for w in sorted(week_ids):
        for pdb in week_ids[w]:
            out.setdefault(paper[pdb], week_split[w])
    return out


def pack_slices(screen_by_paper: dict[str, list[str]], extra_by_paper: dict[str, list[str]],
                cap: int = SLICE_MAX) -> list[list[str]]:
    """Slices of at most `cap` SCREEN structures (a paper's structures stay together; a
    paper larger than cap gets a slice of its own), then the other structures of each
    paper added to the slice already holding the paper, else to the smallest slice."""
    slices: list[list[str]] = []
    where: dict[str, int] = {}
    cur: list[str] = []
    for paper in sorted(screen_by_paper, key=lambda k: (min(screen_by_paper[k]), k)):
        ids = sorted(screen_by_paper[paper])
        if cur and len(cur) + len(ids) > cap:
            slices.append(cur)
            cur = []
        cur += ids
        where[paper] = len(slices)
    if cur or not slices:
        slices.append(cur)
    for paper in sorted(extra_by_paper, key=lambda k: (min(extra_by_paper[k]), k)):
        ids = [p for p in sorted(extra_by_paper[paper]) if not any(p in s for s in slices)]
        if not ids:
            continue
        i = where.get(paper)
        if i is None:
            i = min(range(len(slices)), key=lambda j: (len(slices[j]), j))
            where[paper] = i
        slices[i] += ids
    return [sorted(s) for s in slices]


# ---------------------------------------------------------------- mpstruc (site JSON) as a Database

def _raw(s: str | None) -> str | None:
    """The site's sanitised HTML back to mpstruc-style markup (<br />, no links)."""
    if s is None:
        return None
    return re.sub(r"</?a\b[^>]*>", "", s).replace("<br>", "<br />")


def _bib(b: dict | None) -> Bibliography:
    b = b or {}
    return Bibliography(pubMedId=b.get("pmid"), authors=b.get("authors"), year=b.get("year"), title=b.get("title"),
                        journal=b.get("journal"), volume=b.get("volume"), issue=b.get("issue"), pages=b.get("pages"),
                        doi=b.get("doi"), notes=b.get("notes"))


def site_db(doc: dict | None = None) -> tuple[Database, dict[str, str]]:
    """(Database, {pdb: PDB release date}) from ../data/mpstruc.json, the newest mpstruc copy."""
    doc = doc if doc is not None else json.loads(SITE_JSON.read_text(encoding="utf-8"))
    released: dict[str, str] = {}
    rel_info = doc.get("relPdb") or {}

    def entry(e: dict, kind: str, parent: Entry | None = None) -> Entry:
        bibs = e.get("bib") or [{}]
        key = e["k"]
        en = Entry(kind=kind, key=key, pdbCode=e["pdb"], name=_raw(e.get("name")), species=_raw(e.get("species")),
                   taxonomicDomain=e.get("domain"), expressedInSpecies=e.get("host"), resolution=e.get("res"),
                   description=_raw(e.get("desc")), bibliography=_bib(bibs[0]), secondary=[_bib(b) for b in bibs[1:]],
                   related=[Related(r, f"{key}-R{i:03d}", key) for i, r in enumerate(e.get("rel") or [], 1)])
        rd = (e.get("x") or {}).get("released")
        if rd:
            released.setdefault(e["pdb"].upper(), rd)
        for r in e.get("rel") or []:
            rd = (rel_info.get(r) or {}).get("released")
            if rd:
                released.setdefault(r.upper(), rd)
        if parent is not None:
            en.masterProteinPdbCode, en.parent_key = parent.pdbCode, parent.key
        else:
            en.daughters = [entry(d, "daughter", en) for d in e.get("d") or []]
        return en

    groups = []
    for g in doc["groups"]:
        sgs = [Subgroup(sg["k"], _raw(sg.get("name")) or "", g["k"], [entry(p, "parent") for p in sg.get("parents") or []])
               for sg in g.get("subgroups") or []]
        groups.append(Group(g["k"], g["name"], sgs))
    ts = (doc.get("meta") or {}).get("timestamp") or ""
    return Database(attrs=f' timeStamp="{ts}"', caption=None, groups=groups, sha256=(doc.get("meta") or {}).get("sha256", "")), released


def plain(s: str | None) -> str:
    from .template import plain as _plain
    return _plain(s)


_LINE = re.compile(r"\s*(?P<what>.*?)(?:,\s*(?P<res>\d+(?:\.\d+)?)\s*(?:Å|A)\b\.?)?\s*:\s*"
                   r"(?P<codes>[0-9][A-Za-z0-9]{3}(?:\s*(?:,|&|and)\s*[0-9][A-Za-z0-9]{3})*)(?![A-Za-z0-9])")


def desc_lines(desc: str | None) -> tuple[str | None, list[dict], list[str]]:
    """(method line, related lines [{pdb, what, res}], other lines) of an mpstruc description.
    Lines are split at <br />, and a line holding several 'what, res Å: PDB' items (written
    without breaks) gives one related line per item; markup is kept in 'what'."""
    method, rel, other = None, [], []
    seen_related = False
    for part in re.split(r"<br\s*/?>", desc or ""):
        text = part.strip().strip("​").strip()
        if not text:
            continue
        flat = plain(text)
        items = list(_LINE.finditer(flat))
        ok = [m for m in items if re.fullmatch(r"[0-9](?=[A-Za-z0-9]{0,2}[A-Za-z])[A-Za-z0-9]{3}",
                                                re.split(r"\s*(?:,|&|and)\s*", m.group("codes"))[0])]
        if ok and flat[ok[-1].end():].strip(" .;,") == "":
            for m in ok:
                what = m.group("what").strip(" ,;")
                for code in re.split(r"\s*(?:,|&|and)\s*", m.group("codes")):
                    rel.append({"pdb": code.upper(), "what": what, "res": m.group("res")})
            seen_related = True
            continue
        if method is None and not seen_related:
            method = text
        else:
            other.append(text)
    return method, rel, other


def listed_index(db: Database, released: dict[str, str]) -> dict[str, list[dict]]:
    """{pdb: [placement, ...]}: where mpstruc lists each structure (an entry, a related code,
    or only named in a related line of a description)."""
    out: dict[str, list[dict]] = defaultdict(list)
    for g in db.groups:
        for sg in g.subgroups:
            sg_name = plain(sg.name)
            for p in sg.parents:
                for e in [p] + list(p.daughters):
                    method, lines, other = desc_lines(e.description)
                    line_of = {x["pdb"]: x for x in lines}
                    rel_codes = [r.pdb.upper() for r in e.related]
                    base = {"family": g.topology, "group": g.name, "subfamily": sg_name, "subfamily_key": sg.key}
                    ent = {**base, "kind": e.kind, "entry_pdb": e.pdbCode.upper(),
                           "master_pdb": None if e.kind == "parent" else (e.masterProteinPdbCode or p.pdbCode).upper(),
                           "name": e.name, "species": e.species, "domain": LETTER.get(e.taxonomicDomain or "", e.taxonomicDomain),
                           "host": e.expressedInSpecies, "resolution": e.resolution, "method": method,
                           "related": [{"pdb": c, "what": (line_of.get(c) or {}).get("what"),
                                        "res": (line_of.get(c) or {}).get("res")} for c in rel_codes],
                           "other_lines": other, "key": e.key,
                           "doi": e.bibliography.doi, "pmid": e.bibliography.pubMedId}
                    out[e.pdbCode.upper()].append(ent)
                    for c in rel_codes:
                        out[c].append({**base, "kind": "related", "entry_pdb": e.pdbCode.upper(),
                                       "master_pdb": e.pdbCode.upper(), "line": line_of.get(c), "key": e.key,
                                       "doi": e.bibliography.doi, "pmid": e.bibliography.pubMedId})
                    for x in lines:
                        if x["pdb"] not in rel_codes and x["pdb"] != e.pdbCode.upper():
                            out[x["pdb"]].append({**base, "kind": "related", "entry_pdb": e.pdbCode.upper(),
                                                  "master_pdb": e.pdbCode.upper(), "line": x, "key": e.key,
                                                  "mentionOnly": True, "doi": e.bibliography.doi,
                                                  "pmid": e.bibliography.pubMedId})
    return dict(out)


def blind_db(db: Database, exclude: set[str], cutoff: str | None, released: dict[str, str]) -> tuple[Database, set[str]]:
    """mpstruc without these structures and without everything released on/after cutoff."""
    from .template_eval import without
    drop = {p.upper() for p in exclude}
    if cutoff:
        every = {e.pdbCode.upper() for e in db.entries()} | {r.pdb.upper() for e in db.entries() for r in e.related}
        drop |= {p for p in every if released.get(p, "") >= cutoff}
    return without(db, drop), drop


# ---------------------------------------------------------------- the blinded knowledge base (kb)

def kb_tree(db: Database, released: dict[str, str], cores: dict[str, list[str]] | None = None) -> dict:
    """The blinded mpstruc as JSON for `kb`: groups > subgroups > parents (with daughters)."""
    cores = cores or {}

    def ent(e: Entry) -> dict:
        d = {"pdb": e.pdbCode.upper(), "kind": e.kind, "name": e.name, "species": e.species,
             "domain": e.taxonomicDomain, "host": e.expressedInSpecies, "resolution": e.resolution,
             "description": [x.strip() for x in re.split(r"<br\s*/?>", e.description or "") if x.strip()],
             "related": [r.pdb.upper() for r in e.related], "released": released.get(e.pdbCode.upper()),
             "year": e.bibliography.year, "uniprot": cores.get(e.pdbCode.upper(), [])}
        if e.kind == "parent":
            d["daughters"] = [ent(x) for x in e.daughters]
        return d
    return {"groups": [{"name": g.name, "topology": g.topology,
                        "subgroups": [{"key": sg.key, "name": sg.name, "parents": [ent(p) for p in sg.parents]}
                                      for sg in g.subgroups]} for g in db.groups]}


def _words(s: str) -> list[str]:
    return re.findall(r"[a-z0-9]+", plain(s).lower())


def _entry_text(e: dict) -> str:
    return " ".join(str(x) for x in [e.get("pdb"), e.get("name"), e.get("species"), e.get("host"),
                                     " ".join(e.get("description") or []), " ".join(e.get("related") or []),
                                     " ".join(e.get("uniprot") or [])] if x)


def kb_search(kb: dict, query: str | None = None, pdb: str | None = None, subfamily: str | None = None,
              uniprot: list[str] | None = None, limit: int = 10) -> list[dict]:
    """Families (a parent with its daughters) matching the query, best first:
    [{"group", "topology", "subgroup", "parent": entry, "score", "hits": [pdb of matching entries]}]."""
    q = _words(query or "")
    pdb = (pdb or "").upper()
    ups = set(uniprot or [])
    sub_words = Counter(_words(subfamily or ""))
    out = []
    for g in kb["groups"]:
        for sg in g["subgroups"]:
            sg_text = " ".join(_words(sg["name"]))
            sg_score = 0.0
            if sub_words:
                w = Counter(_words(sg["name"]))
                common = sum((sub_words & w).values())
                sg_score = 2 * common / (sum(sub_words.values()) + sum(w.values())) if common else 0.0
                if sg_score < 0.5 and plain(subfamily).lower() not in plain(sg["name"]).lower():
                    continue
            for p in sg["parents"]:
                fam = [p] + p.get("daughters", [])
                hits, score = [], 0.0
                if pdb:
                    hits = [e["pdb"] for e in fam if e["pdb"] == pdb or pdb in (e.get("related") or [])]
                    score = float(bool(hits))
                elif ups:
                    hits = [e["pdb"] for e in fam if ups & set(e.get("uniprot") or [])]
                    score = float(len(hits))
                elif q:
                    words_of = {e["pdb"]: set(_words(_entry_text(e))) | set(sg_text.split()) for e in fam}
                    every = set().union(*words_of.values())
                    matched = sum(1 for w in q if w in every or any(x.startswith(w) for x in every if len(w) >= 4))
                    if matched < len(q):
                        continue
                    hits = [k for k, ws in words_of.items() if sum(1 for w in q if w in ws) == len(q)] or \
                           [k for k, ws in words_of.items() if any(w in ws for w in q)]
                    score = matched + 0.01 * len(hits)
                else:
                    hits, score = [p["pdb"]], sg_score or 1.0
                if not score:
                    continue
                out.append({"group": g["name"], "topology": g["topology"], "subgroup": sg["name"],
                            "subgroupKey": sg["key"], "parent": p, "score": score + sg_score, "hits": hits})
    out.sort(key=lambda r: (-r["score"], r["subgroupKey"], r["parent"]["pdb"]))
    return out if subfamily and not (q or pdb or ups) else out[:limit]


def _fmt_entry(e: dict, indent: str) -> list[str]:
    L = [f"{indent}{e['pdb']} [{e['kind']}] {plain(e.get('name'))}",
         f"{indent}  species: {plain(e.get('species'))} | domain: {e.get('domain') or ''} | "
         f"host: {plain(e.get('host')) or '-'} | resolution: {plain(e.get('resolution'))} | "
         f"released: {e.get('released') or '?'} | year: {e.get('year') or '?'}"]
    for ln in e.get("description") or []:
        L.append(f"{indent}  | {plain(ln)}")
    if e.get("related"):
        L.append(f"{indent}  related: {', '.join(e['related'])}")
    return L


def format_results(res: list[dict], full: bool = False, max_daughters: int = 15) -> str:
    if not res:
        return "No entries found in the blinded mpstruc."
    L = []
    last = None
    for r in res:
        head = (r["topology"], r["subgroup"])
        if head != last:
            L += ["", f"== {r['topology']} > {plain(r['subgroup'])}"]
            last = head
        p = r["parent"]
        L += _fmt_entry(p, "  ")
        ds = p.get("daughters", [])
        shown = ds if full else [d for d in ds if d["pdb"] in r["hits"]][:max_daughters]
        for d in shown:
            L += _fmt_entry(d, "    ")
        rest = [d for d in ds if d not in shown]
        if rest:
            L.append(f"    ... {len(rest)} more daughters: " + "; ".join(f"{d['pdb']} {plain(d.get('name'))}" for d in rest[:40])
                     + (" ..." if len(rest) > 40 else ""))
    return "\n".join(L).strip()


# ---------------------------------------------------------------- scoring

def _topology(s: str | None) -> str | None:
    t = (s or "").lower()
    if not t:
        return None
    if "monotopic" in t:
        return "Monotopic"
    if "barrel" in t or "beta" in t:
        return "Beta-barrel transmembrane"
    if "alpha" in t or "helical" in t:
        return "Alpha-helical transmembrane"
    return s


def _letter(s: str | None) -> str | None:
    s = (s or "").strip()
    if not s:
        return None
    return LETTER.get(s.capitalize(), s[:1].upper())


def _res_text(s) -> str:
    return re.sub(r"\s*(?:Å|&Aring;|A)\s*$", "", plain(str(s)) if s is not None else "").strip()


def _resv(s) -> float | None:
    m = re.match(r"\s*(\d+(?:\.\d+)?)", _res_text(s))
    return float(m.group(1)) if m else None


def _norm(s) -> str:
    from .template_eval import norm
    return norm(s)


def _f1(a, b) -> float:
    from .template_eval import f1
    return f1(a, b)


def _same_org(a, b) -> bool:
    from .template_eval import organism
    return bool(a and b) and organism(a) == organism(b)


def subfamily_ok(pred: str | None, truth_key: str, truth_name: str, sg_names: dict[str, str]) -> bool:
    if not pred:
        return False
    if plain(pred).lower() == plain(truth_name).lower():
        return True
    from .template_eval import match_subgroup
    return truth_key in match_subgroup(pred, sg_names)


def _pick(truth: dict, dec: dict | None) -> dict | None:
    """The truth placement to compare with (the one the decision matches best)."""
    pls = truth.get("placements") or []
    if not pls:
        return None
    if dec:
        for p in pls:
            if p["kind"] == dec.get("kind") and p.get("master_pdb") == (dec.get("master_pdb") or "").upper() or \
                    (p["kind"] == "parent" and dec.get("kind") == "parent"):
                return p
    real = [p for p in pls if not p.get("mentionOnly")]
    return (real or pls)[0]


def _pct(n, d):
    return round(100 * n / d, 1) if d else None


def _prf(tp: int, fp: int, fn: int) -> dict:
    p = tp / (tp + fp) if tp + fp else None
    r = tp / (tp + fn) if tp + fn else None
    f = 2 * p * r / (p + r) if p and r else (0.0 if p is not None and r is not None else None)
    return {"tp": tp, "fp": fp, "fn": fn, "precision": round(p, 3) if p is not None else None,
            "recall": round(r, 3) if r is not None else None, "f1": round(f, 3) if f is not None else None}


def score(truth: dict[str, dict], decisions: list[dict], sg_names: dict[str, str]) -> tuple[dict, list[dict]]:
    """(metrics, per-structure errors). truth: {pdb: truth record}; sg_names: {subgroup key: name}
    of the full mpstruc (to match subfamily names)."""
    dec = {}
    dup = 0
    for d in decisions:
        p = str(d.get("pdb") or "").upper()
        if not p:
            continue
        if p in dec:
            dup += 1
        dec[p] = {**d, "pdb": p}
    unknown = sorted(set(dec) - set(truth))
    errors: list[dict] = []
    inc = lambda p: bool((dec.get(p) or {}).get("include"))

    # ---- inclusion
    def inclusion(ids: list[str]) -> dict:
        sure = [p for p in ids if truth[p]["inclusion"] in ("membrane", "not")]
        tp = sum(1 for p in sure if truth[p]["inclusion"] == "membrane" and inc(p))
        fp = sum(1 for p in sure if truth[p]["inclusion"] == "not" and inc(p))
        fn = sum(1 for p in sure if truth[p]["inclusion"] == "membrane" and not inc(p))
        unc = [p for p in ids if truth[p]["inclusion"] == "uncertain"]
        out = {"n": len(ids), "membrane": sum(truth[p]["inclusion"] == "membrane" for p in ids),
               "not": sum(truth[p]["inclusion"] == "not" for p in ids), "decided": sum(p in dec for p in ids),
               **_prf(tp, fp, fn),
               "uncertain": {"n": len(unc), "included": sum(inc(p) for p in unc)}}
        # Pessimistic precision: every included 'uncertain' structure counted as a false positive.
        n_unc = out["uncertain"]["included"]
        out["precision_uncertain_as_not"] = round(tp / (tp + fp + n_unc), 3) if tp + fp + n_unc else None
        curve = []
        if any("include_confidence" in (dec.get(p) or {}) for p in sure):
            for cut in (0.1, 0.2, 0.3, 0.5, 0.7, 0.9):
                yes = lambda p: float((dec.get(p) or {}).get("include_confidence") or 0) >= cut
                c = _prf(sum(1 for p in sure if truth[p]["inclusion"] == "membrane" and yes(p)),
                         sum(1 for p in sure if truth[p]["inclusion"] == "not" and yes(p)),
                         sum(1 for p in sure if truth[p]["inclusion"] == "membrane" and not yes(p)))
                curve.append({"at": cut, **{k: c[k] for k in ("precision", "recall", "f1")},
                              "shown": sum(1 for p in sure if yes(p))})
        out["by_confidence"] = curve
        return out

    roles = lambda r: set(truth[r].get("roles") or [])
    screen = sorted(p for p in truth if "screen" in roles(p))
    listing = sorted(p for p in truth if "listing" in roles(p))
    sibling = sorted(p for p in truth if "sibling" in roles(p) and "screen" not in roles(p))
    for p in screen + [x for x in listing if x not in screen] + sibling:
        t = truth[p]["inclusion"]
        if t == "uncertain":
            continue
        if (t == "membrane") != inc(p):
            d = dec.get(p) or {}
            errors.append({"pdb": p, "roles": truth[p].get("roles"), "field": "include",
                           "truth": t == "membrane", "decided": inc(p), "confidence": d.get("include_confidence"),
                           "reason": d.get("reason"), "title": truth[p].get("title"),
                           "truthWhere": [f"{x['kind']} in {x['subfamily']}" for x in truth[p].get("placements") or []][:2]})

    # ---- listing fields
    F = defaultdict(lambda: {"n": 0, "ok": 0})
    f1s = defaultdict(list)

    def tally(field, ok, n=1):
        F[field]["n"] += n
        F[field]["ok"] += int(bool(ok))

    lines_by_pdb: dict[str, list[tuple[str, dict]]] = defaultdict(list)  # line's pdb -> [(entry it is under, line)]
    for p, d in dec.items():
        for x in d.get("related") or []:
            code = str(x.get("pdb") or "").upper()
            if not code:
                continue
            owner = d.get("master_pdb") if code == p and d.get("kind") == "related" else p
            lines_by_pdb[code].append(((owner or "").upper(), x))

    listed = [p for p in listing if truth[p]["listed"]]
    confusion = Counter()
    for p in listed:
        t, d = truth[p], dec.get(p)
        pl = _pick(t, d)
        if pl is None:
            continue
        err: dict = {}

        def cmp(field, ok, tv, dv, f=None):
            tally(field, ok)
            if f is not None:
                f1s[field].append(f)
            if not ok:
                err[field] = {"truth": tv, "decided": dv}

        if not d or not d.get("include"):
            tally("included", False)
            errors.append({"pdb": p, "roles": t.get("roles"), "field": "listing", "missing": True,
                           "truth": {k: pl.get(k) for k in ("kind", "subfamily", "master_pdb", "name")},
                           "decided": {k: (d or {}).get(k) for k in ("include", "include_confidence", "reason")}})
            for k in ("family", "subfamily", "kind"):
                tally(k, False)
            if pl["kind"] != "parent":
                tally("master", False)
            confusion[f"{pl['kind']}->none"] += 1
            continue
        tally("included", True)
        cmp("family", _topology(d.get("family")) == pl["family"], pl["family"], d.get("family"))
        cmp("subfamily", subfamily_ok(d.get("subfamily"), pl["subfamily_key"], pl["subfamily"], sg_names),
            pl["subfamily"], d.get("subfamily"))
        kind = d.get("kind")
        confusion[f"{pl['kind']}->{kind}"] += 1
        cmp("kind", kind == pl["kind"], pl["kind"], kind)
        if pl["kind"] != "parent":
            cmp("master", (d.get("master_pdb") or "").upper() == pl["master_pdb"], pl["master_pdb"], d.get("master_pdb"))
        cmp("placement", kind == pl["kind"] and (pl["kind"] == "parent" or (d.get("master_pdb") or "").upper() == pl["master_pdb"])
            and subfamily_ok(d.get("subfamily"), pl["subfamily_key"], pl["subfamily"], sg_names),
            f"{pl['kind']} {pl.get('master_pdb') or ''} in {pl['subfamily']}",
            f"{kind} {d.get('master_pdb') or ''} in {d.get('subfamily')}")
        if pl["kind"] in ("parent", "daughter"):
            cmp("name", _norm(d.get("name")) == _norm(pl["name"]), pl["name"], d.get("name"), _f1(d.get("name"), pl["name"]))
            cmp("species", _norm(d.get("species")) == _norm(pl["species"]), pl["species"], d.get("species"))
            tally("species_same_organism", _same_org(d.get("species"), pl["species"]))
            cmp("domain", _letter(d.get("domain")) == _letter(pl["domain"]), pl["domain"], d.get("domain"))
            th, dh = pl.get("host"), d.get("host")
            cmp("host", _norm(th) == _norm(dh), th, dh)
            if th:
                tally("host_same_organism", _same_org(dh, th) or _norm(th) == _norm(dh))
            cmp("resolution", _res_text(d.get("resolution")) == _res_text(pl["resolution"]), pl["resolution"], d.get("resolution"))
            tv, dv = _resv(pl["resolution"]), _resv(d.get("resolution"))
            tally("resolution_value", tv is not None and dv is not None and abs(tv - dv) < 0.005)
            cmp("method", _norm(d.get("method")).lower() == _norm(pl["method"]).lower(), pl["method"], d.get("method"),
                _f1(d.get("method"), pl["method"]))
            # the entry's related lines
            for x in pl.get("related") or []:
                got = [ln for owner, ln in lines_by_pdb.get(x["pdb"], []) if owner == pl["entry_pdb"]]
                tally("related_line_under_entry", bool(got))
                if got and x.get("what") is not None:
                    w = got[0].get("what")
                    tally("related_line_exact", _norm(w).lower() == _norm(x["what"]).lower())
                    f1s["related_line_wording"].append(_f1(w, x["what"]))
                    tally("related_line_res", _resv(got[0].get("res")) == _resv(x.get("res")))
                    if _norm(w).lower() != _norm(x["what"]).lower():
                        err.setdefault("related_lines", []).append({"pdb": x["pdb"], "truth": x["what"], "decided": w})
                elif not got:
                    err.setdefault("related_lines", []).append({"pdb": x["pdb"], "truth": x.get("what"),
                                                                "decided": None, "missing_under": pl["entry_pdb"]})
            truth_codes = {x["pdb"] for x in pl.get("related") or []}
            extra = [code for code, items in lines_by_pdb.items() for owner, _ in items
                     if owner == p and code not in truth_codes and code != p]
            tally("related_line_extra", False, n=0)
            F["related_line_extra"]["ok"] += len(extra)
        else:  # a related structure: its own line, under the right entry
            line = pl.get("line") or {}
            got = [ln for owner, ln in lines_by_pdb.get(p, []) if owner == pl["entry_pdb"]]
            if line.get("what") is not None:
                f = _f1(got[0].get("what"), line["what"]) if got else 0.0
                cmp("own_line", bool(got) and _norm(got[0].get("what")).lower() == _norm(line["what"]).lower(),
                    line.get("what"), got[0].get("what") if got else None, f)
        if err:
            errors.append({"pdb": p, "roles": t.get("roles"), "field": "listing", "kind": pl["kind"],
                           "entry": pl["entry_pdb"], "errors": err})

    fields = {}
    for k, v in sorted(F.items()):
        fields[k] = {"n": v["n"], "ok": v["ok"], "pct": _pct(v["ok"], v["n"])} if k != "related_line_extra" else {"n": v["ok"]}
        if f1s.get(k):
            fields[k]["f1"] = round(sum(f1s[k]) / len(f1s[k]), 3)
    if f1s.get("related_line_wording"):
        fields["related_line_wording"] = {"n": len(f1s["related_line_wording"]),
                                          "f1": round(sum(f1s["related_line_wording"]) / len(f1s["related_line_wording"]), 3)}
    metrics = {
        "decisions": len(dec), "duplicates": dup, "unknown_pdbs": unknown[:50], "n_unknown": len(unknown),
        "screen": inclusion(screen),
        "listing_inclusion": inclusion(listing),
        "siblings": inclusion(sibling),
        "listing": {"n_listed": len(listed), "fields": fields, "kind_confusion": dict(sorted(confusion.items()))},
    }
    return metrics, errors


def score_md(m: dict, title: str) -> list[str]:
    s, li = m["screen"], m["listing"]
    f = li["fields"]
    pct = lambda k: f"{f[k]['pct']}% ({f[k]['ok']}/{f[k]['n']})" if k in f and f[k].get("n") else "n/a"
    L = [f"### {title}", "",
         f"SCREEN inclusion ({s['n']} structures: {s['membrane']} listed, {s['not']} not membrane, "
         f"{s['uncertain']['n']} uncertain): precision {s['precision']}, recall {s['recall']}, F1 {s['f1']} "
         f"(TP {s['tp']}, FP {s['fp']}, FN {s['fn']}); uncertain included: {s['uncertain']['included']}/{s['uncertain']['n']} "
         f"(precision counting them as wrong: {s.get('precision_uncertain_as_not')}).",
         f"LISTING: {li['n_listed']} listed structures; included {pct('included')}.", "",
         "| Field | Right |", "|---|---|"]
    for k in ("family", "subfamily", "kind", "master", "placement", "name", "species", "species_same_organism", "domain",
              "host", "host_same_organism", "resolution", "resolution_value", "method", "related_line_under_entry",
              "related_line_exact", "related_line_res", "own_line"):
        if k in f:
            extra = f" (token F1 {f[k]['f1']})" if "f1" in f[k] else ""
            L.append(f"| {k} | {pct(k)}{extra} |")
    if "related_line_wording" in f:
        L.append(f"| related line wording, token F1 | {f['related_line_wording']['f1']} (n={f['related_line_wording']['n']}) |")
    if "related_line_extra" in f:
        L.append(f"| related lines written that mpstruc does not have under that entry | {f['related_line_extra']['n']} |")
    L += ["", "Kind (mpstruc -> decided): " + ", ".join(f"{k} {v}" for k, v in li["kind_confusion"].items()) + ".", ""]
    return L


# ---------------------------------------------------------------- files

def split_dir(split: str) -> Path:
    if split not in SPLITS:
        raise SystemExit(f"unknown split {split!r}; one of {', '.join(SPLITS)}")
    return BLIND_DIR / split


def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path: Path, obj, indent: int | None = 1) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=indent, sort_keys=False), encoding="utf-8")


def merge(split: str, label: str) -> Path:
    d = split_dir(split)
    files = sorted(d.glob(f"{label}-slice-*.json"), key=lambda p: int(re.findall(r"(\d+)\.json$", p.name)[0]))
    if not files:
        raise SystemExit(f"no {label}-slice-*.json in {d}")
    out, seen = [], {}
    for f in files:
        for x in load_json(f):
            p = str(x.get("pdb") or "").upper()
            if p in seen:
                out[seen[p]] = x
            else:
                seen[p] = len(out)
                out.append(x)
    add_markup(out)
    path = d / f"{label}.json"
    write_json(path, out)
    n_slices = (load_json(d / "meta.json") or {}).get("slices") if (d / "meta.json").exists() else None
    print(f"merged {len(files)} slice files{f' (of {n_slices})' if n_slices else ''} -> {path} ({len(out)} decisions)")
    flags = lint_decisions(out)
    if flags:
        write_json(d / f"lint-{label}.json", flags)
        print(f"lint: {len(flags)} decisions to justify or change -> {d / f'lint-{label}.json'}")
    return path


def add_markup(decisions: list[dict]) -> None:
    """mpstruc's sub/superscripts on curator-written names and lines ('Gq' -> 'G<sub>q</sub>',
    'A2A', 'Ca2+'): LLM curators drop them (9 names in r2). The scorer ignores markup, so this
    changes what is shown, not the score."""
    from .markup import format_text
    for x in decisions:
        if isinstance(x.get("name"), str):
            x["name"] = ligand_and(format_text(x["name"]) or x["name"])
        for r in x.get("related") or []:
            if isinstance(r, dict) and isinstance(r.get("what"), str):
                r["what"] = ligand_and(format_text(r["what"]) or r["what"])


_NOT_LIGAND_ITEM = re.compile(r"\b(?:state|form|conformation|mutant|pH|class|map|refinement|complex|dimer|monomer|"
                              r"tetramer|in|at|from|ºC|°C)\b", re.I)


def ligand_and(text: str) -> str:
    """'with bound A, B' -> 'with bound A and B', 'with bound A, B, C' -> 'A, B and C'
    (after 'with bound': 'A and B' 107 vs 'A, B' 8). Only plain compound items are joined;
    a state or setting after the comma ('with bound A, open state') is left alone."""
    m = re.search(r"(with bound )([^,;]+(?:, [^,;]+)+)$", text or "")
    if not m or " and " in m[2]:
        return text
    items = m[2].split(", ")
    if any(_NOT_LIGAND_ITEM.search(i) or len(i.split()) > 3 for i in items[1:]):
        return text
    return text[:m.start(2)] + ", ".join(items[:-1]) + " and " + items[-1]


_BARE_OK = re.compile(r"^(?:monomer|dimer|trimer|tetramer|pentamer|hexamer|heptamer|octamer|[\w-]+-bound|apo)$", re.I)


def line_lint(x: dict) -> list[str]:
    """Related lines that break lessons 4.1/4.4: a line repeating the entry name's first word
    (omitted 773 vs 59 when the related title has it), 'degrees Celsius' (mpstruc writes ºC,
    16 vs 0), or a single bare word that is not an oligomer or '-bound' word (64 of 4,060 lines)."""
    out = []
    first = re.sub(r"<[^>]+>", "", str(x.get("name") or "")).split()[:1]
    for r in x.get("related") or []:
        what = re.sub(r"<[^>]+>", "", str((r or {}).get("what") or "")).strip() if isinstance(r, dict) else ""
        if not what:
            continue
        if first and len(first[0]) >= 4 and re.search(rf"(?<![\w-]){re.escape(first[0])}(?![\w-])", what, re.I):
            out.append(f"line for {r.get('pdb')} repeats the entry's protein word '{first[0]}'")
        if re.search(r"degrees? celsius", what, re.I):
            out.append(f"line for {r.get('pdb')} writes 'degrees Celsius' (mpstruc: ºC)")
        if len(what.split()) == 1 and not _BARE_OK.match(what):
            out.append(f"line for {r.get('pdb')} is a bare word '{what}'")
    return out


SECTION2_ONLY = re.compile(r"^(?:(?!\b1\.\d).)*\b2\.\d+", re.S)


def lint_decisions(decisions: list[dict]) -> list[dict]:
    """Inclusion decisions a curator must justify or change (lessons 1.11): included at a
    confidence below 0.6 (r1+r2: 2 listed vs 24 not), or with a reason that cites only
    placement lessons (2.x) and no inclusion lesson."""
    out = []
    for x in decisions:
        if not x.get("include"):
            continue
        why = []
        conf = x.get("include_confidence")
        if isinstance(conf, (int, float)) and conf < 0.6:
            why.append(f"included at confidence {conf:.2f} (< 0.6)")
        reason = str(x.get("reason") or "")
        if SECTION2_ONLY.search(reason) and not re.search(r"\b1\.\d", reason):
            why.append("inclusion reason cites only placement lessons (2.x)")
        why += line_lint(x)
        if why:
            out.append({"pdb": x.get("pdb"), "why": why})
    return out


def _sg_names(db: Database) -> dict[str, str]:
    return {sg.key: plain(sg.name) for g in db.groups for sg in g.subgroups}


def run_score(split: str, decisions_path: str, label: str | None = None, as_json: bool = False,
              quiet: bool = False) -> dict:
    d = split_dir(split)
    truth = load_json(d / "truth.json")
    decisions = load_json(Path(decisions_path))
    if isinstance(decisions, dict):
        decisions = decisions.get("decisions") or list(decisions.values())
    db, _ = site_db()
    m, errors = score(truth, decisions, _sg_names(db))
    label = label or Path(decisions_path).stem
    m["label"], m["split"] = label, split
    write_json(d / f"errors-{label}.json", errors)
    write_json(d / f"score-{label}.json", m)
    if not quiet:
        print(json.dumps(m, indent=1) if as_json else "\n".join(score_md(m, f"{split} / {label}")))
        print(f"errors: {d / f'errors-{label}.json'} ({len(errors)} items)", file=sys.stderr)
    return m


# ---------------------------------------------------------------- prepare (network: RCSB, UniProt, OPM)

def lag_check(repo: Path = ROOT.parent) -> list[dict]:
    """Listed Jan-Jun 2026 releases in each committed copy of data/mpstruc.json."""
    out = []
    try:
        hs = subprocess.run(["git", "-C", str(repo), "log", "--format=%h", "--", "data/mpstruc.json"],
                            capture_output=True, text=True, check=True).stdout.split()
    except Exception:
        return out
    seen = set()
    for h in hs[:40]:
        try:
            doc = json.loads(subprocess.run(["git", "-C", str(repo), "show", f"{h}:data/mpstruc.json"],
                                            capture_output=True, check=True).stdout)
        except Exception:
            continue
        ts = (doc.get("meta") or {}).get("timestamp")
        if ts in seen:
            continue
        seen.add(ts)
        _, rel = site_db(doc)
        c = Counter(v[:7] for v in rel.values() if "2026-01" <= v[:7] <= "2026-11")
        out.append({"snapshot": ts, "byMonth": dict(sorted(c.items()))})
    return out


def _protein(ent: dict | None) -> bool:
    return any((e.get("entity_poly") or {}).get("rcsb_entity_polymer_type") == "Protein"
               for e in (ent or {}).get("polymer_entities") or [])


_KW_NAMES: dict[str, str] | None = None


def keyword_names() -> dict[str, str]:
    global _KW_NAMES
    if _KW_NAMES is None:
        path = BLIND_DIR / "uniprot_keywords.json"
        if path.exists():
            _KW_NAMES = load_json(path)
        else:
            import urllib.request
            req = urllib.request.Request("https://rest.uniprot.org/keywords/stream?query=*&format=tsv",
                                         headers={"User-Agent": "mpstruc-curation-tool"})
            with urllib.request.urlopen(req, timeout=120) as r:
                text = r.read().decode()
            _KW_NAMES = {ln.split("\t")[0]: ln.split("\t")[1] for ln in text.splitlines()[1:] if "\t" in ln}
            write_json(path, _KW_NAMES, indent=None)
    return _KW_NAMES


def _domain_of(lineage: list[dict] | None) -> str | None:
    names = [x.get("name") for x in lineage or []]
    for d in ("Eukaryota", "Bacteria", "Archaea", "Viruses"):
        if d in names:
            return d
    return None


def dossiers(ids: list[str], paper_pdbs: dict[str, list[str]]) -> dict[str, dict]:
    """PDB/UniProt facts per structure (nothing from mpstruc)."""
    from . import membrane, uniprot
    ids = sorted(set(ids))
    det = rcsb.entry_details(ids)
    ents = rcsb.entry_entities(ids)
    summ = rcsb.entry_summaries(ids)
    ext, fam, det2, chains, seg = membrane._fetch(ids, chains=True)
    try:
        proteins = uniprot.entries(sorted(seg))
    except Exception as err:
        print(f"dossiers: UniProt names unavailable ({err})")
        proteins = {}
    kwn = keyword_names()
    out = {}
    for pdb in ids:
        d, e, s = det.get(pdb) or {}, ents.get(pdb) or {}, summ.get(pdb) or {}
        if not d:
            out[pdb] = {"pdb": pdb, "missing": "the PDB has no such entry now"}
            continue
        kw = (ext.get(pdb) or {}).get("kw") or {}
        cov = membrane.checked_coverage(chains.get(pdb), seg, kw, proteins)
        try:
            table = membrane.tm_table(d, cov, seg, kw, membrane.chain_counts(e), proteins)
        except Exception as err:  # a malformed alignment should not stop the dossier
            table = [{"note": f"TM table failed: {err}"}]
        # entry_details and entry_entities list the same polymer entities; pair them by
        # description and UniProt IDs (entry_details may lack entity IDs).
        pool = list(e.get("polymer_entities") or [])

        def twin(x):
            sig = lambda y: (((y.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "").strip(),
                             tuple(sorted((y.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or [])))
            for i, y in enumerate(pool):
                if sig(y) == sig(x):
                    return pool.pop(i)
            return {}
        entities = []
        for x in d.get("polymer_entities") or []:
            orgs = x.get("rcsb_entity_source_organism") or []
            y = twin(x)
            an = y.get("rcsb_polymer_entity_annotation") or []
            chain_list = (y.get("rcsb_polymer_entity_container_identifiers") or {}).get("auth_asym_ids") or []
            entities.append({
                "entity": x.get("rcsb_id") or y.get("rcsb_id"), "name": (x.get("rcsb_polymer_entity") or {}).get("pdbx_description"),
                "type": (x.get("entity_poly") or {}).get("rcsb_entity_polymer_type"),
                "length": (x.get("entity_poly") or {}).get("rcsb_sample_sequence_length"),
                "chains": len(chain_list) or None,
                "organisms": [o.get("ncbi_scientific_name") for o in orgs if o.get("ncbi_scientific_name")],
                "domain": next((dd for dd in (_domain_of(o.get("taxonomy_lineage")) for o in orgs) if dd), None),
                "hosts": [h.get("ncbi_scientific_name") for h in x.get("rcsb_entity_host_organism") or []
                          if h.get("ncbi_scientific_name")],
                "uniprot": (x.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or [],
                "pfam": sorted({f"{a.get('annotation_id')} {a.get('name')}" for a in an if a.get("type") == "Pfam"}),
                "interpro": sorted({f"{a.get('annotation_id')} {a.get('name')}" for a in an if a.get("type") == "InterPro"})[:8],
                "membrane_annotations": sorted({f"{a.get('type')}: {a.get('name') or a.get('annotation_id')}" for a in an
                                                if a.get("type") in ("OPM", "PDBTM", "MemProtMD")}),
            })
        ups = {}
        for row in table:
            acc = row.get("uniprot")
            if not acc:
                continue
            ups[acc] = {k: row.get(k) for k in ("name", "length", "chains", "segments", "resolved", "status", "modelled",
                                                "segmentRanges", "barrel", "note") if row.get(k) not in (None, [], "")}
            ups[acc]["keywords"] = [kwn.get(k, k) for k in kw.get(acc, [])]
        unlinked = [row for row in table if not row.get("uniprot") and row.get("name")]
        cit = d.get("rcsb_primary_citation") or {}
        authors = cit.get("rcsb_authors") or []
        acc = (e.get("rcsb_accession_info") or {})
        res = (d.get("rcsb_entry_info") or {}).get("resolution_combined") or []
        out[pdb] = {
            "pdb": pdb, "title": (d.get("struct") or {}).get("title"),
            "method": ", ".join(m.get("method", "") for m in d.get("exptl") or []),
            "resolution": min(res) if res else None,
            "released": (((s.get("rcsb_accession_info") or {}).get("initial_release_date")) or acc.get("initial_release_date") or "")[:10],
            "deposited": (acc.get("deposit_date") or "")[:10],
            "citation": {"title": cit.get("title"), "journal": cit.get("journal_abbrev"), "year": cit.get("year"),
                         "volume": cit.get("journal_volume"), "pages": "-".join(str(x) for x in (cit.get("page_first"), cit.get("page_last")) if x),
                         "doi": cit.get("pdbx_database_id_DOI"), "pubmed": cit.get("pdbx_database_id_PubMed"),
                         "authors": authors if len(authors) <= 12 else authors[:10] + ["..."] + authors[-2:]},
            "paper_pdbs": paper_pdbs.get(pdb, []),
            "entities": entities,
            "uniprot": ups,
            "unlinked_proteins": [{k: r.get(k) for k in ("name", "chains", "note")} for r in unlinked],
            "ligands": [{"id": ((n.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("id"),
                         "name": ((n.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("name")}
                        for n in d.get("nonpolymer_entities") or []],
        }
    return out


def _uncertain_labels(ids: list[str], db: Database) -> tuple[dict[str, list[str]], dict[str, float]]:
    """{pdb: reasons} for unlisted structures that membrane databases or the model call membrane."""
    from . import membrane, membranedb
    out: dict[str, list[str]] = defaultdict(list)
    ents = rcsb.entry_entities(ids)
    for p in ids:
        types = {a.get("type") for x in (ents.get(p) or {}).get("polymer_entities") or []
                 for a in x.get("rcsb_polymer_entity_annotation") or []}
        for t in ("PDBTM", "MemProtMD"):
            if t in types:
                out[p].append(t)
    try:
        opm = membranedb.opm()
        for p in ids:
            if opm.get(p) == "transmembrane":
                out[p].append("OPM transmembrane")
    except Exception as err:
        print(f"prepare: OPM unavailable ({err})")
    sc = membrane.score_structures(ids, db)
    for p, v in sc.items():
        if v.get("noUniprotSegments"):
            # No live UniProt: the model sees no TM features, so the sequence decides (r2 review).
            out[p].append(f"no UniProt; {v['noUniprotSegments']} hydrophobic segments predicted from sequence")
        elif v["p"] >= UNCERTAIN_SCORE:
            out[p].append(f"membrane model {v['p']:.2f}")
    return dict(out), {p: v["p"] for p, v in sc.items()}


def relabel_no_uniprot(split: str) -> list[str]:
    """Mark unlisted structures with no live UniProt entry and a chain of 3 or more
    hydrophobic segments 'uncertain' in an already prepared split (prepare() now does this
    itself). Only adds 'uncertain'; never touches listed structures. Refuses the held-out
    'test' split, which is scored once as it was frozen."""
    from . import membrane
    if split == "test":
        raise SystemExit("relabel: the held-out test split is not relabelled")
    path = split_dir(split) / "truth.json"
    truth = load_json(path)
    cand = [p for p, r in truth.items() if r["inclusion"] == "not" and not r["placements"]]
    seg = membrane.no_uniprot_segments(cand)
    changed = sorted(p for p, n in seg.items() if n >= membrane.NO_UNIPROT_MIN_SEGMENTS)
    if changed:
        backup = path.with_name("truth.before-relabel.json")
        if not backup.exists():
            write_json(backup, truth)
        for p in changed:
            truth[p]["inclusion"] = "uncertain"
            truth[p]["uncertainWhy"] = list(truth[p].get("uncertainWhy") or []) + \
                [f"no UniProt; {seg[p]} hydrophobic segments predicted from sequence"]
        write_json(path, truth)
    print(f"relabel {split}: {len(changed)} structures now 'uncertain' ({', '.join(changed)})")
    return changed


def truth_record(pdb: str, roles: list[str], placements: list[dict], inclusion: str, why: list[str],
                 title: str | None, released: str | None, paper: str) -> dict:
    return {"pdb": pdb, "roles": sorted(roles), "listed": bool(placements), "inclusion": inclusion,
            "uncertainWhy": why, "title": title, "released": released, "paper": paper,
            "placements": [{k: v for k, v in p.items() if k not in ("doi", "pmid")} for p in placements]}


def prepare(refresh: bool = False) -> dict:
    from . import automation, siblings, template_eval as te
    te._patch_caches()
    BLIND_DIR.mkdir(parents=True, exist_ok=True)
    frozen_path = BLIND_DIR / "splits.json"
    db, released = site_db()
    index = listed_index(db, released)
    if frozen_path.exists() and not refresh:
        fz = load_json(frozen_path)
        week_ids = {w: v["ids"] for w, v in fz["weeks"].items()}
    else:
        fz = None
        week_ids = {w: automation.released_between(w, week_end(w)) for w in weeks()}
    ws = sorted(week_ids)
    split_weeks = assign_blocks(ws)
    week_split = {w: s for s, v in split_weeks.items() for w in v}
    scr = {s: screen_weeks(v) for s, v in split_weeks.items()}
    all_week = sorted({p for v in week_ids.values() for p in v})
    listed_ids = sorted(index)
    summ = rcsb.entry_summaries(sorted(set(all_week) | set(listed_ids)))

    def mp_bibs(p):
        return [(pl.get("doi"), pl.get("pmid")) for pl in index.get(p) or [] if pl.get("doi") or pl.get("pmid")]
    every = sorted(set(all_week) | set(listed_ids))
    keys = {p: citation_keys((summ.get(p) or {}).get("rcsb_primary_citation"), mp_bibs(p)) for p in every}
    # Structures mpstruc lists in one entry (the entry and its related lines) are one study,
    # even when the PDB cites a preprint for some of them and the paper for others.
    links = [[x["entry_pdb"], p] for p, pls in index.items() for x in pls if x["kind"] == "related"]
    root = paper_groups(keys, links)
    paper = {p: paper_root(p, keys[p], root) for p in every}
    paper_split = fz["paper_split"] if fz else assign_papers(week_ids, week_split, paper)
    listed_by_paper: dict[str, list[str]] = defaultdict(list)
    for p in listed_ids:
        listed_by_paper[paper[p]].append(p)

    ents_week = rcsb.entry_entities(sorted({p for s in SPLITS for w in scr[s] for p in week_ids[w]}))
    per: dict[str, dict] = {}
    for s in SPLITS:
        papers_s = {k for k, v in paper_split.items() if v == s}
        screen, dropped_other, dropped_np = [], 0, 0
        for w in scr[s]:
            for p in week_ids[w]:
                if paper_split.get(paper[p]) != s:
                    dropped_other += 1
                    continue
                if len(week_ids[w]) > PREFILTER_ABOVE and not _protein(ents_week.get(p)):
                    dropped_np += 1
                    continue
                screen.append(p)
        listing = sorted({p for k in papers_s for p in listed_by_paper.get(k, [])})
        per[s] = {"papers": papers_s, "screen": sorted(set(screen)), "listing": listing,
                  "dropped_other_split": dropped_other, "dropped_not_protein": dropped_np}

    # Every PDB entry of the papers that matter (screen and listing papers): for the
    # dossiers' "paper_pdbs" and the listing papers' unlisted siblings. Each paper group is
    # searched by all its DOIs and PubMed IDs.
    roots = {paper[p] for s in SPLITS for p in per[s]["screen"] + per[s]["listing"]}
    want = sorted({k for k, r in root.items() if r in roots and not k.startswith("pdb:")})
    found, _ = siblings.find_entries(want)
    cand = sorted({x.upper() for v in found.values() for x in v} - set(paper))
    sib_summ = rcsb.entry_summaries(cand + every)
    for x in cand:
        paper[x] = paper_root(x, citation_keys((sib_summ.get(x) or {}).get("rcsb_primary_citation")), root)
    members: dict[str, set[str]] = defaultdict(set)
    for p, k in paper.items():
        members[k].add(p)
    report = {"lag": lag_check(), "splits": {}}
    for s in SPLITS:
        P = per[s]
        cutoff = min(split_weeks[s])
        listing_papers = {paper[p] for p in P["listing"]}
        sib = sorted({x for k in listing_papers for x in members.get(k, set())} - set(P["listing"]) - set(P["screen"]))
        sib = [x for x in sib if (sib_summ.get(x) or {}).get("rcsb_accession_info")]
        ids = sorted(set(P["screen"]) | set(P["listing"]) | set(sib))
        for x in ids:
            paper.setdefault(x, paper_of(x, (sib_summ.get(x) or summ.get(x) or {}).get("rcsb_primary_citation")))
        exclude = {x for k in P["papers"] for x in members.get(k, set())} | {x for k in P["papers"] for x in listed_by_paper.get(k, [])} | set(ids)
        dbx, dropped = blind_db(db, exclude, cutoff, released)
        dropped = {x for x in dropped if x in index}  # what the KB lost (the rest is not in mpstruc)
        unl = [x for x in ids if x not in index]
        why, mscore = _uncertain_labels(unl, db)
        S = automation._full_summaries(dbx)
        cores = {k: sorted(v["core"]) for k, v in S.items() if v}
        truth = {}
        for x in ids:
            roles = [r for r, sset in (("screen", P["screen"]), ("listing", P["listing"]), ("sibling", sib)) if x in sset]
            incl = "membrane" if x in index else ("uncertain" if why.get(x) else "not")
            sm = (sib_summ.get(x) or summ.get(x) or {})
            truth[x] = truth_record(x, roles, index.get(x, []), incl, why.get(x, []),
                                    (sm.get("struct") or {}).get("title"),
                                    ((sm.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10], paper[x])
            if x in mscore:
                truth[x]["membraneModel"] = mscore[x]
        paper_pdbs = {x: sorted(members.get(paper[x], set()) - {x}) for x in ids}
        dos = dossiers(ids, paper_pdbs)
        by_paper_screen: dict[str, list[str]] = defaultdict(list)
        by_paper_rest: dict[str, list[str]] = defaultdict(list)
        for x in ids:
            (by_paper_screen if x in P["screen"] else by_paper_rest)[paper[x]].append(x)
        slices = pack_slices(by_paper_screen, by_paper_rest)
        d = split_dir(s)
        for old in d.glob("slice-*.json"):
            old.unlink()
        for i, sl in enumerate(slices, 1):
            write_json(d / f"slice-{i}.json", {"split": s, "slice": i, "of": len(slices), "pdbs": sl,
                                               "dossiers": [dos[x] for x in sl]})
        write_json(d / "dossiers.json", dos)
        write_json(d / "truth.json", truth)
        write_json(d / "kb.json", {"split": s, "cutoff": cutoff, "excluded": len(dropped), **kb_tree(dbx, released, cores)},
                   indent=None)
        counts = {"screen": len(P["screen"]), "screen_listed": sum(1 for x in P["screen"] if x in index),
                  "screen_uncertain": sum(1 for x in P["screen"] if truth[x]["inclusion"] == "uncertain"),
                  "listing": len(P["listing"]), "siblings": len(sib), "structures": len(ids), "slices": len(slices),
                  "slice_sizes": [len(x) for x in slices],
                  "dropped_other_split": P["dropped_other_split"], "dropped_not_protein": P["dropped_not_protein"],
                  "kb_removed": len(dropped)}
        meta = {"split": s, "weeks": split_weeks[s], "screen_weeks": scr[s], "cutoff": cutoff, "slices": len(slices),
                "counts": counts, "kb_excluded_pdbs": sorted(dropped)}
        write_json(d / "meta.json", meta)
        report["splits"][s] = {k: v for k, v in meta.items() if k != "kb_excluded_pdbs"}
        print(f"{s}: {counts}")
    write_json(frozen_path, {"salt": SALT, "created": fz["created"] if fz else dt.date.today().isoformat(),
                             "weeks": {w: {"split": week_split[w], "ids": week_ids[w], "screen": w in scr[week_split[w]]}
                                       for w in ws},
                             "paper_split": paper_split, "report": report})
    return report


# ---------------------------------------------------------------- the automation, blind

def _sha() -> str:
    try:
        return subprocess.run(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"], capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:
        return "nogit"


def automation_decisions(props: list[dict], ids: list[str], mem: dict[str, dict], awaiting: dict[str, bool],
                         sg_group: dict[str, str], include_at: float = INCLUDE_AT) -> list[dict]:
    """The automation's suggestions as blind decisions (see the module docstring)."""
    from .template_eval import DOMAIN_LETTER, _desc_lines
    by = {p["pdb"]: p for p in props}
    out = []
    for pdb in sorted(ids):
        m = (mem.get(pdb) or {}).get("p")
        conf = float(m) if m is not None else 0.0
        p = by.get(pdb)
        wait = awaiting.get(pdb, False)
        d = {"pdb": pdb, "include": bool(conf >= include_at and not wait and p is not None),
             "include_confidence": round(0.0 if wait else conf, 3),
             "reason": ("paper not published yet; " if wait else "") + f"membrane likelihood {conf:.2f}"}
        if p is not None:
            mp = p.get("mp") or {}
            kind = p["placement"]
            if kind == "review":  # 'curator decides': the closest reading of the suggestion
                kind = "daughter" if p.get("ownerPdb") else "parent"
            method, rel = _desc_lines(mp)
            related = [{"pdb": c, "what": v["what"], "res": v["res"]} for c, v in rel.items()]
            if p["placement"] == "related" and mp.get("relatedLine"):
                _, own = _desc_lines({"description": mp["relatedLine"]})
                related += [{"pdb": c, "what": v["what"], "res": v["res"]} for c, v in own.items() if c == pdb]
            d.update({"family": sg_group.get(p.get("subgroup") or ""), "subfamily": p.get("subgroupName"),
                      "kind": kind, "master_pdb": p.get("ownerPdb") if kind != "parent" else None,
                      "name": mp.get("name"), "species": mp.get("species"),
                      "domain": DOMAIN_LETTER.get(mp.get("taxonomicDomain") or "") or mp.get("taxonomicDomain"),
                      "host": mp.get("expressedInSpecies"), "resolution": mp.get("resolution"), "method": method,
                      "related": related, "rule": p.get("rule"), "placementRaw": p["placement"],
                      "placement_confidence": p.get("confidence"), "alt_heads": p.get("altHeads") or []})
        out.append(d)
    return out


def run_automation(split: str, do_score: bool = True) -> Path:
    from . import automation, awaiting as aw, membrane, siblings, template_eval as te
    te._patch_caches()
    d = split_dir(split)
    meta, truth = load_json(d / "meta.json"), load_json(d / "truth.json")
    db, released = site_db()
    exclude = set(meta["kb_excluded_pdbs"])
    dbx, _ = blind_db(db, exclude, None, released)
    ids = sorted(truth)
    S = automation._full_summaries(dbx)
    kb = automation.build_kb(dbx, S)
    settings_path = ROOT / "model.json"
    settings = json.loads(settings_path.read_text()) if settings_path.exists() else {}
    conf, model = settings.get("confidence", {}), settings.get("model")
    mem = membrane.score_structures(ids, dbx)
    wc = {c["pdb"]: c for c in automation.window_candidates(ids)}
    awaiting = {p: c["awaiting"] for p, c in wc.items()}
    # The weekly run: structures at the membrane floor or above are placed, and a paper's
    # structures with exactly the proteins of a kept one come along (siblings.keep).
    # The same cut-off the weekly run shows by default (model.json, chosen in backtest).
    include_at = float(settings.get("threshold") or INCLUDE_AT)
    parts = automation.study_part_rescue(mem, list(wc.values()), include_at)
    keep = {p for p, v in mem.items() if v["p"] >= automation.MEMBRANE_FLOOR}
    by_paper: dict[str, list[str]] = defaultdict(list)
    for p in ids:
        by_paper[truth[p]["paper"]].append(p)
    rest = {p: {"with": sorted(set(by_paper[truth[p]["paper"]]) - {p})} for p in ids if p not in keep}
    cores = automation._cores(ids)
    keep |= set(siblings.keep(rest, {p: v["p"] for p, v in mem.items()}, 1.01, cores, keep))
    props, stats = automation.propose(kb, ids, conf, model, keep=keep, parts=parts)
    for p in props:
        p["membrane"] = (mem.get(p["pdb"]) or {}).get("p", 0.0)
    ruled = automation.strand_rules(kb)
    if ruled:
        try:
            conflicts = automation._conflicts(dbx, kb, ruled)
            automation.apply_rules(props, kb, ruled, *automation.rule_inputs(props, ruled), conf, conflicts)
        except Exception as err:
            print(f"automation: curators' rules not applied ({err})")
    props.sort(key=lambda p: p["pdb"])
    automation.add_listings(props, dbx, summaries=S)
    decisions = automation_decisions(props, ids, mem, awaiting, kb.sg_group, include_at)
    label = os.environ.get("MPSTRUC_BLIND_LABEL") or f"auto-{_sha()}"
    path = d / f"{label}.json"
    write_json(path, decisions)
    print(f"automation on {split}: {len(props)} placed of {len(ids)}; wrote {path}")
    if do_score:
        run_score(split, str(path), label)
    return path


# ---------------------------------------------------------------- report

def baseline_md(scores: dict[str, dict], frozen: dict, label: str) -> str:
    rep = frozen.get("report") or {}
    L = ["# Blind curation harness: automation baseline", "",
         f"Generated by `python -m mpstruc.blind automation <split>` for each split (decisions `{label}`), scored by",
         "`python -m mpstruc.blind score`. Aggregate numbers only (public PDB and mpstruc data).", "",
         "## Set-up", "",
         "* mpstruc truth: the 25 Nov 2026 copy (`data/mpstruc.json`).",
         "* Lag check (listed Jan-Jun 2026 releases per committed copy of data/mpstruc.json):", ""]
    for x in rep.get("lag") or []:
        jj = {k: v for k, v in x["byMonth"].items() if k <= "2026-06"}
        L.append(f"  * {x['snapshot']}: Jan-Jun {sum(jj.values())} ({', '.join(f'{k[5:]}: {v}' for k, v in jj.items())});"
                 f" Sep {x['byMonth'].get('2026-09', 0)}, Oct {x['byMonth'].get('2026-10', 0)}")
    L += ["", "  Jan-Jun 2026 barely changed after 2 Oct (later months kept growing), so those weeks are taken as fully curated.", "",
          "| Split | Weeks (release Wednesdays) | SCREEN weeks | SCREEN | listed in SCREEN | uncertain | LISTING | siblings | slices |",
          "|---|---|---|---|---|---|---|---|---|"]
    for s in SPLITS:
        x = (rep.get("splits") or {}).get(s) or {}
        c = x.get("counts") or {}
        L.append(f"| {s} | {x.get('weeks', ['?'])[0]} to {x.get('weeks', ['?'])[-1]} | {', '.join(x.get('screen_weeks', []))} | "
                 f"{c.get('screen')} | {c.get('screen_listed')} | {c.get('screen_uncertain')} | {c.get('listing')} | "
                 f"{c.get('siblings')} | {c.get('slices')} |")
    L += ["", "Dropped from SCREEN: structures whose paper belongs to another split: "
          + ", ".join(f"{s} {((rep.get('splits') or {}).get(s) or {}).get('counts', {}).get('dropped_other_split')}" for s in SPLITS)
          + "; entries with no protein entity (weeks over 350 releases): "
          + ", ".join(f"{s} {((rep.get('splits') or {}).get(s) or {}).get('counts', {}).get('dropped_not_protein')}" for s in SPLITS) + ".",
          "", "## How the automation is run blind", "",
          "* KB: mpstruc without the split's papers and without every entry released on or after the split's first week.",
          "* Inclusion: the membrane likelihood (`membrane.score_structures`, with the blinded mpstruc as context);",
          f"  `include` = likelihood >= model.json threshold (else {INCLUDE_AT}) and the paper is out (`window_candidates`); `include_confidence` = the likelihood.",
          "  Structures at the 10% floor or above (and same-protein structures of their paper) are placed and drafted,",
          "  as the weekly job does.",
          "* Placement: `automation.propose` (one batch: the weekly job re-checks 26 weeks), the curators' barrel rules,",
          "  then `automation.add_listings` for the text.",
          "* Caveat: 'uncertain' includes unlisted structures the membrane model scores >= 0.5 (with the full mpstruc as",
          "  context), the same model the automation includes by, so the automation's false positives mostly land in",
          "  'uncertain' and its plain SCREEN precision is close to 1 by construction; the row 'uncertain counted as wrong'",
          "  is the pessimistic bound. Blind curators are not scored on 'uncertain' structures either way.",
          "* Slices: a paper's structures stay in one slice, so a slice holding a large fragment-screen paper exceeds 70.",
          "* Caveat: learned tables (`ligand_usage.json`, `style_lexicon.json`, `template_rules.json`, `model.json`,",
          "  `membrane_model.json`) were fitted on mpstruc data that can include these structures' official entries.", "",
          "## Results", ""]
    hdr = "| Metric | " + " | ".join(SPLITS) + " |"
    L += [hdr, "|---|" + "---|" * len(SPLITS)]

    def row(name, fn):
        vals = []
        for s in SPLITS:
            try:
                vals.append(fn(scores[s]))
            except Exception:
                vals.append("n/a")
        L.append(f"| {name} | " + " | ".join(str(v) for v in vals) + " |")
    row("SCREEN precision", lambda m: m["screen"]["precision"])
    row("SCREEN recall", lambda m: m["screen"]["recall"])
    row("SCREEN F1", lambda m: m["screen"]["f1"])
    row("SCREEN TP / FP / FN", lambda m: f"{m['screen']['tp']} / {m['screen']['fp']} / {m['screen']['fn']}")
    row("uncertain included", lambda m: f"{m['screen']['uncertain']['included']}/{m['screen']['uncertain']['n']}")
    row("SCREEN precision, uncertain counted as wrong", lambda m: m["screen"]["precision_uncertain_as_not"])
    row("SCREEN recall at likelihood >= 0.1", lambda m: next(c["recall"] for c in m["screen"]["by_confidence"] if c["at"] == 0.1))
    row("SCREEN precision at >= 0.1", lambda m: next(c["precision"] for c in m["screen"]["by_confidence"] if c["at"] == 0.1))
    row("LISTING structures (listed)", lambda m: m["listing"]["n_listed"])
    f = lambda k: (lambda m: f"{m['listing']['fields'][k]['pct']}%" if k in m["listing"]["fields"] else "n/a")
    for k, name in (("included", "included"), ("family", "family"), ("subfamily", "subfamily"), ("kind", "kind"),
                    ("master", "master / parent PDB"), ("placement", "whole placement"), ("name", "name exact"),
                    ("species", "species exact"), ("species_same_organism", "species same organism"),
                    ("domain", "domain"), ("host", "host exact"), ("host_same_organism", "host same organism"),
                    ("resolution", "resolution text"), ("method", "method line"),
                    ("related_line_under_entry", "related line under the right entry"),
                    ("related_line_exact", "related line wording exact"), ("own_line", "related structure's own line exact")):
        row(name, f(k))
    row("name token F1", lambda m: m["listing"]["fields"]["name"]["f1"])
    row("method token F1", lambda m: m["listing"]["fields"]["method"]["f1"])
    row("related wording token F1", lambda m: m["listing"]["fields"]["related_line_wording"]["f1"])
    row("extra related lines", lambda m: m["listing"]["fields"].get("related_line_extra", {}).get("n", 0))
    L += ["", "Kind confusion (mpstruc -> automation):", ""]
    for s in SPLITS:
        if s in scores:
            L.append(f"* {s}: " + ", ".join(f"{k} {v}" for k, v in scores[s]["listing"]["kind_confusion"].items()))
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------- CLI

def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.blind", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    pr = sub.add_parser("prepare")
    pr.add_argument("--refresh", action="store_true", help="draw the weeks' releases and paper assignment again")
    k = sub.add_parser("kb")
    k.add_argument("split")
    k.add_argument("query", nargs="?")
    k.add_argument("--pdb")
    k.add_argument("--subfamily")
    k.add_argument("--uniprot", nargs="+")
    k.add_argument("--limit", type=int, default=10)
    k.add_argument("--full", action="store_true", help="show every daughter of each family")
    k.add_argument("--json", action="store_true")
    sc = sub.add_parser("score")
    sc.add_argument("split")
    sc.add_argument("decisions")
    sc.add_argument("--out", choices=("text", "json"), default="text")
    sc.add_argument("--label")
    mg = sub.add_parser("merge")
    mg.add_argument("split")
    mg.add_argument("label")
    au = sub.add_parser("automation")
    au.add_argument("split")
    au.add_argument("--no-score", action="store_true")
    rl = sub.add_parser("relabel", help="mark unlisted no-UniProt structures with 3+ hydrophobic segments 'uncertain'")
    rl.add_argument("split", choices=[s for s in SPLITS if s != "test"])
    rp = sub.add_parser("report", help="write reports/blind/baseline.md from the auto-<sha> scores")
    rp.add_argument("--label", help="decisions label (default: auto-<current short sha>)")
    a = ap.parse_args(argv)
    if a.cmd == "prepare":
        print(json.dumps(prepare(a.refresh)["splits"], indent=1))
    elif a.cmd == "kb":
        kb = load_json(split_dir(a.split) / "kb.json")
        ups = a.uniprot
        if a.pdb and not any(e for e in kb_search(kb, pdb=a.pdb)):
            ent = rcsb.entry_entities([a.pdb.upper()]).get(a.pdb.upper()) or {}
            ups = sorted({u for x in ent.get("polymer_entities") or []
                          for u in (x.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or []})
            print(f"{a.pdb.upper()} is not in the blinded mpstruc; entries with its UniProt proteins "
                  f"({', '.join(ups) or 'none'}):")
            res = kb_search(kb, uniprot=ups, limit=a.limit) if ups else []
        else:
            res = kb_search(kb, a.query, a.pdb, a.subfamily, ups, a.limit)
        if a.json:
            print(json.dumps(res, ensure_ascii=False, indent=1))
        else:
            print(format_results(res, a.full))
    elif a.cmd == "score":
        run_score(a.split, a.decisions, a.label, a.out == "json")
    elif a.cmd == "merge":
        merge(a.split, a.label)
    elif a.cmd == "relabel":
        relabel_no_uniprot(a.split)
    elif a.cmd == "automation":
        run_automation(a.split, not a.no_score)
    elif a.cmd == "report":
        label = a.label or f"auto-{_sha()}"
        scores = {s: load_json(BLIND_DIR / s / f"score-{label}.json") for s in SPLITS
                  if (BLIND_DIR / s / f"score-{label}.json").exists()}
        REPORT_DIR.mkdir(parents=True, exist_ok=True)
        (REPORT_DIR / "baseline.md").write_text(baseline_md(scores, load_json(BLIND_DIR / "splits.json"), label),
                                                encoding="utf-8")
        print(f"wrote {REPORT_DIR / 'baseline.md'}")


if __name__ == "__main__":
    main(sys.argv[1:])
