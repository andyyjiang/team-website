"""The learning dataset: everything the history says about drafts vs what mpstruc listed.

`mpstruc.learnlog` appends one record per change of official mpstruc to
data/learning/pairs.jsonl (the automation's draft next to the official listing).
This module builds the secondary signals and the split around it, all from git
history and saved data, and writes the dataset report:

    data/learning/curator_edits.jsonl  one line per structure a curator decided by hand
                                       (every data/curation.json version in git, the last
                                       state of each entry): draft -> curator per field
                                       (placement, subfamily, owner, membrane, and
                                       draft `mp` -> `mpEdited` text fields), the status
                                       history, and the official listing once mpstruc has it
    data/learning/feedback.jsonl       curators' comments to the AI (data/feedback.json, every
                                       version in git), each sorted into the listing fields it
                                       is about, with the draft it commented on and the
                                       official listing once mpstruc has it
    data/learning/blind.jsonl          the blind curation rounds (cache/blind, PDB release weeks
                                       Jan-Jun 2026): per structure, mpstruc's truth next to the
                                       automation's blind decisions at the baseline and current
                                       commits. Written only where that cache exists; otherwise
                                       the committed file is kept as it is.
    data/learning/split.json           the train / held-out split (below) and its counts
    reports/learning_dataset.md        counts per field, per week, misses, rejected structures
                                       mpstruc later listed, accepted ones it does not list yet

Split (deterministic, by time). Each record gets a week: the ISO week (Monday) of
the official snapshot it was found in (pairs.jsonl: meta.lastEdit), or of the
curator's decision / the comment (curator_edits, feedback). Going back from the
newest week that brought arrivals (pair or miss records), whole weeks are held
out until they hold at least HELDOUT_FRACTION of all arrivals; the Monday of
the oldest held-out week is the cut-off, and every record dated on or after it is
held out. The cut-off moves forward as new weeks arrive (a rolling split): a rule
learned on train is scored once on the held-out weeks of the build it was made
from (split.json records the cut-off). The blind rounds keep their own frozen
split (r1, r2, r3 = train; test = held-out), so nothing scored on test is learned.

data/curation.json and data/feedback.json are read, never written.

    python -m mpstruc.learnset build [--blind-dir DIR]
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable

from . import learnlog
from .learnlog import (CUR, FIELDS, MP, PAIRS, REPO, _git, _num, _plain, dumps, flatten, git_json,
                       git_snapshots, git_versions, read_jsonl, snap_id, text)
from .report import ROOT

LEARN = REPO / "data" / "learning"
EDITS = LEARN / "curator_edits.jsonl"
FEEDBACK = LEARN / "feedback.jsonl"
BLIND = LEARN / "blind.jsonl"
SPLIT = LEARN / "split.json"
REPORT = ROOT / "reports" / "learning_dataset.md"
FB = "data/feedback.json"
HELDOUT_FRACTION = 0.25
BLIND_SPLIT = {"r1": "train", "r2": "train", "r3": "train", "test": "heldout"}
# The automation's decisions in the blind rounds (cache/blind/<split>/auto-<commit>.json):
# the setup baseline (8f82d60; byte-identical to 57fded3, the commit before round 1, where both
# were run) and the automation after round 3 (0788a40).
BLIND_AUTO = {"baseline": "8f82d60", "current": "0788a40"}
HAND_STATUSES = ("editing", "approved")
# Official field (data/mpstruc.json) -> key of a draft listing (candidates.json `mp`)
TEXT_FIELDS = dict(FIELDS)


# ---------------------------------------------------------------- dates and the split

def day(s) -> str | None:
    """'2026-10-15 18:08:31.0' / '2026-11-13T06:54:41.801Z' -> '2026-10-15'."""
    m = re.match(r"(\d{4}-\d{2}-\d{2})", str(s or ""))
    return m.group(1) if m else None


def week_of(s) -> str | None:
    d = day(s)
    if not d:
        return None
    x = dt.date.fromisoformat(d)
    return (x - dt.timedelta(days=x.weekday())).isoformat()


def cutoff_for(arrival_weeks: Iterable[str], fraction: float = HELDOUT_FRACTION) -> str | None:
    """The Monday from which records are held out: whole weeks, newest first, until they
    hold at least `fraction` of the arrivals. None when there is nothing to split."""
    c = Counter(w for w in arrival_weeks if w)
    total = sum(c.values())
    if not total or len(c) < 2:
        return None
    held, cut = 0, None
    for w in sorted(c, reverse=True):
        if cut is not None and held >= fraction * total:
            break
        held += c[w]
        cut = w
    # always leave at least one week to train on
    return cut if cut != min(c) else sorted(c)[1]


def split_of(date, cutoff: str | None) -> str:
    w = week_of(date)
    return "heldout" if cutoff and w and w >= cutoff else "train"


# ---------------------------------------------------------------- git history

def git_docs(path: str, repo: Path = REPO, ref: str = "HEAD") -> list[tuple[str, str, dict]]:
    """[(commit, ISO date, document)] of every distinct version of path, oldest first."""
    out, seen = [], set()
    for h, date in reversed(git_versions(ref, path, repo)):
        try:
            blob = _git("rev-parse", f"{h}:{path}", repo=repo).strip()
        except Exception:
            continue
        if blob in seen:
            continue
        seen.add(blob)
        doc = git_json(h, path, repo)
        if doc is not None:
            out.append((h, date, doc))
    return out


def subgroup_names(snaps: list[tuple[str, dict]]) -> list[tuple[str, dict[str, str]]]:
    """[(commit, {subgroup key: name})] per snapshot, oldest first."""
    out = []
    for h, doc in snaps:
        names = {}
        for g in doc.get("groups") or []:
            for sg in g.get("subgroups") or []:
                if sg.get("k"):
                    names[sg["k"]] = text(sg.get("name"))
        out.append((h, names))
    return out


# ---------------------------------------------------------------- curator edits

def _lines(desc) -> dict[str, str]:
    """{PDB: related line} of a description (lines ending in a PDB code)."""
    out = {}
    for ln in (text(desc) or "").split("\n"):
        m = learnlog._PDB_AT_END.search(ln)
        if m:
            out[m.group(1)] = ln
    return out


def _method(desc) -> str | None:
    first = (text(desc) or "").split("\n")[0]
    return first if first and not learnlog._PDB_AT_END.search(first) else None


def listing_view(mp: dict | None) -> dict:
    """A draft or edited listing (candidates.json / curation.json `mp` shape) as comparable fields."""
    if not isinstance(mp, dict):
        return {}
    bib = mp.get("bibliography") or {}
    v = {tk: text(mp.get(dk)) for tk, dk in FIELDS if tk != "desc"}
    v["method"] = _method(mp.get("description"))
    lines = _lines(mp.get("description"))
    for r in mp.get("related") or []:  # extra related lines the editor holds separately
        if isinstance(r, dict) and r.get("pdb"):
            lines.setdefault(str(r["pdb"]).upper(), text(", ".join(x for x in (r.get("what"), r.get("res") and f"{r['res']} Å") if x)
                                                       + f": {r['pdb']}"))
    v["relatedLines"] = lines or None
    v["pmid"] = str(bib["pubMedId"]) if bib.get("pubMedId") else None
    v["doi"] = (bib.get("doi") or "").lower() or None
    v["pdbTitle"] = text(mp.get("pdbTitle"))
    notes = mp.get("ligandNotes")
    if isinstance(notes, list) and notes:
        v["ligandNotes"] = sorted(f"{n.get('id')}:{n.get('decision')}" for n in notes if isinstance(n, dict))
    return {k: x for k, x in v.items() if x not in (None, "", [], {})}


def official_view(o: dict | None) -> dict:
    """An official listing (learnlog.flatten row) as the same comparable fields."""
    if not o:
        return {}
    v = {"placement": o.get("kind"), "subgroup": o.get("subgroupName"), "owner": o.get("owner") or None}
    if o.get("kind") in ("parent", "daughter"):
        v.update({k: o.get(k) for k in ("name", "species", "domain", "host", "res")})
        v["method"] = _method(o.get("desc"))
        v["relatedLines"] = _lines(o.get("desc")) or None
        v["pmid"] = str(o["pmid"]) if o.get("pmid") else None
        v["doi"] = (o.get("doi") or "").lower() or None
    elif o.get("line"):
        v["line"] = o["line"]
    return {k: x for k, x in v.items() if x not in (None, "", [], {})}


def same(field: str, a, b) -> bool:
    if field == "res":
        return _num(a) == _num(b)
    if field == "relatedLines":
        a, b = a or {}, b or {}
        return set(a) == set(b) and all(_plain(a[k]) == _plain(b[k]) for k in a)
    if field == "ligandNotes":
        return sorted(a or []) == sorted(b or [])
    if field == "membrane":
        return a == b
    return _plain(a) == _plain(b)


def _hand(e: dict) -> bool:
    return not (e.get("auto") or e.get("by") == "mpstruc-automation")


def curator_edits(curations: list[tuple[str, str, dict]], names: list[tuple[str, dict]],
                  snap_dates: dict[str, str], latest: dict[str, dict], arrivals: dict[str, dict]) -> list[dict]:
    """One record per structure a curator decided by hand in any data/curation.json version:
    the last hand decision, the status history, draft -> curator per field and, when mpstruc
    lists it now, which of the two agrees with the official listing. Pure but for its inputs."""
    hist = status_history(curations)
    last: dict[str, tuple[str, dict, dict[str, str]]] = {}
    snap_by_date = sorted((snap_dates[h], n) for h, n in names if h in snap_dates)
    for h, date, doc in curations:
        sg = {}
        for d, n in snap_by_date:  # subfamily keys as the snapshot of that time numbered them
            if d <= date:
                sg = n
        for pdb, e in ((doc or {}).get("entries") or {}).items():
            if not isinstance(e, dict):
                continue
            if _hand(e):
                last[pdb.upper()] = (date, e, sg)
    out = []
    for pdb in sorted(last):
        date, e, sg = last[pdb]
        draft = {"placement": e.get("suggested"), "subgroup": sg.get(e.get("suggestedSubgroup")),
                 "owner": (e.get("suggestedOwner") or "").upper() or None, "membrane": True}
        cur: dict = {}
        st = e.get("status")
        if st in HAND_STATUSES or e.get("pushed") or e.get("submitted"):
            cur.update({"placement": e.get("placement"), "subgroup": sg.get(e.get("subgroup")),
                        "owner": (e.get("owner") or "").upper() or None, "membrane": True})
        elif st == "rejected" and e.get("reasonCode") == "not_membrane":
            cur["membrane"] = False
        dv, ev = listing_view(e.get("mp")), listing_view(e.get("mpEdited"))
        if ev:
            for k in set(dv) | set(ev):
                draft.setdefault(k, dv.get(k))
                cur[k] = ev.get(k)
        draft = {k: v for k, v in draft.items() if v not in (None, "", [], {}) or k in cur}
        edits, kept = {}, []
        for k in sorted(set(cur)):
            if cur.get(k) in (None, "", [], {}) and draft.get(k) in (None, "", [], {}):
                continue
            if same(k, draft.get(k), cur.get(k)):
                kept.append(k)
            else:
                edits[k] = {"draft": draft.get(k), "curator": cur.get(k)}
        rec = {"pdb": pdb, "status": st, "reasonCode": e.get("reasonCode"), "by": e.get("by"),
               "at": e.get("at"), "edited": True if e.get("mpEdited") or e.get("edited") else None,
               "pushed": True if e.get("pushed") else None, "submitted": True if e.get("submitted") else None,
               "history": [list(x) for x in hist[pdb]], "edits": edits, "kept": kept}
        off = latest.get(pdb)
        if off:
            ov = official_view(off)
            ov["membrane"] = True
            rec["official"] = ov
            if pdb in arrivals:
                rec["arrived"] = arrivals[pdb]["snapshot"]
            agree = {}
            for k in sorted(set(edits) | set(kept)):
                if k in ov or k == "membrane":
                    agree[k] = {"draft": same(k, draft.get(k), ov.get(k)), "curator": same(k, cur.get(k), ov.get(k))}
            rec["officialAgrees"] = agree
        out.append(learnlog._compact(rec) | {"edits": edits, "kept": kept})
    return out


# ---------------------------------------------------------------- feedback

FIELD_WORDS = (
    ("placement", r"\b(daughter|related|parent|placement|place[ds]?|under)\b"),
    ("subgroup", r"\b(subfamily|sub-family|family|subgroup)\b"),
    ("membrane", r"\b(membrane|transmembrane|trans membrane|soluble)\b"),
    ("name", r"\bname[ds]?\b"),
    ("species", r"\bspecies|organism\b"),
    ("host", r"\b(host|expressed|expression)\b"),
    ("res", r"\bresolution\b"),
    ("relatedLines", r"\b(related line|missing)\b"),
    ("format", r"\b(format|wording|style)\b"),
)
CATEGORY_FIELD = {"description": "desc", "name": "name", "membrane": "membrane", "placement": "placement",
                  "subfamily": "subgroup", "subgroup": "subgroup", "species": "species", "host": "host",
                  "resolution": "res", "related": "relatedLines"}


def feedback_fields(item: dict) -> list[str]:
    """The listing fields a comment is about: its category, plus fields its words name
    (PDB codes in the text mean related lines or placement)."""
    t = (item.get("text") or "").lower()
    out = []
    cat = CATEGORY_FIELD.get((item.get("category") or "").lower(), (item.get("category") or "").lower() or None)
    if cat:
        out.append(cat)
    for f, rx in FIELD_WORDS:
        if re.search(rx, t) and f not in out:
            out.append(f)
    codes = [c for c in learnlog._PDB_IN_TEXT.findall((item.get("text") or "").upper()) if c != item.get("pdb")]
    if codes and "relatedLines" not in out:
        out.append("relatedLines")
    return out


def feedback_records(versions: list[tuple[str, str, dict]], latest: dict[str, dict], arrivals: dict[str, dict],
                     cur_now: dict) -> list[dict]:
    items: dict[str, dict] = {}
    for _, _, doc in versions:
        for it in (doc or {}).get("items") or []:
            if isinstance(it, dict) and it.get("id"):
                items[it["id"]] = it
    ents = {k.upper(): v for k, v in ((cur_now or {}).get("entries") or {}).items() if isinstance(v, dict)}
    out = []
    for fid, it in sorted(items.items(), key=lambda kv: (kv[1].get("at") or "", kv[0])):
        pdb = (it.get("pdb") or "").upper()
        ctx = it.get("context") or {}
        rec = {"id": fid, "pdb": pdb, "at": it.get("at"), "by": it.get("by"), "category": it.get("category"),
               "fields": feedback_fields(it), "text": it.get("text"), "status": it.get("status"),
               "similar": it.get("similar"),
               "draft": learnlog._compact({k: ctx.get(k) for k in ("placement", "subgroupName", "ownerPdb", "membrane",
                                                                    "name", "description", "relatedLine", "generated")}),
               "mentions": sorted({c for c in learnlog._PDB_IN_TEXT.findall((it.get("text") or "").upper())} - {pdb})}
        if pdb in ents:
            rec["curationStatus"] = ents[pdb].get("status")
        if pdb in latest:
            rec["official"] = official_view(latest[pdb])
            if pdb in arrivals:
                rec["arrived"] = arrivals[pdb]["snapshot"]
        out.append(learnlog._compact(rec))
    return out


# ---------------------------------------------------------------- blind rounds

def _bline(r: dict) -> str:
    return text(", ".join(x for x in (r.get("what"), r.get("res") and f"{r['res']} Å") if x) + f": {r.get('pdb')}") or ""


def blind_decision(d: dict | None) -> dict:
    if not d:
        return {"include": False}
    out = {"include": bool(d.get("include")), "confidence": d.get("include_confidence")}
    if d.get("include"):
        out.update({k: d.get(k) for k in ("family", "subfamily", "kind", "master_pdb", "name", "species", "domain",
                                          "host", "resolution", "method", "rule", "placement_confidence")})
        out["related"] = [_bline(r) for r in d.get("related") or [] if isinstance(r, dict)] or None
    return learnlog._compact(out) | {"include": bool(d.get("include"))}


def blind_truth(p: dict | None) -> dict:
    if not p:
        return {}
    t = {k: p.get(k) for k in ("family", "subfamily", "kind", "master_pdb", "entry_pdb", "name", "species",
                               "domain", "host", "resolution", "method")}
    t["related"] = [_bline(r) for r in p.get("related") or [] if isinstance(r, dict)] or None
    if p.get("line"):
        t["line"] = _bline(p["line"])
    return learnlog._compact(t)


def blind_match(dec: dict, truth: dict, inclusion: str) -> dict:
    m: dict = {}
    if inclusion in ("membrane", "not"):
        m["include"] = dec.get("include") == (inclusion == "membrane")
    if not truth or not dec.get("include"):
        return m
    m["family"] = _plain(dec.get("family")) == _plain(truth.get("family"))
    m["subgroup"] = _plain(dec.get("subfamily")) == _plain(truth.get("subfamily"))
    m["placement"] = dec.get("kind") == truth.get("kind")
    if truth.get("kind") != "parent":
        m["owner"] = (dec.get("master_pdb") or "").upper() == (truth.get("master_pdb") or truth.get("entry_pdb") or "")
    if truth.get("kind") in ("parent", "daughter"):
        for k in ("name", "species", "domain", "host", "method"):
            m[k] = _plain(dec.get(k)) == _plain(truth.get(k))
        m["res"] = _num(dec.get("resolution")) == _num(truth.get("resolution"))
        if truth.get("related") or dec.get("related"):
            a = {re.findall(r"(\S{4})$", x)[0]: _plain(x) for x in truth.get("related") or [] if re.findall(r"(\S{4})$", x)}
            b = {re.findall(r"(\S{4})$", x)[0]: _plain(x) for x in dec.get("related") or [] if re.findall(r"(\S{4})$", x)}
            m["relatedLines"] = a == b
    return m


def blind_records(blind_dir: Path, autos: dict[str, str] = BLIND_AUTO) -> list[dict] | None:
    """Per structure of every blind split: truth and the automation's decisions. None
    when the cache is not there."""
    if not (blind_dir / "splits.json").exists():
        return None
    from .blind import _pick
    out = []
    for split, part in BLIND_SPLIT.items():
        d = blind_dir / split
        if not (d / "truth.json").exists():
            continue
        truth = json.loads((d / "truth.json").read_text(encoding="utf-8"))
        decs = {}
        for a, commit in dict(autos).items():
            f = d / f"auto-{commit}.json"
            if f.exists():
                decs[a] = {x["pdb"].upper(): x for x in json.loads(f.read_text(encoding="utf-8")) if isinstance(x, dict)}
        for pdb in sorted(truth):
            t = truth[pdb]
            rec = {"pdb": pdb, "round": split, "split": part, "released": t.get("released"), "paper": t.get("paper"),
                   "roles": t.get("roles"), "inclusion": t.get("inclusion"), "listed": bool(t.get("listed")),
                   "membraneModel": t.get("membraneModel"), "auto": {}, "match": {}}
            listing = t.get("listed")
            tv = None
            for a, dd in decs.items():
                raw = dd.get(pdb)
                dec = blind_decision(raw)
                if not listing:
                    dec = {k: v for k, v in dec.items() if k in ("include", "confidence")}
                rec["auto"][a] = dec
                tv = blind_truth(_pick(t, raw)) if listing else {}
                rec["match"][a] = blind_match(dec, tv, t.get("inclusion"))
            if listing:
                rec["truth"] = tv if tv is not None else blind_truth(_pick(t, None))
                rec["placements"] = len(t.get("placements") or [])
            out.append(learnlog._compact(rec) | {"listed": bool(t.get("listed"))})
    return out


# ---------------------------------------------------------------- statuses vs mpstruc

def status_history(curations: list[tuple[str, str, dict]]) -> dict[str, list[tuple]]:
    """{pdb: [(day, status, reasonCode, 'hand'|'auto'), ...]} over all curation versions (changes only)."""
    hist: dict[str, list] = defaultdict(list)
    for h, date, doc in curations:
        for pdb, e in ((doc or {}).get("entries") or {}).items():
            if not isinstance(e, dict):
                continue
            st = (e.get("status"), e.get("reasonCode"), "hand" if _hand(e) else "auto")
            if not hist[pdb.upper()] or hist[pdb.upper()][-1][1:] != st:
                hist[pdb.upper()].append((day(e.get("at")) or day(date), *st))
    return hist


def rejected_later_listed(hist: dict, latest: dict, arrivals: dict, baseline: set) -> list[dict]:
    out = []
    for pdb in sorted(hist):
        rej = [h for h in hist[pdb] if h[1] == "rejected"]
        if not rej or pdb not in latest:
            continue
        o = latest[pdb]
        out.append({"pdb": pdb, "rejected": rej[0][0], "reason": rej[0][2], "byWhom": rej[0][3],
                    "statusNow": hist[pdb][-1][1], "arrived": (arrivals.get(pdb) or {}).get("snapshot")
                    or ("before 2026-10-02" if pdb in baseline else None),
                    "official": f"{o.get('kind')}" + (f" of {o['owner']}" if o.get("owner") else "") +
                                f" in {o.get('subgroupName')}"})
    return out


def checked_day(meta: dict) -> str | None:
    """The day of the newest download (meta.timestamp 'Thu Dec 03 13:32:32 PST 2026'), else lastEdit."""
    m = re.match(r"\w{3} (\w{3}) (\d{1,2}) [\d:]+ \S+ (\d{4})", str(meta.get("timestamp") or ""))
    if m:
        try:
            return dt.datetime.strptime(" ".join(m.groups()), "%b %d %Y").date().isoformat()
        except ValueError:
            pass
    return day(meta.get("lastEdit"))


def accepted_not_listed(cur_now: dict, latest: dict, snapshot_day: str | None) -> list[dict]:
    """Hand decisions in Editing / approved / submitted / pushed that mpstruc does not list.
    daysWaiting: from the decision to the newest download (None when decided after it)."""
    out = []
    for pdb, e in sorted(((cur_now or {}).get("entries") or {}).items()):
        if not isinstance(e, dict) or not _hand(e):
            continue
        st = e.get("status")
        stage = "pushed" if e.get("pushed") else "submitted" if e.get("submitted") else st
        if st not in HAND_STATUSES and stage not in ("pushed", "submitted"):
            continue
        if pdb.upper() in latest:
            continue
        since = day(e.get("at"))
        wait = (dt.date.fromisoformat(snapshot_day) - dt.date.fromisoformat(since)).days \
            if since and snapshot_day else None
        wait = wait if wait is not None and wait >= 0 else None
        out.append({"pdb": pdb.upper(), "stage": stage, "since": since, "released": e.get("released"),
                    "placement": e.get("placement"), "owner": e.get("owner") or None, "daysWaiting": wait})
    return out


# ---------------------------------------------------------------- build

def write_jsonl(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(dumps(r) + "\n" for r in rows), encoding="utf-8")


def _agree(rows: Iterable[dict], key: str = "match") -> dict[str, list[int]]:
    f: dict[str, list[int]] = {}
    for r in rows:
        for k, v in (r.get(key) or {}).items():
            x = f.setdefault(k, [0, 0])
            x[0] += bool(v)
            x[1] += 1
    return dict(sorted(f.items()))


def build(repo: Path = REPO, blind_dir: Path | None = None, log=print) -> dict:
    pairs = read_jsonl(PAIRS if repo == REPO else repo / "data" / "learning" / "pairs.jsonl")
    learn = repo / "data" / "learning"
    snaps = git_snapshots(repo)
    snap_dates = {}
    for h, _ in snaps:
        snap_dates[h] = _git("show", "-s", "--format=%cI", h, repo=repo).strip()
    names = subgroup_names(snaps)
    mp_path = repo / MP
    latest_doc = json.loads(mp_path.read_text(encoding="utf-8")) if mp_path.exists() else (snaps[-1][1] if snaps else {})
    latest = flatten(latest_doc)
    baseline = set(flatten(snaps[0][1])) if snaps else set()
    arrivals = {}
    for r in pairs:
        if r.get("type") in learnlog.ARRIVALS and r["pdb"] not in arrivals:
            arrivals[r["pdb"]] = r
    curations = git_docs(CUR, repo)
    cur_now = json.loads((repo / CUR).read_text(encoding="utf-8")) if (repo / CUR).exists() else \
        (curations[-1][2] if curations else {})
    fbs = git_docs(FB, repo)
    if (repo / FB).exists():
        fbs.append(("worktree", "", json.loads((repo / FB).read_text(encoding="utf-8"))))

    # split
    cutoff = cutoff_for(week_of(r.get("snapshot")) for r in pairs if r.get("type") in learnlog.ARRIVALS)
    edits = curator_edits(curations, names, snap_dates, latest, arrivals)
    for r in edits:
        r["split"] = split_of(r.get("at"), cutoff)
    fb = feedback_records(fbs, latest, arrivals, cur_now)
    for r in fb:
        r["split"] = split_of(r.get("at"), cutoff)
    write_jsonl(learn / "curator_edits.jsonl", edits)
    write_jsonl(learn / "feedback.jsonl", fb)
    blind = blind_records(blind_dir) if blind_dir else None
    if blind is not None:
        write_jsonl(learn / "blind.jsonl", blind)
    else:
        blind = read_jsonl(learn / "blind.jsonl")
    held_snaps = sorted({r["snapshotSha"] for r in pairs if split_of(r.get("snapshot"), cutoff) == "heldout"})
    weeks = Counter(week_of(r.get("snapshot")) for r in pairs if r.get("type") in learnlog.ARRIVALS)
    counts = {
        "pairs.jsonl": dict(Counter(f"{r['type']}:{split_of(r.get('snapshot'), cutoff)}" for r in pairs)),
        "curator_edits.jsonl": dict(Counter(r["split"] for r in edits)),
        "feedback.jsonl": dict(Counter(r["split"] for r in fb)),
        "blind.jsonl": dict(Counter(f"{r['round']}:{r['split']}" for r in blind)),
    }
    split = {"rule": "ISO weeks (Monday) of the snapshot's lastEdit (pairs.jsonl) or of the decision / comment "
                     "date (curator_edits, feedback); newest weeks held out until they hold at least "
                     f"{HELDOUT_FRACTION:.0%} of the arrival (pair + miss) records; records dated on or after the "
                     "cut-off are held out. Blind rounds: r1, r2, r3 train, test held out.",
             "heldoutFraction": HELDOUT_FRACTION, "cutoff": cutoff,
             "arrivalWeeks": [{"week": w, "arrivals": n, "split": split_of(w, cutoff)} for w, n in sorted(weeks.items())],
             "heldoutSnapshots": held_snaps, "blind": BLIND_SPLIT,
             "counts": {k: dict(sorted(v.items())) for k, v in counts.items()}}
    (learn / "split.json").write_text(json.dumps(split, indent=1, sort_keys=True, ensure_ascii=False) + "\n",
                                      encoding="utf-8")
    hist = status_history(curations)
    snapshot_day = checked_day(latest_doc.get("meta") or {})
    ctx = {"pairs": pairs, "cutoff": cutoff, "edits": edits, "feedback": fb, "blind": blind, "split": split,
           "rejectedListed": rejected_later_listed(hist, latest, arrivals, baseline),
           "acceptedMissing": accepted_not_listed(cur_now, latest, snapshot_day),
           "everApprovedRejected": sorted(p for p, h in hist.items()
                                          if any(x[1] == "approved" for x in h) and h[-1][1] == "rejected"),
           "snapshot": (latest_doc.get("meta") or {}).get("lastEdit"), "checked": snapshot_day, "curVersions": len(curations),
           "fbVersions": len(fbs), "snaps": [snap_id(d) | {"commit": h[:7]} for h, d in snaps]}
    out = repo / "mpstruc" / "reports" / "learning_dataset.md" if repo != REPO else REPORT
    out.write_text(report_md(ctx), encoding="utf-8")
    res = {"cutoff": cutoff, **{k: sum(v.values()) for k, v in counts.items()}}
    log(f"learning dataset: {res}")
    return res


# ---------------------------------------------------------------- report

def _pct(a, n):
    return f"{a}/{n} ({100 * a / n:.0f}%)" if n else "-"


def report_md(c: dict) -> str:
    pairs, cutoff = c["pairs"], c["cutoff"]
    sp = lambda r: split_of(r.get("snapshot"), cutoff)  # noqa: E731
    types = Counter((r["type"], sp(r)) for r in pairs)
    L = ["# The learning dataset: automation drafts vs official mpstruc", "",
         "Built by `python -m mpstruc.learnset build` from git history and saved data "
         "(after `python -m mpstruc.learnlog backfill` / `record`). Curators write listings in their own "
         "document and enter them in official mpstruc themselves, so **official mpstruc is the truth**; the "
         "automation's drafts (`data/candidates.json`) and the curators' saved decisions (`data/curation.json`) "
         "are compared with it.", "",
         f"Latest official snapshot: {c['snapshot']}. Snapshots in git: " +
         ", ".join(f"{s['snapshot'][:10]} ({s['commit']})" for s in c["snaps"]) + ".", "",
         "## Files", "",
         "| File | What one line is | Train | Held-out |", "|---|---|---|---|"]
    tr = lambda t: types[(t, "train")]  # noqa: E731
    ho = lambda t: types[(t, "heldout")]  # noqa: E731
    L += [f"| `data/learning/pairs.jsonl` ({t}) | {d} | {tr(t)} | {ho(t)} |" for t, d in (
        ("pair", "structure newly in mpstruc that the automation drafted: draft, official listing, match per field"),
        ("miss", "structure newly in mpstruc the automation never drafted"),
        ("change", "existing listing mpstruc edited or moved"),
        ("removed", "structure mpstruc stopped listing"))]
    ec = Counter(r["split"] for r in c["edits"])
    fc = Counter(r["split"] for r in c["feedback"])
    bc = Counter(r["split"] for r in c["blind"])
    L += [f"| `data/learning/curator_edits.jsonl` | structure a curator decided by hand ({c['curVersions']} curation.json "
          f"versions): draft -> curator per field | {ec['train']} | {ec['heldout']} |",
          f"| `data/learning/feedback.jsonl` | curator comment to the AI, sorted into fields | {fc['train']} | {fc['heldout']} |",
          f"| `data/learning/blind.jsonl` | structure of a blind round (Jan-Jun 2026 releases): truth vs automation "
          f"baseline {BLIND_AUTO['baseline']} and current {BLIND_AUTO['current']} | {bc['train']} | {bc['heldout']} |", ""]
    # split
    L += ["## Train / held-out split", "",
          f"Deterministic and by time. Each record's week is the ISO week (Monday) of the official snapshot it was "
          f"found in, or of the curator's decision / comment. Going back from the newest week, whole weeks are held "
          f"out until they hold at least {HELDOUT_FRACTION:.0%} of the arrivals (pair + miss records). "
          f"**Cut-off: {cutoff or 'none (too little data)'}**; everything dated on or after it is held out "
          "(`data/learning/split.json` lists the cut-off, the held-out snapshots and the counts). The cut-off rolls "
          "forward as daily checks add weeks; a rule learned on train is scored once on the held-out weeks of the "
          "build it was learned from. The blind rounds keep their frozen split: r1, r2, r3 train, test held out.", "",
          "| Week | Arrivals | Split |", "|---|---|---|"]
    L += [f"| {w['week']} | {w['arrivals']} | {w['split']} |" for w in c["split"]["arrivalWeeks"]]
    # per week
    L += ["", "## Per snapshot", "",
          "| Snapshot (lastEdit) | Week | Split | Drafted (pair) | with full listing text | Never drafted (miss) | "
          "Edits/moves (change) | Removed |", "|---|---|---|---|---|---|---|---|"]
    by_snap: dict[str, list] = defaultdict(list)
    for r in pairs:
        by_snap[r["snapshot"]].append(r)
    for s in sorted(by_snap):
        rs = by_snap[s]
        t = Counter(r["type"] for r in rs)
        full = sum(1 for r in rs if r["type"] == "pair" and "name" in (r.get("match") or {}))
        L.append(f"| {s[:16]} | {week_of(s)} | {split_of(s, cutoff)} | {t['pair']} | {full} | {t['miss']} | "
                 f"{t['change']} | {t['removed']} |")
    # per field
    prs = [r for r in pairs if r["type"] == "pair"]
    a_tr, a_ho, a_all = _agree(r for r in prs if sp(r) == "train"), _agree(r for r in prs if sp(r) == "heldout"), _agree(prs)
    L += ["", "## Automation draft vs official, per field", "",
          "Exact agreement after decoding markup and lowercasing; resolution compared as a number. Text fields "
          "(name ... doi) exist only where mpstruc lists the structure as a parent or daughter; `line` is the "
          "related line where mpstruc writes one.", "",
          "| Field | Train | Held-out | All |", "|---|---|---|---|"]
    L += [f"| {k} | {_pct(*a_tr.get(k, (0, 0)))} | {_pct(*a_ho.get(k, (0, 0)))} | {_pct(*v)} |" for k, v in a_all.items()]
    conf = Counter(f"{(r.get('draft') or {}).get('placement')} -> {r['official']['kind']}" for r in prs)
    L += ["", "Placement, draft -> official: " + ", ".join(f"{k} {v}" for k, v in conf.most_common()) + "."]
    cm = _agree(prs, "curatorMatch")
    if cm:
        L += ["", "Curators' saved decisions vs official (structures decided by hand before they appeared): " +
              ", ".join(f"{k} {_pct(*v)}" for k, v in cm.items()) + "."]
    # misses
    miss = [r for r in pairs if r["type"] == "miss"]
    drafted = {r["pdb"] for r in prs}
    sib = [r for r in miss if r["official"].get("owner") in drafted]
    L += ["", "## Misses: in mpstruc, never drafted", "",
          f"{len(miss)} structures. By how mpstruc lists them: " +
          ", ".join(f"{k} {v}" for k, v in sorted(Counter(r['official']['kind'] for r in miss).items())) + ". "
          f"{len(sib)} sit under a structure the automation did draft (siblings it left out: "
          f"{', '.join(r['pdb'] for r in sib) or 'none'}). The rest are under entries the automation never drafted; "
          "the history analysis found those to be older releases (2011-2025) mpstruc added from its back catalogue, "
          "outside the automation's 26-week PDB window, so the weekly search could not have drafted them. They are "
          "still full truth listings to run the listing code on blind.", "",
          "Top subfamilies: " + ", ".join(f"{k} {v}" for k, v in Counter(
              r['official'].get('subgroupName') for r in miss).most_common(8)) + ".", "",
          "| Snapshot | Misses |", "|---|---|"]
    ms: dict[str, list] = defaultdict(list)
    for r in miss:
        ms[r["snapshot"][:10]].append(r["pdb"])
    L += [f"| {s} | {', '.join(v)} |" for s, v in sorted(ms.items())]
    # edits and moves by mpstruc
    ch = [r for r in pairs if r["type"] == "change"]
    if ch:
        L += ["", "## Listings mpstruc corrected itself", "", "| Snapshot | PDB | Fields |", "|---|---|---|"]
        L += [f"| {r['snapshot'][:10]} | {r['pdb']} | {', '.join(r['fields'])} |" for r in ch]
    # rejected later in mpstruc
    rl = c["rejectedListed"]
    L += ["", "## Rejected, but mpstruc lists it", "",
          f"{len(rl)} structures were rejected in some data/curation.json version and are in the latest official "
          "snapshot (the official listing wins over the curation status).", ""]
    if rl:
        L += ["| PDB | First rejected | Reason | By | Status now | In mpstruc since | Official listing |",
              "|---|---|---|---|---|---|---|"]
        L += [f"| {r['pdb']} | {r['rejected']} | {r['reason']} | {r['byWhom']} | {r['statusNow']} | "
              f"{(r['arrived'] or '-')[:10]} | {r['official']} |" for r in rl]
    # accepted not in mpstruc
    am = c["acceptedMissing"]
    L += ["", "## Accepted by curators, not in mpstruc yet", "",
          f"{len(am)} structures are in Editing, approved, submitted or pushed in data/curation.json but not in the "
          f"latest snapshot (lastEdit {(c['snapshot'] or '')[:10]}, still the same export when last downloaded on "
          f"{c['checked']}). Days = from the decision to that download; '-' = decided after it.", ""]
    if am:
        L += ["| PDB | Stage | Since | Days | Released | Placement |", "|---|---|---|---|---|---|"]
        L += [f"| {r['pdb']} | {r['stage']} | {r['since']} | {r['daysWaiting'] if r['daysWaiting'] is not None else '-'} | {r['released'] or '-'} | "
              f"{r['placement'] or '-'}{(' of ' + r['owner']) if r.get('owner') else ''} |" for r in am]
    if c["everApprovedRejected"]:
        L += ["", "Approved once and later rejected: " + ", ".join(c["everApprovedRejected"]) + "."]
    # curator edits
    ed = c["edits"]
    fe = Counter(k for r in ed for k in r["edits"])
    fk = Counter(k for r in ed for k in r["kept"])
    oa: dict[str, list[int]] = {}
    for r in ed:
        for k, v in (r.get("officialAgrees") or {}).items():
            x = oa.setdefault(k, [0, 0, 0])
            x[0] += v["draft"]
            x[1] += v["curator"]
            x[2] += 1
    L += ["", "## Curator edits (secondary signal)", "",
          f"{len(ed)} structures decided by hand in any of the {c['curVersions']} data/curation.json versions "
          f"({', '.join(f'{k} {v}' for k, v in sorted(Counter(r['status'] for r in ed).items()))}). "
          "Per field: how often the curator changed the automation's value, and kept it. Curator edits are not "
          "the truth (curators upload from their own document); they are a hint where mpstruc has not listed the "
          "structure yet.", "", "| Field | Changed | Kept | Reached mpstruc: draft right | curator right |",
          "|---|---|---|---|---|"]
    for k in sorted(set(fe) | set(fk)):
        x = oa.get(k)
        L.append(f"| {k} | {fe[k]} | {fk[k]} | {_pct(x[0], x[2]) if x else '-'} | {_pct(x[1], x[2]) if x else '-'} |")
    # feedback
    fb = c["feedback"]
    L += ["", "## Curator feedback (secondary signal)", "",
          f"{len(fb)} comments ({c['fbVersions']} data/feedback.json versions). Fields each is about "
          "(a comment can name several):", "", "| Field | Comments | PDB |", "|---|---|---|"]
    byf: dict[str, list] = defaultdict(list)
    for r in fb:
        for f in r["fields"]:
            byf[f].append(r["pdb"])
    L += [f"| {f} | {len(v)} | {', '.join(v)} |" for f, v in sorted(byf.items())]
    inmp = [r for r in fb if r.get("official")]
    if inmp:
        L += ["", "Commented structures mpstruc lists now: " + "; ".join(
            f"{r['pdb']} ({r['official'].get('placement')}" + (f" of {r['official']['owner']}" if r['official'].get('owner') else "")
            + ")" for r in inmp) + "."]
    # blind
    bl = c["blind"]
    if bl:
        L += ["", "## Blind rounds (reused)", "",
              "PDB release weeks 7 Jan - 17 Jun 2026, curated blind and scored against mpstruc "
              "(`mpstruc/mpstruc/blind.py`, `reports/blind_learning.md`). Per structure: mpstruc's truth and the "
              f"automation's decisions at the setup baseline (`baseline`, {BLIND_AUTO['baseline']}, identical to 57fded3 "
              f"before round 1) and after round 3 (`current`, {BLIND_AUTO['current']}). Caveat from the blind report: "
              "the baseline's test totals were seen while the rules were made, and `current` on r1-r3 is scored on "
              "the rounds its rules came from (an optimistic train score). Scored here with the simple exact-match "
              "rules of this report, so the rates differ from the blind report's own scorer.", "",
              "| Round | Split | Structures | Listed in mpstruc | Membrane / not / uncertain |", "|---|---|---|---|---|"]
        for rd in BLIND_SPLIT:
            rs = [r for r in bl if r["round"] == rd]
            if rs:
                inc = Counter(r.get("inclusion") for r in rs)
                L.append(f"| {rd} | {BLIND_SPLIT[rd]} | {len(rs)} | {sum(r['listed'] for r in rs)} | "
                         f"{inc['membrane']} / {inc['not']} / {inc['uncertain']} |")
        L += ["", "| Field | " + " | ".join(f"{a} train | {a} held-out" for a in BLIND_AUTO) + " |",
              "|---|" + "---|" * (2 * len(BLIND_AUTO))]
        ag = {(a, s): _agree(((r.get("match") or {}).get(a) and {"match": r["match"][a]} or {}) for r in bl
                             if r["split"] == s) for a in BLIND_AUTO for s in ("train", "heldout")}
        keys = sorted({k for v in ag.values() for k in v})
        for k in keys:
            L.append(f"| {k} | " + " | ".join(_pct(*ag[(a, s)].get(k, (0, 0))) for a in BLIND_AUTO
                                              for s in ("train", "heldout")) + " |")
        L += ["", "`include` is scored on structures mpstruc lists or that are clearly not membrane proteins "
              "(uncertain ones are left out); the other fields on listed structures the automation included."]
    L += ["", "## Using it", "",
          "* Learn rules only from train records; score a change once on the held-out ones, as the blind rounds did.",
          "* Truth is the `official` field. `curator` / `mpEdited` and feedback are hints, weighted below mpstruc.",
          "* The daily check appends to `pairs.jsonl`; `learnset build` rebuilds the other files and this report.",
          "* The time split is small today: grow it with the daily check before trusting per-field rates under ~30."]
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------- CLI

def main(argv: list[str] | None = None) -> int:
    from . import rcsb
    ap = argparse.ArgumentParser(prog="python -m mpstruc.learnset")
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="curator edits, feedback, blind rounds, split and the dataset report")
    b.add_argument("--blind-dir", default=str(rcsb.CACHE_DIR / "blind"),
                   help="cache/blind of the blind rounds (kept as committed when missing)")
    args = ap.parse_args(argv)
    build(blind_dir=Path(args.blind_dir))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
