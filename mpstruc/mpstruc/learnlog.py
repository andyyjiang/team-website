"""Learning log: what the automation drafted against what official mpstruc listed.

Curators write the listings in their own document and enter them in official
mpstruc themselves; the automation's drafts (data/candidates.json) and the
curators' saved decisions and edits (data/curation.json) are not what gets
uploaded. The ground truth is the official export. Each time it changes, this
module compares the previous snapshot of data/mpstruc.json with the new one
and appends one record per difference to an append-only dataset:

    data/learning/pairs.jsonl       one JSON object per line (sorted keys, compact)
    data/learning/snapshots.jsonl   one line per snapshot compared (what was new)

Record types ("type"):
  pair     a structure newly in mpstruc that the automation had suggested: its
           last draft before the snapshot (placement, subfamily, owner, rule,
           confidence, membrane score and the listing fields, plus the
           candidates.json version it came from), the curators' decision and
           edits if any, the official listing, and "match" (field by field)
  miss     newly in mpstruc, never suggested in any candidates.json version
           read nor in data/curation.json: the official listing only
  change   an existing listing mpstruc moved or edited ("before" / "after",
           changed fields only)
  removed  a structure mpstruc no longer lists

Each record carries the snapshot it was found in ("snapshot": lastEdit,
"snapshotSha": the first 12 hex digits of that data/mpstruc.json's
meta.sha256). Records are deduplicated by (type, pdb, snapshotSha), and an
arrival is not recorded twice for a structure whose last record is an arrival.

Drafts come from git: the newest data/candidates.json committed before the
new snapshot (HEAD for a live run; the commit before the snapshot's commit
when backfilling) that suggested the structure, else the draft the curators'
decision saved in data/curation.json. Curator decisions come from
data/curation.json at the same commit (never written here).

    python -m mpstruc.learnlog record     # HEAD:data/mpstruc.json -> data/mpstruc.json (daily / weekly)
    python -m mpstruc.learnlog backfill   # every snapshot in git history (idempotent)
    python -m mpstruc.learnlog summary    # agreement per field -> reports/learning.md
"""
from __future__ import annotations

import argparse
import html
import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path
from typing import Callable, Iterable, Iterator

from .report import ROOT

REPO = ROOT.parent
PAIRS = REPO / "data" / "learning" / "pairs.jsonl"
SNAPS = REPO / "data" / "learning" / "snapshots.jsonl"
MP, CANDS, CUR = "data/mpstruc.json", "data/candidates.json", "data/curation.json"
ARRIVALS = ("pair", "miss")
# Listing fields compared field by field (official key in data/mpstruc.json, draft key in mp)
FIELDS = (("name", "name"), ("species", "species"), ("domain", "taxonomicDomain"),
          ("host", "expressedInSpecies"), ("res", "resolution"), ("desc", "description"))
KIND = {"p": "parent", "d": "daughter", "parent": "parent", "daughter": "daughter"}
_PDB_AT_END = re.compile(r"([0-9][A-Z0-9]{3})\s*$")
_PDB_IN_TEXT = re.compile(r"(?<![A-Za-z0-9])([0-9](?=[A-Z0-9]{0,2}[A-Z])[A-Z0-9]{3})(?![A-Za-z0-9])")


# ---------------------------------------------------------------- text

def text(s) -> str | None:
    """Listing text in one form for drafts (mpstruc markup, '<br />', '&Aring;') and the
    site file (sanitised HTML with PDB links): entities decoded, line breaks as '\\n',
    links and other tags dropped except <sub>, <sup> and <i> (mpstruc's own style)."""
    if s is None:
        return None
    s = str(s)
    s = re.sub(r"(?i)<br\s*/?>", "\n", s)
    s = re.sub(r"(?i)</?(?!(?:sub|sup|i)\b)[a-z][^>]*>", "", s)
    s = html.unescape(s).replace("\xa0", " ")
    lines = [re.sub(r"[ \t]+", " ", ln).strip() for ln in s.split("\n")]
    out = "\n".join(ln for ln in lines if ln)
    return out or None


def _plain(s) -> str:
    return re.sub(r"<[^>]+>", "", text(s) or "").lower()


def _num(s):
    try:
        return round(float(str(s).replace("Å", "").strip()), 2)
    except (TypeError, ValueError):
        return None


def line_for(desc: str | None, pdb: str) -> str | None:
    """The description line naming pdb at its end (a related line), else any line naming it."""
    lines = (desc or "").split("\n")
    for ln in lines:
        m = _PDB_AT_END.search(ln)
        if m and m.group(1) == pdb:
            return ln
    return next((ln for ln in lines if pdb in _PDB_IN_TEXT.findall(ln)), None)


# ---------------------------------------------------------------- snapshots

def flatten(doc: dict) -> dict[str, dict]:
    """data/mpstruc.json -> {PDB: compact official listing}. A structure listed in several
    places keeps its first entry (parents and daughters before related codes, those before
    codes only named in a description)."""
    out: dict[str, dict] = {}
    rel: dict[str, dict] = {}
    named: dict[str, dict] = {}
    for g in doc.get("groups") or []:
        for sg in g.get("subgroups") or []:
            where = {"subgroup": sg.get("k"), "subgroupName": text(sg.get("name"))}
            for p in sg.get("parents") or []:
                for e in [p, *(p.get("d") or [])]:
                    pdb = (e.get("pdb") or "").upper()
                    kind = KIND.get(e.get("kind"), "daughter" if e is not p else "parent")
                    bib = (e.get("bib") or [{}])[0] or {}
                    desc = text(e.get("desc"))
                    row = {"kind": kind, **where, "name": text(e.get("name")), "species": text(e.get("species")),
                           "domain": e.get("domain"), "host": text(e.get("host")), "res": e.get("res"), "desc": desc,
                           "pmid": bib.get("pmid"), "doi": bib.get("doi"),
                           "related": sorted({r.upper() for r in e.get("rel") or []})}
                    if kind == "daughter":
                        row["owner"] = (p.get("pdb") or "").upper()
                    out.setdefault(pdb, {k: v for k, v in row.items() if v not in (None, [], "")})
                    for r in e.get("rel") or []:
                        r = r.upper()
                        rel.setdefault(r, {"kind": "related", **where, "owner": pdb, "ownerKind": kind,
                                           "line": line_for(desc, r)})
                    for code in _PDB_IN_TEXT.findall(desc or ""):
                        if code != pdb:
                            ln = line_for(desc, code)
                            m = _PDB_AT_END.search(ln or "")
                            # 'relatedLine': written as a related line ('..., 2.90 Å: 32FD') though
                            # the export does not list the code among the entry's related PDB entries
                            named.setdefault(code, {"kind": "description", **where, "owner": pdb, "line": ln,
                                                    "relatedLine": True if m and m.group(1) == code else None})
    for src in (rel, named):
        for k, v in src.items():
            out.setdefault(k, {kk: vv for kk, vv in v.items() if vv not in (None, "")})
    return out


def snap_id(doc: dict) -> dict:
    m = doc.get("meta") or {}
    return {"snapshot": m.get("lastEdit"), "snapshotSha": (m.get("sha256") or "")[:12]}


def _listing_core(v: dict) -> tuple:
    return v.get("kind"), v.get("owner"), _plain(v.get("subgroupName"))


# ---------------------------------------------------------------- drafts and decisions

def draft_of(c: dict) -> dict:
    """The automation's suggestion, compactly (candidates.json shape)."""
    mp = c.get("mp") or {}
    bib = mp.get("bibliography") or {}
    d = {k: c.get(k) for k in ("placement", "subgroup", "subgroupName", "ownerPdb", "rule", "confidence", "membrane")}
    d["alternatives"] = [a.get("name") for a in (c.get("alternatives") or [])[:3] if isinstance(a, dict)]
    if mp:
        d["mp"] = {**{dk: text(mp.get(dk)) for _, dk in FIELDS},
                   "relatedLine": text(mp.get("relatedLine")), "pmid": bib.get("pubMedId") or c.get("pmid"),
                   "doi": bib.get("doi") or c.get("doi")}
    return _compact(d)


def curator_of(e: dict, sg_names: dict[str, str]) -> dict:
    """A curator's decision on the structure (data/curation.json entry), compactly."""
    d = {k: e.get(k) for k in ("status", "reasonCode", "placement", "subgroup", "owner", "by")}
    if e.get("subgroup"):
        d["subgroupName"] = sg_names.get(e["subgroup"])
    d["auto"] = bool(e.get("auto")) or e.get("by") == "mpstruc-automation" or None
    d["pushed"] = (e.get("pushed") or {}).get("at") if isinstance(e.get("pushed"), dict) else (True if e.get("pushed") else None)
    d["submitted"] = True if e.get("submitted") else None
    ed = e.get("mpEdited")
    if isinstance(ed, dict):
        bib = ed.get("bibliography") or {}
        d["mpEdited"] = _compact({**{dk: text(ed.get(dk)) for _, dk in FIELDS},
                                  "pmid": bib.get("pubMedId"), "doi": bib.get("doi"),
                                  "related": ed.get("related") or None})
    return _compact(d)


def _compact(d: dict) -> dict:
    return {k: v for k, v in d.items() if v not in (None, "", [], {})}


def match(draft: dict, truth: dict) -> dict:
    """Field-by-field agreement of a draft with the official listing (only fields both can have).
    A related suggestion counts as placed right when mpstruc wrote it as a related line in the
    owner's description without listing the code as a related entry (truth "relatedLine")."""
    m: dict = {"placement": draft.get("placement") == truth["kind"]
               or (draft.get("placement") == "related" and bool(truth.get("relatedLine")))}
    if draft.get("subgroupName") or draft.get("subgroup"):
        m["subgroup"] = _plain(draft.get("subgroupName")) == _plain(truth.get("subgroupName"))
    if truth["kind"] != "parent" and truth.get("owner"):
        m["owner"] = (draft.get("ownerPdb") or "").upper() == truth["owner"]
    mp = draft.get("mp")
    if not mp:
        return m
    if truth["kind"] in ("parent", "daughter"):
        for tk, dk in FIELDS:
            if tk == "res":
                m[tk] = _num(mp.get(dk)) == _num(truth.get(tk))
            else:
                m[tk] = _plain(mp.get(dk)) == _plain(truth.get(tk))
        m["pmid"] = str(mp.get("pmid") or "") == str(truth.get("pmid") or "")
        m["doi"] = (mp.get("doi") or "").lower() == (truth.get("doi") or "").lower()
    elif truth.get("line") and mp.get("relatedLine"):
        m["line"] = _plain(mp["relatedLine"]) == _plain(truth["line"])
    return m


# ---------------------------------------------------------------- records

def records(prev: dict, new: dict, drafts: Iterable[tuple[str, dict]], curation: dict | None,
            known: dict[str, str] | None = None) -> tuple[list[dict], dict]:
    """The records for one snapshot change. Pure.

    prev / new: data/mpstruc.json documents. drafts: (version id, candidates.json document),
    newest first (read lazily; every version is read only when something is new).
    known: {pdb: type of its last record} already in the dataset. Returns (records, counts)."""
    sid = snap_id(new)
    a, b = flatten(prev), flatten(new)
    sg_names = {k: v.get("subgroupName") for v in b.values() for k in [v.get("subgroup")] if k}
    known = known or {}
    out: list[dict] = []
    arrived = sorted(p for p in b if p not in a and known.get(p) not in ARRIVALS)
    if arrived:
        want = set(arrived)
        found: dict[str, list] = {}  # pdb -> [version, candidate, versions suggesting it, version meta]
        seen_versions = 0
        for vid, doc in drafts:
            seen_versions += 1
            vmeta = {"generated": (doc or {}).get("generated"), "snapshot": (doc or {}).get("snapshot")}
            for c in (doc or {}).get("candidates") or []:
                p = (c.get("pdb") or "").upper() if isinstance(c, dict) else ""
                if p not in want:
                    continue
                if p not in found:
                    found[p] = [vid, c, 1, vmeta]
                    continue
                f = found[p]
                f[2] += 1
                # the newest version wins, but one with a drafted listing beats one without
                if not f[1].get("mp") and c.get("mp"):
                    f[0], f[1], f[3] = vid, c, vmeta
        ents = {k.upper(): v for k, v in ((curation or {}).get("entries") or {}).items() if isinstance(v, dict)}
        for p in arrived:
            truth = b[p]
            rec = {"pdb": p, **sid, "official": truth}
            cur = ents.get(p)
            if cur:
                rec["curator"] = curator_of(cur, sg_names)
            if p in found:
                vid, c, n, vmeta = found[p]
                rec.update(type="pair", draft={**draft_of(c), "version": vid, "versions": n, **vmeta})
            elif cur and (cur.get("mp") or cur.get("suggested")):
                draft = draft_of({"mp": cur.get("mp") if isinstance(cur.get("mp"), dict) else None,
                                  "placement": cur.get("suggested"), "subgroup": cur.get("suggestedSubgroup"),
                                  "subgroupName": sg_names.get(cur.get("suggestedSubgroup")),
                                  "ownerPdb": cur.get("suggestedOwner"), "membrane": cur.get("membrane")})
                rec.update(type="pair", draft={**draft, "version": "curation"})
            else:
                rec.update(type="miss")
            if rec["type"] == "pair":
                rec["match"] = match(rec["draft"], truth)
                if cur and cur.get("placement") and cur.get("status") in ("editing", "approved") \
                        and not (cur.get("auto") or cur.get("by") == "mpstruc-automation"):
                    rec["curatorMatch"] = match({"placement": cur.get("placement"),
                                                 "subgroupName": sg_names.get(cur.get("subgroup")),
                                                 "ownerPdb": cur.get("owner")}, truth)
            out.append(rec)
        counts_versions = seen_versions
    else:
        counts_versions = 0
    for p in sorted(set(a) & set(b)):
        x, y = a[p], b[p]
        diff = sorted(k for k in set(x) | set(y) if k != "subgroup" and
                      ((_plain(x.get(k)) != _plain(y.get(k))) if k != "res" else (_num(x.get(k)) != _num(y.get(k)))))
        if diff:
            out.append({"type": "change", "pdb": p, **sid, "fields": diff,
                        "before": {k: x.get(k) for k in diff}, "after": {k: y.get(k) for k in diff},
                        "official": {k: y.get(k) for k in ("kind", "subgroupName", "owner") if y.get(k)}})
    for p in sorted(set(a) - set(b)):
        if known.get(p) != "removed":
            out.append({"type": "removed", "pdb": p, **sid, "before": a[p]})
    for r in out:
        if r.get("draft"):
            r["draft"] = _compact(r["draft"])
    counts = dict(Counter(r["type"] for r in out))
    counts["versionsRead"] = counts_versions
    return out, counts


# ---------------------------------------------------------------- dataset

def dumps(rec: dict) -> str:
    return json.dumps(rec, sort_keys=True, ensure_ascii=False, separators=(",", ":"))


def read_jsonl(path: Path) -> list[dict]:
    if not path.exists():
        return []
    return [json.loads(ln) for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]


def last_types(rows: list[dict]) -> dict[str, str]:
    """{pdb: type of its last arrival or removal record}."""
    out: dict[str, str] = {}
    for r in rows:
        if r.get("type") in (*ARRIVALS, "removed"):
            out[r["pdb"]] = r["type"]
    return out


def append(path: Path, rows: list[dict], new: list[dict]) -> list[dict]:
    """Append records not in the dataset yet (by type, pdb and snapshot). Returns those added."""
    have = {(r.get("type"), r.get("pdb"), r.get("snapshotSha")) for r in rows}
    add = [r for r in new if (r["type"], r["pdb"], r["snapshotSha"]) not in have]
    if add:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("a", encoding="utf-8") as f:
            for r in add:
                f.write(dumps(r) + "\n")
    return add


def log_snapshot(path: Path, prev: dict, new: dict, counts: dict) -> bool:
    sid, pid = snap_id(new), snap_id(prev)
    rows = read_jsonl(path)
    if any(r.get("snapshotSha") == sid["snapshotSha"] and r.get("prevSha") == pid["snapshotSha"] for r in rows):
        return False
    m = new.get("meta") or {}
    line = {**sid, "timestamp": m.get("timestamp"), "prev": pid["snapshot"], "prevSha": pid["snapshotSha"],
            **{k: v for k, v in counts.items() if k != "versionsRead"}}
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as f:
        f.write(dumps(line) + "\n")
    return True


def record(prev: dict, new: dict, drafts: Iterable[tuple[str, dict]], curation: dict | None,
           pairs: Path = PAIRS, snaps: Path = SNAPS) -> dict:
    """Compare two snapshots and append what is new to the dataset. Returns counts."""
    pm, nm = prev.get("meta") or {}, new.get("meta") or {}
    if (pm.get("lastEdit") or "") > (nm.get("lastEdit") or "~"):
        return {"skipped": f"new snapshot (lastEdit {nm.get('lastEdit')}) is older than the previous one"}
    if pm.get("sha256") == nm.get("sha256") or \
            (pm.get("contentSha256") and pm.get("contentSha256") == nm.get("contentSha256")):
        return {"skipped": "same snapshot"}
    rows = read_jsonl(pairs)
    recs, counts = records(prev, new, drafts, curation, last_types(rows))
    logged = [r.get("snapshot") or "" for r in read_jsonl(snaps)]
    if logged and max(logged) > (pm.get("lastEdit") or ""):
        # The previous copy is older than a snapshot already logged (a weekly run fell back to a
        # saved fixture and rolled data/mpstruc.json back): its edits were logged against the newer
        # copy already, so the same edit (pdb, fields, after) is not recorded again.
        seen = {(r["pdb"], tuple(r.get("fields") or ()), dumps(r.get("after") or {}))
                for r in rows if r.get("type") == "change"}
        recs = [r for r in recs if r["type"] != "change" or
                (r["pdb"], tuple(r.get("fields") or ()), dumps(r.get("after") or {})) not in seen]
        counts = {**dict(Counter(r["type"] for r in recs)), "versionsRead": counts.get("versionsRead", 0)}
    added = append(pairs, rows, recs)
    log_snapshot(snaps, prev, new, counts)
    return {**counts, "added": len(added)}


# ---------------------------------------------------------------- git

def _git(*args: str, repo: Path = REPO) -> str:
    return subprocess.run(["git", "-C", str(repo), *args], capture_output=True, text=True, check=True).stdout


def git_json(ref: str, path: str, repo: Path = REPO) -> dict | None:
    try:
        return json.loads(_git("show", f"{ref}:{path}", repo=repo))
    except (subprocess.CalledProcessError, ValueError):
        return None


def git_versions(ref: str, path: str, repo: Path = REPO) -> list[tuple[str, str]]:
    """[(commit, ISO date)] of the commits reachable from ref that changed path, newest first."""
    try:
        out = _git("log", "--format=%H %cI", ref, "--", path, repo=repo)
    except subprocess.CalledProcessError:
        return []
    return [tuple(ln.split()) for ln in out.splitlines() if ln.strip()]


def git_drafts(ref: str, repo: Path = REPO, limit: int = 200) -> Iterator[tuple[str, dict]]:
    """candidates.json versions reachable from ref, newest first, each blob once."""
    seen = set()
    for h, _ in git_versions(ref, CANDS, repo)[:limit]:
        try:
            blob = _git("rev-parse", f"{h}:{CANDS}", repo=repo).strip()
        except subprocess.CalledProcessError:
            continue
        if blob in seen:
            continue
        seen.add(blob)
        doc = git_json(h, CANDS, repo)
        if doc is not None:
            yield h[:12], doc


def git_snapshots(repo: Path = REPO) -> list[tuple[str, dict]]:
    """Distinct data/mpstruc.json snapshots in first-parent history, oldest first (by meta.sha256)."""
    out, seen = [], set()
    for h, _ in reversed(git_versions("HEAD", MP, repo)):
        doc = git_json(h, MP, repo)
        sha = ((doc or {}).get("meta") or {}).get("sha256")
        if not doc or not sha or sha in seen:
            continue
        seen.add(sha)
        out.append((h, doc))
    return out


def backfill(repo: Path = REPO, pairs: Path = PAIRS, snaps: Path = SNAPS,
             log: Callable[[str], None] = print) -> list[dict]:
    """Record every pair of consecutive snapshots in git history (oldest first)."""
    snapsh = git_snapshots(repo)
    results = []
    for (_, prev), (h, new) in zip(snapsh, snapsh[1:]):
        cur = git_json(f"{h}^", CUR, repo)
        res = record(prev, new, git_drafts(f"{h}^", repo), cur, pairs, snaps)
        log(f"{snap_id(prev)['snapshot']} -> {snap_id(new)['snapshot']} ({h[:7]}): {res}")
        results.append(res)
    return results


# ---------------------------------------------------------------- summary

def summary(rows: list[dict]) -> dict:
    """Agreement per field over the dataset's pair records, and the counts by type."""
    pairs = [r for r in rows if r.get("type") == "pair"]
    fields: dict[str, list[int]] = {}
    for r in pairs:
        for k, v in (r.get("match") or {}).items():
            f = fields.setdefault(k, [0, 0])
            f[0] += bool(v)
            f[1] += 1
    conf = Counter(f"{(r.get('draft') or {}).get('placement')} -> {r['official']['kind']}" for r in pairs)
    cur = [r for r in pairs if r.get("curatorMatch")]
    cfields: dict[str, list[int]] = {}
    for r in cur:
        for k, v in r["curatorMatch"].items():
            f = cfields.setdefault(k, [0, 0])
            f[0] += bool(v)
            f[1] += 1
    return {"types": dict(sorted(Counter(r.get("type") for r in rows).items())),
            "missKinds": dict(sorted(Counter(r["official"]["kind"] for r in rows if r.get("type") == "miss").items())),
            "fields": dict(sorted(fields.items())), "placement": dict(conf.most_common()),
            "curatorFields": dict(sorted(cfields.items())),
            "snapshots": sorted({r.get("snapshot") for r in rows if r.get("snapshot")})}


def summary_md(s: dict) -> str:
    def pct(a, n):
        return f"{a}/{n} ({100 * a / n:.0f}%)" if n else "-"
    lines = ["# What the automation drafted vs what official mpstruc listed",
             "", "Built by `python -m mpstruc.learnlog summary` from `data/learning/pairs.jsonl` "
             "(one record per structure newly in mpstruc, per edit mpstruc made, per removal).",
             "Curators enter listings in mpstruc from their own document, so the official listing is the truth here.",
             "", f"Snapshots compared: {', '.join(s['snapshots']) or 'none yet'}", "",
             "| Records | Count |", "|---|---|"]
    lines += [f"| {k} | {v} |" for k, v in s["types"].items()]
    if s["missKinds"]:
        lines += ["", "Misses (in mpstruc, never suggested) by how mpstruc lists them: " +
                  ", ".join(f"{k} {v}" for k, v in s["missKinds"].items())]
    lines += ["", "## Automation draft vs official, per field", "", "| Field | Agrees |", "|---|---|"]
    lines += [f"| {k} | {pct(*v)} |" for k, v in s["fields"].items()]
    lines += ["", "## Placement (draft -> official)", "", "| Draft -> official | Count |", "|---|---|"]
    lines += [f"| {k} | {v} |" for k, v in s["placement"].items()]
    if s["curatorFields"]:
        lines += ["", "## Curators' saved placement vs official", "", "| Field | Agrees |", "|---|---|"]
        lines += [f"| {k} | {pct(*v)} |" for k, v in s["curatorFields"].items()]
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- CLI

def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.learnlog")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("record", help="compare the committed data/mpstruc.json with the rebuilt one")
    r.add_argument("--prev", default="HEAD", help="git ref of the previous snapshot (default HEAD), or a file")
    r.add_argument("--new", default=str(REPO / MP))
    sub.add_parser("backfill", help="record every snapshot change in git history")
    s = sub.add_parser("summary", help="agreement per field -> reports/learning.md")
    s.add_argument("--out", default=str(ROOT / "reports" / "learning.md"))
    args = ap.parse_args(argv)
    if args.cmd == "record":
        prev = json.loads(Path(args.prev).read_text()) if Path(args.prev).is_file() else git_json(args.prev, MP)
        new = json.loads(Path(args.new).read_text(encoding="utf-8"))
        if prev is None:
            print("no previous snapshot to compare with")
            return 0
        # Drafts and decisions as committed before this run (the weekly run rewrites
        # data/candidates.json before this step; the committed one is what curators saw).
        cur = git_json("HEAD", CUR)
        if cur is None and (REPO / CUR).exists():
            cur = json.loads((REPO / CUR).read_text(encoding="utf-8"))
        print(f"learning log: {record(prev, new, git_drafts('HEAD'), cur)}")
    elif args.cmd == "backfill":
        backfill()
    else:
        s = summary(read_jsonl(PAIRS))
        Path(args.out).write_text(summary_md(s), encoding="utf-8")
        print(json.dumps(s["types"]))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
