"""The daily data-issue recheck: every structure's data issues, recomputed against
today's mpstruc export and fresh PDB / PubMed facts, so an issue that was fixed
(mpstruc corrected a resolution, the PDB updated a citation) disappears from the
site the next day, even on days mpstruc itself did not change.

    python -m mpstruc.issues refresh   # recheck; rewrite data/mpstruc.json's flags only when they changed
    python -m mpstruc.issues init      # start data/issues_resolved.json (first-seen dates from git history)

`refresh` runs the same checks as `python -m mpstruc.web` (mpstruc.integrity:
the offline checks on the export, the RCSB holdings / GraphQL and PubMed
checks online; network calls are batched and cached under mpstruc/cache, which
is empty in GitHub Actions, so the job always sees fresh facts; about 80 s cold).
It only touches the data issues: each entry's "flags" and meta.flagCounts in
data/mpstruc.json (nothing else in the file changes), and data/issues_resolved.json.
It refuses to patch a data/mpstruc.json built from a different export (its
meta.contentSha256 must be the export's), so flags always match the listings shown.

A lookup that fails (network error, an error reply, or a sudden drop of more than
half of an online check's issues) never clears issues: that check's previous
findings are kept, entry by entry, and the run says so.

data/issues_resolved.json is the small record behind the site's "Fixed in mpstruc
on <date>" notes and the "Recently fixed" list:
    {"updated": day, "last": {"date", "fixed", "new", "kept"},
     "open": {id: {"k", "pdb", "check", "sev", "msg", "first", "fp"}},
     "resolved": [{"pdb", "k", "check", "sev", "msg", "first", "fixed", "by"}]}   # last 90 days
An issue's id is "<entry PDB ID>|<check>|<related PDB ID or empty>", so a renumbered
key or a reworded message is the same issue. "by" says why it went away: "mpstruc"
(mpstruc edited the entry: its fingerprint "fp" changed, or an offline check),
"pdb" (the PDB / PubMed record changed; mpstruc's entry is as it was) or "removed"
(the entry is no longer in mpstruc). Both files are written only when something
changed, so a quiet day makes no commit.
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import re
import subprocess
import sys
from dataclasses import asdict
from pathlib import Path
from typing import Callable

from . import integrity
from .model import Database, load
from .report import source_xml
from .web import OUT, flag_counts, flags_from_findings

LEDGER = OUT.parent / "issues_resolved.json"
KEEP_DAYS = 90
# The online checks, by the findings each produces. When one fails, the previous
# flags of these checks are kept.
ONLINE = {
    "check_obsolete": {"pdb_id_case", "pdb_unreleased", "pdb_obsolete", "pdb_unknown"},
    "check_against_pdb": {"pubmed_id_not_found", "pubmed_title_mismatch", "pubmed_id_conflict", "doi_conflict",
                          "citation_differs_from_pdb", "pdb_id_points_elsewhere", "citation_preprint",
                          "citation_ids_wrong", "pdb_title_mismatch", "resolution_vs_method",
                          "resolution_differs_from_pdb"},
}
ONLINE_CHECK_NAMES = set().union(*ONLINE.values())
# A drop larger than this share (and at least MASS_MIN issues) in one run is taken as a
# broken lookup, not a wave of fixes; --accept-drop overrides it.
MASS_SHARE, MASS_MIN = 0.5, 25
_RELATED_RE = re.compile(r"^Related (\S+): ")


# ---------------------------------------------------------------- site file

def site_entries(doc: dict):
    """Every parent and daughter record of data/mpstruc.json."""
    for g in doc.get("groups") or []:
        for sg in g.get("subgroups") or []:
            for p in sg.get("parents") or []:
                yield p
                yield from p.get("d") or []


def saved_flags(doc: dict) -> dict[str, list]:
    return {e["k"]: e["flags"] for e in site_entries(doc) if e.get("flags")}


def fingerprint(e: dict) -> str:
    """mpstruc's own fields of one entry (not its key, data issues, PDB facts or daughters)."""
    own = {k: v for k, v in e.items() if k not in ("k", "flags", "x", "d")}
    return hashlib.sha1(json.dumps(own, sort_keys=True, ensure_ascii=False).encode()).hexdigest()[:12]


def set_flags(doc: dict, flags: dict[str, list]) -> int:
    """Put flags into the site file in place; returns how many entries changed."""
    n = 0
    for e in site_entries(doc):
        new = flags.get(e["k"]) or None
        if new != e.get("flags"):
            n += 1
            if new:
                e["flags"] = new
            else:
                e.pop("flags", None)
    return n


def dump_site(doc: dict) -> str:
    """The way mpstruc.web writes data/mpstruc.json."""
    return json.dumps(doc, ensure_ascii=False, separators=(",", ":"))


# ---------------------------------------------------------------- the checks

def compute(db: Database, previous: dict[str, list] | None = None, online: bool = True,
            online_checks: list[Callable] | None = None, accept_drop: bool = False) -> tuple[dict, dict, dict]:
    """(flags, flagCounts, failed) for today's export.

    previous: the flags data/mpstruc.json has now ({key: flags}). For each online
    check that fails (raises, or drops more than half of its issues at once), the
    previous flags of that check are kept for entries that still exist; failed
    maps the check's name to why.
    """
    previous = previous or {}
    findings = [asdict(f) for chk in integrity.OFFLINE_CHECKS for f in chk(db)]
    failed: dict[str, str] = {}
    keep: set[str] = set()
    for chk in (online_checks if online_checks is not None else integrity.ONLINE_CHECKS) if online else []:
        name = chk.__name__
        names = ONLINE.get(name, set())
        try:
            got = [f if isinstance(f, dict) else asdict(f) for f in chk(db)]
        except Exception as ex:  # noqa: BLE001 - any failed lookup keeps the old findings
            failed[name] = f"{type(ex).__name__}: {ex}"[:300]
            keep |= names
            continue
        before = sum(1 for fl in previous.values() for f in fl if f[1] in names)
        after = sum(len(fl) for fl in flags_from_findings(got).values())
        if not accept_drop and before >= MASS_MIN and after < before * (1 - MASS_SHARE):
            failed[name] = f"{before} issues fell to {after} in one run; taken as a failed lookup (--accept-drop to accept)"
            keep |= names
            continue
        findings += got
    flags = flags_from_findings(findings)
    if keep:
        keys = {e.key for e in db.entries()}
        for k, fl in previous.items():
            if k not in keys:
                continue
            for f in fl:
                if f[1] in keep and f not in flags.setdefault(k, []):
                    flags[k].append(list(f))
        flags = {k: v for k, v in flags.items() if v}
    return flags, flag_counts(flags, findings), failed


# ---------------------------------------------------------------- the record of fixed issues

def issue_id(pdb: str, flag: list) -> str:
    m = _RELATED_RE.match(flag[2] or "")
    return f"{str(pdb).upper()}|{flag[1]}|{m.group(1).upper() if m else ''}"


def current_issues(doc: dict) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for e in site_entries(doc):
        for f in e.get("flags") or []:
            out.setdefault(issue_id(e["pdb"], f), {"k": e["k"], "pdb": e["pdb"].upper(), "check": f[1],
                                                   "sev": f[0], "msg": f[2], "fp": fingerprint(e)})
    return out


def empty_ledger() -> dict:
    return {"updated": None, "last": None, "open": {}, "resolved": []}


def update_ledger(ledger: dict | None, doc: dict, today: str, first_seen: dict[str, str] | None = None) -> tuple[dict, list, list]:
    """(new ledger, fixed today, new today). ledger["open"] is what was flagged at the last run."""
    ledger = json.loads(json.dumps(ledger)) if ledger else empty_ledger()
    before: dict = ledger.get("open") or {}
    now = current_issues(doc)
    fps: dict[str, set] = {}
    for e in site_entries(doc):
        fps.setdefault(e["pdb"].upper(), set()).add(fingerprint(e))
    fixed, new = [], []
    for iid, rec in before.items():
        if iid in now:
            continue
        pdb = rec.get("pdb") or iid.split("|")[0]
        if pdb not in fps:
            by = "removed"
        elif rec.get("fp") not in fps[pdb] or rec.get("check") not in ONLINE_CHECK_NAMES:
            by = "mpstruc"
        else:
            by = "pdb"
        fixed.append({"id": iid, "pdb": pdb, "k": rec.get("k"), "check": rec.get("check"), "sev": rec.get("sev"),
                      "msg": rec.get("msg"), "first": rec.get("first"), "fixed": today, "by": by})
    open_: dict[str, dict] = {}
    for iid, rec in sorted(now.items()):
        first = (before.get(iid) or {}).get("first") or (first_seen or {}).get(iid) or today
        if iid not in before and ledger.get("updated") is not None:
            new.append(iid)
        open_[iid] = {**rec, "first": first}
    cutoff = (dt.date.fromisoformat(today) - dt.timedelta(days=KEEP_DAYS)).isoformat()
    resolved = [r for r in ledger.get("resolved") or [] if (r.get("fixed") or "") >= cutoff and r.get("id") not in now]
    resolved = sorted(resolved + fixed, key=lambda r: (r["fixed"], r["pdb"], r["check"]), reverse=True)
    ledger.update({"open": open_, "resolved": resolved})
    return ledger, fixed, new


def dump_ledger(ledger: dict) -> str:
    return json.dumps(ledger, ensure_ascii=False, indent=1, sort_keys=False) + "\n"


# ---------------------------------------------------------------- refresh

def refresh(db: Database, site: Path = OUT, ledger_path: Path = LEDGER, today: str | None = None,
            online: bool = True, online_checks: list[Callable] | None = None, accept_drop: bool = False) -> dict:
    """Recheck every structure's data issues; write the files only when something changed."""
    today = today or dt.datetime.now(dt.timezone.utc).date().isoformat()
    text = site.read_text(encoding="utf-8")
    doc = json.loads(text)
    meta = doc.setdefault("meta", {})
    if meta.get("contentSha256") != db.content_sha256:
        return {"skipped": "data/mpstruc.json was built from a different mpstruc export "
                           f"(saved {str(meta.get('contentSha256'))[:12]}, export {db.content_sha256[:12]}); "
                           "rebuild it with python -m mpstruc.web first"}
    if online and not meta.get("pdbChecked", True):
        online = False  # an offline build: no online flags to compare with
    prev = saved_flags(doc)
    flags, counts, failed = compute(db, prev, online=online, online_checks=online_checks, accept_drop=accept_drop)
    changed = set_flags(doc, flags)
    if changed:
        meta["flagCounts"] = counts
    old_ledger = json.loads(ledger_path.read_text(encoding="utf-8")) if ledger_path.exists() else None
    ledger, fixed, new = update_ledger(old_ledger, doc, today)
    ledger_changed = old_ledger is None or {k: ledger[k] for k in ("open", "resolved")} != \
        {k: old_ledger.get(k) for k in ("open", "resolved")}
    if changed:
        site.write_text(dump_site(doc), encoding="utf-8")
    if ledger_changed:
        ledger["updated"] = today
        ledger["last"] = {"date": today, "fixed": len(fixed), "new": len(new), "kept": sorted(failed)}
        ledger_path.write_text(dump_ledger(ledger), encoding="utf-8")
    return {"entriesChanged": changed, "fixed": fixed, "new": new, "failed": failed,
            "open": len(ledger["open"]), "wrote": [p.name for p, w in ((site, changed), (ledger_path, ledger_changed)) if w]}


# ---------------------------------------------------------------- init (first-seen dates from git)

def first_seen_from_git(site: Path = OUT) -> dict[str, str]:
    """Issue id -> the commit date of the oldest data/mpstruc.json version that flagged it."""
    repo = site.resolve().parent.parent
    rel = site.resolve().relative_to(repo).as_posix()
    log = subprocess.run(["git", "log", "--reverse", "--format=%H %cs", "--", rel], cwd=repo,
                         capture_output=True, text=True)
    out: dict[str, str] = {}
    for line in log.stdout.split("\n"):
        if not line.strip():
            continue
        sha, day = line.split()
        show = subprocess.run(["git", "show", f"{sha}:{rel}"], cwd=repo, capture_output=True, text=True)
        try:
            doc = json.loads(show.stdout)
        except ValueError:
            continue
        for iid in current_issues(doc):
            out.setdefault(iid, day)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.issues", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("refresh", help="recheck every structure's data issues (daily)")
    r.add_argument("--site", default=str(OUT))
    r.add_argument("--ledger", default=str(LEDGER))
    r.add_argument("--xml", help="the mpstruc export (default: $MPSTRUC_XML, else the newest saved snapshot)")
    r.add_argument("--offline", action="store_true", help="only the checks on the export; keeps every online issue")
    r.add_argument("--accept-drop", action="store_true", help="accept a drop of more than half of a check's issues")
    i = sub.add_parser("init", help="start data/issues_resolved.json from data/mpstruc.json")
    i.add_argument("--site", default=str(OUT))
    i.add_argument("--ledger", default=str(LEDGER))
    i.add_argument("--no-git", action="store_true", help="first seen = today instead of from git history")
    args = ap.parse_args(argv)
    site, ledger_path = Path(args.site), Path(args.ledger)
    if args.cmd == "init":
        doc = json.loads(site.read_text(encoding="utf-8"))
        today = dt.datetime.now(dt.timezone.utc).date().isoformat()
        seen = {} if args.no_git else first_seen_from_git(site)
        ledger, _, _ = update_ledger(None, doc, today, first_seen=seen)
        ledger["updated"] = today
        ledger_path.write_text(dump_ledger(ledger), encoding="utf-8")
        print(f"wrote {ledger_path}: {len(ledger['open'])} open issues")
        return 0
    db = load(Path(args.xml) if args.xml else source_xml())
    if args.offline:
        # Offline: online checks are not run, so their previous flags are all kept.
        res = refresh(db, site, ledger_path, online=True, online_checks=[_skipped(n) for n in ONLINE],
                      accept_drop=args.accept_drop)
    else:
        res = refresh(db, site, ledger_path, accept_drop=args.accept_drop)
    if "skipped" in res:
        print(f"::warning::data issues not rechecked: {res['skipped']}")
        return 0
    for name, why in res["failed"].items():
        print(f"::warning::{name} failed ({why}); its previous data issues are kept")
    print(f"data issues rechecked: {len(res['fixed'])} fixed, {len(res['new'])} new, {res['open']} open; "
          f"{res['entriesChanged']} entries changed; wrote {', '.join(res['wrote']) or 'nothing'}")
    for f in res["fixed"]:
        print(f"  fixed ({f['by']}): {f['pdb']} {f['check']}: {f['msg']}")
    return 0


def _skipped(name: str) -> Callable:
    def chk(db):
        raise RuntimeError("not run (--offline)")
    chk.__name__ = name
    return chk


if __name__ == "__main__":
    sys.exit(main())
