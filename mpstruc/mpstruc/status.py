"""Which suggestions and curator decisions official mpstruc lists now: the cheap
status step shared by the daily check and the weekly run.

Curators write listings in their own document and enter them in official
mpstruc themselves, so the only ground truth for "is it in mpstruc" is the
newest official export. This module answers that from the export alone (no
PDB search, no drafting; well under a minute):

    python -m mpstruc.status changed           # did mpstruc change since data/mpstruc.json? (exit 0 yes, 10 no;
                                               # any other code is an error, never 'unchanged')
    python -m mpstruc.status refresh           # rewrite candidates.json "inMpstruc" + data/mpstruc_status.json

`changed` compares the export's content digest (model.content_digest: the
SHA-256 with the download time blanked) with data/mpstruc.json's
meta.contentSha256. A saved file from before that field counts as changed once
unless its lastEdit is newer than the export's. An export whose lastEdit is
older than the saved one (a stale fallback copy) never counts as changed.

`refresh` uses the same "where is it in mpstruc" logic as the weekly run
(automation.in_mpstruc, on a KB built from the export only) for:
  - data/candidates.json "inMpstruc": the earlier list plus every current
    suggestion mpstruc now has (as an entry, a related code, or only named in
    a description). The file is rewritten only when that list changes.
  - data/mpstruc_status.json: counts of suggestions / in Editing / approved /
    pushed / submitted structures in mpstruc and not, and per structure in
    mpstruc (or confirmed by curators) where it is and since which snapshot
    this check first saw it there. data/curation.json is read, never written.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import sys
from pathlib import Path

from .model import Database, load
from .report import ROOT, source_xml

SITE_DATA = ROOT.parent / "data"
STATUS = "data/mpstruc_status.json"
# Exit code of `changed` for 'mpstruc has not changed'. Not 1, which a crash (ImportError, a bad
# data/mpstruc.json) also returns: the daily job must fail on those, not read them as 'unchanged'.
UNCHANGED = 10


# ---------------------------------------------------------------- change check

def changed(meta_saved: dict | None, db: Database) -> tuple[bool, str]:
    """(changed?, why) for a freshly loaded export against data/mpstruc.json's meta."""
    meta_saved = meta_saved or {}
    new_edit = db.meta.get("lastDatabaseEditDate") or ""
    old_edit = meta_saved.get("lastEdit") or ""
    if old_edit and new_edit and new_edit < old_edit:
        return False, f"the export (lastEdit {new_edit}) is older than the saved snapshot ({old_edit})"
    saved = meta_saved.get("contentSha256")
    if saved:
        if saved == db.content_sha256:
            return False, f"mpstruc unchanged (lastEdit {new_edit or '?'})"
        return True, f"mpstruc changed (lastEdit {old_edit or '?'} -> {new_edit or '?'})"
    if meta_saved.get("sha256") and meta_saved["sha256"] == db.sha256:
        return False, "same file as the saved snapshot"
    return True, "the saved snapshot has no content digest yet (rebuilt once to add it)"


# ---------------------------------------------------------------- status

def where(db: Database, ids) -> dict[str, dict]:
    """{pdb: where official mpstruc has it} for those of ids it has (automation.in_mpstruc)."""
    from .automation import build_kb, in_mpstruc, mentioned_in_descriptions
    kb = build_kb(db, {})  # placements only: no PDB summaries needed
    return {r["pdb"]: r for r in in_mpstruc(kb, mentioned_in_descriptions(db), sorted({i.upper() for i in ids}))}


def _snapshot(db: Database) -> dict:
    m = db.meta
    return {"timestamp": m.get("timeStamp"), "lastEdit": m.get("lastDatabaseEditDate"),
            "contentSha256": db.content_sha256}


def _tracks(e: dict) -> list[str]:
    st = e.get("status")
    out = [st] if isinstance(st, str) else []
    if e.get("pushed"):
        out.append("pushed")
    if e.get("submitted"):
        out.append("submitted")
    return out


def refresh(db: Database, cands: dict | None, curation: dict | None, prev_status: dict | None,
            checked: str) -> tuple[dict | None, bool, dict]:
    """Returns (candidates document, whether its inMpstruc changed, status document). Pure."""
    cand_list = (cands or {}).get("candidates") or []
    old_in = (cands or {}).get("inMpstruc") or []
    ents = (curation or {}).get("entries") or {}
    ents = {k.upper(): v for k, v in ents.items() if isinstance(v, dict)} if isinstance(ents, dict) else {}
    sugg = {c["pdb"].upper() for c in cand_list if isinstance(c, dict) and c.get("pdb")}
    ids = sugg | {r["pdb"].upper() for r in old_in if isinstance(r, dict) and r.get("pdb")} | set(ents)
    found = where(db, ids)

    changed_cands = False
    if cands is not None:
        keep = [r for r in old_in if isinstance(r, dict) and r.get("pdb") and r["pdb"].upper() in found]
        seen = {r["pdb"].upper() for r in keep}
        # earlier rows are refreshed in place (an entry can move), new ones appended in PDB order
        keep = [found[r["pdb"].upper()] for r in keep] + [found[p] for p in sorted(sugg & set(found) - seen)]
        if keep != old_in:
            cands = {**cands, "inMpstruc": keep}
            changed_cands = True

    snap = _snapshot(db)
    prev = (prev_status or {}).get("structures") or {}
    rows, counts = {}, {}

    def count(track: str, listed: bool) -> None:
        c = counts.setdefault(track, {"all": 0, "inMpstruc": 0})
        c["all"] += 1
        c["inMpstruc"] += listed

    for pdb in sorted(ids):
        tracks = (["suggestion"] if pdb in sugg else []) + _tracks(ents.get(pdb, {}))
        hit = found.get(pdb)
        # Suggestions count a code only named in a description (as the weekly run does); the
        # site's curator views (approved, pushed) count only an entry or a related code.
        for t in tracks:
            count(t, bool(hit) and (t == "suggestion" or hit["as"] != "description"))
        if not tracks or not (hit or set(tracks) & {"editing", "approved"}):
            continue
        row = {"tracks": tracks}
        if hit:
            since = (prev.get(pdb) or {}).get("since") if (prev.get(pdb) or {}).get("in") else None
            row["in"] = {k: hit[k] for k in ("as", "ownerPdb", "subgroupName") if hit.get(k)}
            row["since"] = since or snap["lastEdit"]
        rows[pdb] = row
    status = {"checked": checked, "snapshot": snap, "counts": dict(sorted(counts.items())), "structures": rows}
    return cands, changed_cands, status


# ---------------------------------------------------------------- CLI

def _read(p: Path):
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.status")
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("changed", help=f"exit 0 if the export differs from data/mpstruc.json, {UNCHANGED} if not "
                                         "(any other code is an error)")
    c.add_argument("--xml", help="the export (default: $MPSTRUC_XML or the newest fixture)")
    c.add_argument("--site", default=str(SITE_DATA / "mpstruc.json"))
    r = sub.add_parser("refresh", help="update inMpstruc in data/candidates.json and data/mpstruc_status.json")
    r.add_argument("--xml")
    r.add_argument("--data", default=str(SITE_DATA))
    args = ap.parse_args(argv)
    db = load(Path(args.xml) if args.xml else source_xml())
    if args.cmd == "changed":
        site = _read(Path(args.site)) or {}
        yes, why = changed(site.get("meta"), db)
        print(why)
        return 0 if yes else UNCHANGED
    data = Path(args.data)
    site = _read(data / "mpstruc.json") or {}
    old_edit, new_edit = (site.get("meta") or {}).get("lastEdit") or "", db.meta.get("lastDatabaseEditDate") or ""
    if old_edit and new_edit and new_edit < old_edit:  # a stale fallback copy must not undo newer findings
        print(f"skipped: the export (lastEdit {new_edit}) is older than data/mpstruc.json ({old_edit})")
        return 0
    cands = _read(data / "candidates.json")
    now = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    cands, ch, status = refresh(db, cands, _read(data / "curation.json"), _read(data / "mpstruc_status.json"), now)
    if ch:
        (data / "candidates.json").write_text(json.dumps(cands, separators=(",", ":")))
    (data / "mpstruc_status.json").write_text(json.dumps(status, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    parts = [f"{k} {v['inMpstruc']}/{v['all']}" for k, v in status["counts"].items()]
    print(f"in mpstruc: {', '.join(parts) or 'nothing tracked'}; candidates.json {'updated' if ch else 'unchanged'}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
