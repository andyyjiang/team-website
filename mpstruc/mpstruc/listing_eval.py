"""Compare the automation's drafts with official mpstruc entries.

    python -m mpstruc.listing_eval [--n 150] [--years 2023-2024] [--json]

The guard for listing changes learned from the curators' checklist
(template_eval.py): a change must not make drafts match the official
entries worse. A fixed sample of official parents and daughters (papers of
the given years, chosen by a hash of the PDB ID, so every run scores the same
entries) is drafted exactly like a checklist row: the entry and its related
structures are taken out of the snapshot, automation.propose places them and
automation.add_listings writes the draft, which is scored field by field
against the official text (template_eval.score_row).

The sample is frozen in guard_sample.json (public official PDB IDs only), so a
checkout without the private checklist scores the same entries; it was drawn
with the checklist's PDB IDs left out (cache/template/rows.json), and
`--resample` draws it again. template_rules.py learns nothing from these
entries (nor from their related structures), so the guard is out-of-sample for
the learned host forms and the study-lead statistic.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys

from . import automation, rcsb, template, template_eval as te
from .model import Database, load
from .report import ROOT, source_xml

DOMAIN_LETTER = te.DOMAIN_LETTER


def _plain_lines(desc: str | None) -> list[str]:
    return [x.strip().strip("​") for x in re.split(r"<br\s*/?>", desc or "") if x.strip().strip("​")]


def official_row(i: int, g, sg, p, e) -> dict:
    """An official entry in the shape of a parsed checklist row (template.py)."""
    method, related = None, []
    rel_codes = {r.pdb.upper() for r in e.related}
    for ln in _plain_lines(e.description):
        m = re.match(r"^(.*?)(?:,\s*([\d.]+)\s*(?:&Aring;|Å|A))?\s*:\s*([0-9][A-Za-z0-9]{3})\s*$", ln)
        if m and m.group(3).upper() in rel_codes:
            related.append({"pdb": m.group(3).upper(), "what": m.group(1).strip(" ,"), "res": m.group(2)})
        elif method is None:
            method = ln
    return {
        "index": i, "mainPdb": e.pdbCode.upper(),
        "family": g.topology if hasattr(g, "topology") else None,
        "subfamily": sg.name,
        "master": "unique" if e.kind == "parent" else (e.masterProteinPdbCode or p.pdbCode),
        "entry": {"name": e.name, "species": e.species,
                  "domain": {v: k for k, v in template.DOMAIN_LETTERS.items()}.get(e.taxonomicDomain or ""),
                  "host": e.expressedInSpecies, "resolution": e.resolution, "method": method,
                  "related": related},
    }


def _excluded() -> set[str]:
    path = template.TEMPLATE_DIR / "rows.json"
    if not path.exists():
        return set()
    try:
        rows = json.loads(path.read_text(encoding="utf-8")).get("rows") or []
    except (OSError, ValueError):
        return set()
    out = set()
    for r in rows:
        out.add((r.get("mainPdb") or "").upper())
        for x in ((r.get("entry") or {}).get("related") or []):
            out.add((x.get("pdb") or "").upper())
    return out - {""}


GUARD_SAMPLE = ROOT / "guard_sample.json"


def frozen() -> dict | None:
    try:
        return json.loads(GUARD_SAMPLE.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def guard_pdbs(db: Database | None = None) -> set[str]:
    """The frozen guard sample's PDB IDs and their official related structures: what
    template_rules.py must not learn from."""
    doc = frozen() or {}
    out = set(doc.get("pdbs") or [])
    if db is not None and out:
        for g in db.groups:
            for sg in g.subgroups:
                for p in sg.parents:
                    for e in [p] + list(p.daughters):
                        if e.pdbCode.upper() in out:
                            out |= {r.pdb.upper() for r in e.related}
    return out


def sample(db: Database, n: int, years: tuple[int, int], resample: bool = False) -> list[dict]:
    doc = None if resample else frozen()
    if doc and doc.get("n") == n and tuple(doc.get("years") or ()) == tuple(years):
        order = {p: i for i, p in enumerate(doc["pdbs"])}
        found = {}
        for g in db.groups:
            for sg in g.subgroups:
                for p in sg.parents:
                    for e in [p] + list(p.daughters):
                        if e.pdbCode.upper() in order:
                            found.setdefault(e.pdbCode.upper(), (g, sg, p, e))
        return [official_row(i, *found[c]) for i, c in enumerate(doc["pdbs"]) if c in found]
    skip = _excluded()
    picked = []
    for g in db.groups:
        for sg in g.subgroups:
            for p in sg.parents:
                for e in [p] + list(p.daughters):
                    y = e.bibliography.year if e.bibliography else None
                    if not (y and y.isdigit() and years[0] <= int(y) <= years[1]):
                        continue
                    if e.pdbCode.upper() in skip:
                        continue
                    h = hashlib.sha1(e.pdbCode.upper().encode()).hexdigest()
                    picked.append((h, g, sg, p, e))
    picked.sort(key=lambda x: x[0])
    return [official_row(i, g, sg, p, e) for i, (_, g, sg, p, e) in enumerate(picked[:n])]


def run(n: int = 150, years: tuple[int, int] = (2023, 2024), details: list | None = None,
        resample: bool = False) -> dict:
    te._patch_caches()
    db = load(source_xml())
    rows = sample(db, n, years, resample)
    if resample and (n, list(years)) == (150, [2023, 2024]):
        doc = frozen() or {}
        doc.update({"years": list(years), "n": n, "pdbs": [r["mainPdb"] for r in rows]})
        GUARD_SAMPLE.write_text(json.dumps(doc, indent=1) + "\n", encoding="utf-8")
    public = rcsb.current_entry_ids()
    S = automation._full_summaries(db)
    settings_path = ROOT / "model.json"
    settings = json.loads(settings_path.read_text()) if settings_path.exists() else {}
    conf, model = settings.get("confidence", {}), settings.get("model")
    kb_full = automation.build_kb(db, S)
    every = sorted({p for r in rows for p in te.row_ids(r, public)})
    for f in (rcsb.entry_entities, rcsb.entry_summaries, rcsb.entry_extras, rcsb.entry_families, rcsb.entry_details):
        f(every)
    scores = []
    for i, r in enumerate(rows):
        if r["mainPdb"] not in public:
            continue
        d = te.draft_row(r, db, S, conf, model, public)
        if d is None:
            continue
        sc = te.score_row(r, d, kb_full.sg_names, kb_full.sg_group)
        scores.append(sc)
        if details is not None:
            main = d.get("main") or {}
            details.append({"pdb": r["mainPdb"], "truth": r["entry"], "score": sc,
                            "draft": {k: (main.get("mp") or {}).get(k) for k in
                                      ("name", "species", "expressedInSpecies", "taxonomicDomain", "resolution",
                                       "description")},
                            "lines": d["lines"]})
        if (i + 1) % 25 == 0:
            print(f"  {i + 1}/{len(rows)} entries", file=sys.stderr)
    return {"sample": len(rows), "years": list(years), "all": te.summarise(scores)}


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.listing_eval")
    ap.add_argument("--n", type=int, default=150)
    ap.add_argument("--years", default="2023-2024")
    ap.add_argument("--json", action="store_true")
    ap.add_argument("--resample", action="store_true", help="draw the guard sample again (rewrites guard_sample.json)")
    ap.add_argument("--details", help="write per-entry drafts and scores to this JSON file")
    args = ap.parse_args(argv)
    a, _, b = args.years.partition("-")
    det: list | None = [] if args.details else None
    res = run(args.n, (int(a), int(b or a)), det, args.resample)
    if args.details:
        with open(args.details, "w", encoding="utf-8") as fh:
            json.dump(det, fh, ensure_ascii=False, indent=0)
    if args.json:
        print(json.dumps(res, indent=1))
    else:
        print("\n".join(te.report_lines(f"Official entries ({res['years'][0]}-{res['years'][1]} papers)", res["all"])))


if __name__ == "__main__":
    main(sys.argv[1:])
