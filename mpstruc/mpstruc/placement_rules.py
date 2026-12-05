"""Placement decisions learned from official mpstruc, refreshed as mpstruc grows.

    python -m mpstruc.placement_rules build     # count on the snapshot -> placement_rules.json
    python -m mpstruc.placement_rules refresh   # build, guard-check, apply only if not worse
    python -m mpstruc.placement_rules show      # print the table

PARTIAL PROTEIN. A new structure that shares some, but not all, of its membrane
proteins (UniProt core, automation.summarise) with entries already listed,
and has no exact match, used to go to curators with no default ('review',
rule partial-protein). Official mpstruc decides these cases by how the protein
sets relate (parents and daughters of 2020+ papers, guard sample and held-out
structures left out):

* subset: its proteins are a strict subset of a listed entry's (a subcomplex):
  daughter of the parent most of those entries hang under.
* superset: they include all of a listed entry's proteins plus more (the
  protein with an added subunit or partner): daughter, less often.
* overlap: neither (two complexes sharing a subunit): close to a coin flip, so
  it stays with the curators.

The table keeps, per relation, how often mpstruc made the entry a daughter or
a parent and how often the daughter sits under the plurality parent of the
earlier entries (the one automation.classify names). A relation becomes a
default placement only with at least MIN_N cases and a daughter share of at
least MIN_SHARE; its confidence is the share that was fully right (daughter of
that parent). Everything else stays 'review'.

The counts are deterministic for a given snapshot. `refresh` re-counts on the
current snapshot; when no relation changes its decision it writes the new
counts (and the confidences that follow them), otherwise it scores the guard sample (listing_eval) with the old and
the new table and writes the new one only if no placement figure gets worse.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from collections import Counter
from contextlib import contextmanager
from pathlib import Path

from .report import ROOT

TABLE_PATH = ROOT / "placement_rules.json"
LEARNING_DIR = ROOT.parent / "data" / "learning"
SINCE = "2020"
MIN_N = 20         # cases a relation needs before its majority becomes a default
MIN_SHARE = 0.6    # daughter share needed for 'daughter' (otherwise 'review')
RELATIONS = ("subset", "superset", "overlap", "unanchored")
RULE_NAMES = {"subset": "subcomplex", "superset": "supercomplex"}


# ---------------------------------------------------------------- deciding

def relation(core: set, prior_cores: list[set]) -> str | None:
    """How a structure's protein set relates to the earlier entries sharing a protein
    with it: None when one matches exactly (or there is none), else subset /
    superset / overlap (subset wins when both occur)."""
    core = set(core)
    cores = [set(c) for c in prior_cores if set(c) & core]
    if not core or not cores or any(c == core for c in cores):
        return None
    if any(core < c for c in cores):
        return "subset"
    if any(core > c for c in cores):
        return "superset"
    return "overlap"


# Partner chains that tie unrelated entries together through a shared accession: the G protein,
# arrestin and antibodies (the classes listing.partners treats as non-core). A shared protein of
# one of these never anchors a default placement.
PARTNER_DESC = re.compile(
    r"guanine nucleotide-binding protein|\bG(?:[soqitz]|olf|1[1-6])?[-\s]?proteins?\b(?![-\s]coupled)|\bG[-\s]?alpha|"
    r"mini[-\s]?G[soqi]\b|\bGNA[ISOQT]|\bGN[BG]\d|gustducin|transducin|arrestin|"
    r"\b(?:m?fabs?\d*[hl]?|nanobod(?:y|ies)\d*|nb\d*|scfv\d*|antibody|heavy chain|light chain|sybody\d*|darpin|"
    r"megabod(?:y|ies)\d*|igg\d*|vhh|monobody|legobody)\b", re.I)


def top_parent(prior) -> tuple[str, str]:
    """(parent_key, subgroup) that most of the earlier entries sharing a protein hang under
    (the parent automation.classify names for a partial-protein case)."""
    return Counter((x.parent_key, x.sg) for x in prior).most_common(1)[0][0]


def anchored(core: set, parent_s: dict | None) -> set:
    """The structure's proteins that the parent entry itself holds, partner chains (G protein,
    arrestin, antibody) left out. Empty means the overlap runs only through a ligand peptide,
    partner or daughter-only chain (Abeta fibrils vs an FPR2-Abeta entry, a receptor-Gi
    complex vs another receptor's Gi complex): no default placement."""
    if not parent_s or not parent_s.get("core"):
        return set()
    names = parent_s.get("uniprot_names") or {}
    return {u for u in set(core) & set(parent_s["core"])
            if not PARTNER_DESC.search(str(names.get(u) or "").split("|")[0])}


def partial_case(core: set, prior, parent_s_of) -> tuple[str | None, tuple[str, str] | None]:
    """(relation, (parent_key, subgroup)) of a partial-protein case, as classify decides it.
    The relation is measured only against the earlier entries under the chosen parent, so the
    relation and the parent come from the same entries; a subset / superset whose shared
    proteins are not the parent's own ('unanchored') never becomes a default."""
    prior = [x for x in prior if x.s]
    if not prior:
        return None, None
    k = top_parent(prior)
    rel = relation(core, [x.s["core"] for x in prior if (x.parent_key, x.sg) == k])
    if rel in RULE_NAMES and not anchored(core, parent_s_of(k[0])):
        rel = "unanchored"
    return rel, k


_cache: dict | None = None


def load(path: Path | None = None) -> dict:
    global _cache
    if path is None and _cache is not None:
        return _cache
    p = path or TABLE_PATH
    try:
        doc = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        doc = {}
    if path is None:
        _cache = doc
    return doc


@contextmanager
def using(doc: dict):
    """Run with this table instead of placement_rules.json (refresh, tests)."""
    global _cache
    old = _cache
    _cache = doc
    try:
        yield
    finally:
        _cache = old


def decision(rel: str | None, doc: dict | None = None) -> dict | None:
    """{'placement': 'daughter', 'confidence': c, 'rule': ..., 'why': ...} when the table
    makes `rel` a default placement, else None (the structure stays 'review')."""
    if not rel:
        return None
    d = ((doc if doc is not None else load()).get("decision") or {}).get(rel)
    if not d or d.get("placement") != "daughter":
        return None
    return d


def decide(counts: dict) -> dict:
    """The decision per relation from its counts (see the module docstring)."""
    out = {}
    for rel in RELATIONS:
        c = counts.get(rel) or {}
        n, dau, full = c.get("n", 0), c.get("daughter", 0), c.get("daughter_under_top_parent", 0)
        # Gate on what the rule outputs (a daughter of the plurality parent), not on 'daughter
        # anywhere': a superset was a daughter 65% of the time but under that parent only 53%.
        if rel in RULE_NAMES and n >= MIN_N and full / n >= MIN_SHARE:
            out[rel] = {"placement": "daughter", "confidence": round(full / n, 2), "rule": RULE_NAMES[rel],
                        "why": f"official 2020+ entries in this case: daughter {dau} of {n}, under the parent most "
                               f"earlier entries hang under {full} of {n}"}
        else:
            out[rel] = {"placement": "review",
                        "why": (f"official 2020+ entries in this case: daughter {dau} of {n}, under the plurality "
                                f"parent {full} of {n}, parent {c.get('parent', 0)}: no clear majority")
                        if n >= MIN_N else f"only {n} official cases"}
    return out


# ---------------------------------------------------------------- learning

def heldout_pdbs(learning_dir: Path | None = None) -> set[str]:
    """Structures of the learning dataset's held-out split (data/learning): the blind test
    round and the held-out weeks of pairs.jsonl. Learned tables never count them, so
    the held-out measurement stays out-of-sample."""
    d = learning_dir or LEARNING_DIR
    out: set[str] = set()
    split = {}
    try:
        split = json.loads((d / "split.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        pass
    held = {s[:12] for s in split.get("heldoutSnapshots") or []}
    for name in ("blind.jsonl", "pairs.jsonl"):
        try:
            fh = open(d / name, encoding="utf-8")
        except OSError:
            continue
        with fh:
            for line in fh:
                try:
                    r = json.loads(line)
                except ValueError:
                    continue
                if name == "blind.jsonl":
                    if r.get("split") == "train":
                        continue
                    out.add(r["pdb"])
                    t = r.get("truth") or {}
                    out |= {t[k] for k in ("entry_pdb", "master_pdb") if t.get(k)}
                elif (r.get("snapshotSha") or "")[:12] in held:
                    out.add(r["pdb"])
    return out


def count(entries, exclude: set[str] = frozenset(), since: str = SINCE) -> dict:
    """Count the partial-protein cases among `entries` (automation.Known records of a full
    KB). Each parent or daughter released from `since` on is compared with the entries
    released before it that share a core protein and not a paper."""
    by_up: dict[str, list] = {}
    by_key = {k.key: k for k in entries}
    for k in entries:
        if k.s:
            for u in k.s["core"]:
                by_up.setdefault(u, []).append(k)
    counts = {rel: Counter() for rel in RELATIONS}
    for k in entries:
        if k.kind == "related" or not k.s or not k.s["core"] or (k.released or "") < since or k.pdb in exclude:
            continue
        core, cit = k.s["core"], k.s["citation"]
        prior = [x for u in sorted(core) for x in by_up.get(u, [])
                 if x.released and x.released < k.released and x.pdb != k.pdb and not (x.s["citation"] & cit)]
        rel, top = partial_case(core, prior, lambda key: getattr(by_key.get(key), "s", None))
        if not rel:
            continue
        pk = top[0]
        c = counts[rel]
        c["n"] += 1
        c[k.kind] += 1
        if k.kind == "daughter" and k.parent_key == pk:
            c["daughter_under_top_parent"] += 1
    return {rel: dict(sorted(c.items())) for rel, c in counts.items()}


def build(write: bool = True, db=None, exclude: set[str] | None = None) -> dict:
    from . import automation
    from .listing_eval import guard_pdbs
    from .model import load as load_db
    from .report import source_xml
    src = source_xml()
    db = db or load_db(src)
    S = automation._full_summaries(db)
    kb = automation.build_kb(db, S)
    guard = guard_pdbs(db)
    held = heldout_pdbs() if exclude is None else set(exclude)
    counts = count(kb.entries, guard | held)
    doc = {"about": "Placement defaults learned from official mpstruc (placement_rules.py). Counts are aggregate; "
                    "the guard sample (listing_eval) and the learning dataset's held-out structures are left out.",
           "snapshot": Path(str(src)).name, "since": SINCE, "minN": MIN_N, "minShare": MIN_SHARE,
           "excluded": {"guard": len(guard), "heldout": len(held)},
           "partial": counts, "decision": decide(counts)}
    if write:
        TABLE_PATH.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        global _cache
        _cache = None
    return doc


# ---------------------------------------------------------------- refreshing

PLACEMENT_FIGURES = (("kind", "ok"), ("master", "ok"), ("subfamily", "ok"), ("family", "ok"))


def guard_placement(doc: dict) -> dict:
    """The guard sample's placement figures (listing_eval) with this table in use."""
    from . import listing_eval
    with using(doc):
        res = listing_eval.run()
    pl = res["all"]["placement"]
    return {k: pl[k][f] for k, f in PLACEMENT_FIGURES}


def not_worse(old: dict, new: dict) -> bool:
    return all(new.get(k, 0) >= old.get(k, 0) for k in old)


def refresh(run_guard=guard_placement) -> dict:
    """Re-count on the current snapshot and apply only when safe (see the module docstring)."""
    old = load(TABLE_PATH) if TABLE_PATH.exists() else {}
    new = build(write=False)
    placements = lambda doc: {r: (d or {}).get("placement") for r, d in (doc.get("decision") or {}).items()}
    same = placements(old) == placements(new)  # confidences move with the counts; the guard does not see them
    if same:
        status, guard = "applied (counts only; no decision changed)", None
    else:
        before, after = run_guard(old), run_guard(new)
        guard = {"before": before, "after": after}
        status = "applied (guard not worse)" if not_worse(before, after) else "kept the old table (guard got worse)"
    if status.startswith("applied"):
        TABLE_PATH.write_text(json.dumps(new, indent=1, sort_keys=True) + "\n", encoding="utf-8")
        global _cache
        _cache = None
    return {"status": status, "guard": guard, "decision": new["decision"], "partial": new["partial"]}


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.placement_rules")
    ap.add_argument("cmd", choices=("build", "refresh", "show"))
    a = ap.parse_args(argv)
    if a.cmd == "build":
        doc = build()
        print(json.dumps({k: doc[k] for k in ("partial", "decision", "excluded")}, indent=1))
    elif a.cmd == "refresh":
        print(json.dumps(refresh(), indent=1))
    else:
        print(json.dumps(load(), indent=1))


if __name__ == "__main__":
    main(sys.argv[1:])
