"""How official mpstruc writes entry names, learned from the official listings.

    python -m mpstruc.naming build              # -> naming_rules.json (counts and which rules are on)
    python -m mpstruc.naming refresh [--guard]  # rebuild; a rule switches on/off only if the guard allows it
    python -m mpstruc.naming score [--split train|heldout|all] [--json]
                                                 # re-draft the learning pairs, compare names with mpstruc

listing.py writes a draft's name (listing.build: family name or PDB name, then
the condition from name_condition). Each rule below is a convention that the
curators follow in official names, counted on official entries of papers from
2020 on whose PDB title shows the trigger; listing.py applies a rule only while
naming_rules.json has it `on` (no file: every rule on, as committed). The
counts come from data/mpstruc.json (the newest official copy) without

* the 150 entries of listing_eval's guard sample and their related structures,
* the blind rounds' held-out (test) structures (data/learning/blind.jsonl), and
* the structures of the learning dataset's held-out weeks (data/learning/pairs.jsonl,
  split.json cut-off),

so neither the guard nor a held-out score is learned from.

Rules (naming lessons 3.9-3.14 in CURATION_LESSONS.md):

* lowercase_family: a daughter takes its family's usual name in the family's own
  case ('gastric H<sup>+</sup>,K<sup>+</sup>-ATPase', not 'Gastric ...') when at least
  `share` of the family's names start in lower case; `share` is chosen on the counts
  (the value where the most daughters come out right), and the rule is on only when that
  beats capitalising every name.
* refinement: a title that says local / focused refinement keeps it at the end of
  the name (', local refinement', ', focused refinement').
* consensus: the same for a consensus map / refinement.
* nanodisc_number: 'in nanodisc' when the title says nanodisc (singular), not the
  plural the condition writer otherwise uses.
* calmodulin: a calmodulin chain the title names ('KCNQ2-CaM') is named, spelled as
  the title spells it ('in complex with CaM').
* ligand_role: a bound ligand the title introduces with its role ('antagonist S5A1',
  'inverse agonist compound 15') keeps the role in the name ('with bound antagonist S5A1').
* antibody: an antibody the title names with its clone ('Nb25', 'Fab175'; not a megabody),
  not a routine helper, in a structure with no G protein or arrestin, is named
  ('in complex with nanobody Nb25').

A rule is on when it held in at least MIN_RATE of at least MIN_N official
entries and the 95% Wilson lower bound of that rate is at least MIN_LOWER (a
convention followed in most entries, not a handful). `refresh` (run by the daily and weekly jobs) re-counts on the growing
official copy and the rolling split; when that would switch a rule on or off it
first runs the guard (listing_eval) with the old and the new table and keeps the
new one only when the guard's names are not worse; otherwise (or when the guard
cannot run) the old on/off choices stay and the new counts are only recorded.
"""
from __future__ import annotations

import argparse
import functools
import html
import json
import os
import re
import sys
from collections import Counter
from pathlib import Path

from .report import ROOT

RULES_PATH = ROOT / "naming_rules.json"
SITE_JSON = ROOT.parent / "data" / "mpstruc.json"
LEARN = ROOT.parent / "data" / "learning"
REPORT = ROOT / "reports" / "learning_naming.md"
SINCE_YEAR = 2020
MIN_N = 15        # was 8: consensus (6 of 8) and refinement (9 of 10) switched on with too few cases
MIN_RATE = 0.6
MIN_LOWER = 0.5   # ... and the convention held in most entries with 95% confidence (Wilson lower bound)
SHARES = (0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
RULES = ("lowercase_family", "refinement", "consensus", "nanodisc_number", "calmodulin", "antibody", "ligand_role")

# Title triggers and what the official name then says (both case-insensitive unless noted).
REFINE_TITLE = re.compile(r"local(?:ly)?[- ]refine|focus(?:ed)?[- ]refine|focused map", re.I)
REFINE_NAME = re.compile(r"\blocal(?:ly)?\b|\bfocus", re.I)
CONSENSUS = re.compile(r"\bconsensus\b", re.I)
CAM_TITLE = re.compile(r"(?<![A-Za-z0-9])(?:[Cc]almodulin|CALMODULIN|CaM)(?![A-Za-z0-9])")
ANTIBODY_WORD = re.compile(r"\b(?:nanobod(?:y|ies)|Nb\s?\d+\w*|Fabs?\d*\w*|megabod(?:y|ies)|Mb\d+|sybod(?:y|ies)|Sb\d+|"
                           r"scFv\d*\w*|antibod(?:y|ies)|DARPin|monobody)\b", re.I)
# A ligand's role as the title gives it right before the ligand ('antagonist S5A1', 'inverse agonist
# compound 15', 'selective inhibitor SR-THAP').
ROLE = (r"(?:(?:selective|allosteric|covalent|partial|full|inverse|positive|negative|small[- ]molecule|irreversible)\s+)*"
        r"(?:agonist|antagonist|inhibitor|activator|PAM|NAM|modulator|blocker|opener|potentiator)")
ROLE_THEN_NAME = re.compile(r"\b(" + ROLE + r")s?\s+(?:the\s+)?([A-Z0-9][\w-]*\d[\w-]*|[A-Z][A-Za-z0-9-]{2,})", re.I)


def role_of(ligand: str, title: str) -> str | None:
    """The role word(s) the title puts right before this ligand's name, as mpstruc writes them."""
    m = re.search(r"\b(" + ROLE + r")s?\s+(?:the\s+)?" + re.escape(ligand) + r"(?![\w-])", title or "", re.I)
    if not m:
        return None
    role = re.sub(r"small[- ]molecule\s+", "", m[1], flags=re.I)  # 'small molecule agonist SIM1' -> 'agonist SIM1'
    return " ".join(w if w in ("PAM", "NAM") else w.lower() for w in role.split())


HELPER_OR_G = re.compile(r"anti-?\s?bril|anti-?\s?fab|scfv[-\s]?16|\bnb[-\s]?35\b|\bBRIL\b|\bG[sqiot]\b|mini-?G|"
                         r"G[- ]protein|arrestin|G-?alpha|heterotrimer", re.I)


# ---------------------------------------------------------------- reading the table

def _path() -> Path:
    return Path(os.environ.get("MPSTRUC_NAMING_RULES") or RULES_PATH)


@functools.lru_cache(maxsize=4)
def _load(path: str) -> dict:
    try:
        return json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def load() -> dict:
    return _load(str(_path()))


def on(rule: str) -> bool:
    """Is this naming rule switched on? Without a table (or a rule missing from it) it is."""
    rec = (load().get("rules") or {}).get(rule)
    return True if rec is None else bool(rec.get("on"))


LOWER_SHARE = 0.7  # default when the table has no learned share


def lowercase_share() -> float | None:
    """The share of a family's names that must start in lower case for a daughter's name to
    keep the family's lower-case spelling (None: rule off, always capitalise)."""
    if not on("lowercase_family"):
        return None
    rec = (load().get("rules") or {}).get("lowercase_family") or {}
    return float(rec.get("share") or LOWER_SHARE)


# ---------------------------------------------------------------- counting

def plain(s: str | None) -> str:
    return html.unescape(re.sub(r"<[^>]+>", "", s or ""))


def excluded_pdbs(doc: dict, learn: Path = LEARN) -> dict[str, set[str]]:
    """PDB IDs the counts must not see: guard sample (+ related), blind test, held-out pairs."""
    guard = set()
    try:
        guard = set(json.loads((ROOT / "guard_sample.json").read_text(encoding="utf-8")).get("pdbs") or [])
    except (OSError, ValueError):
        pass
    for g in doc.get("groups") or []:
        for sg in g.get("subgroups") or []:
            for p in sg.get("parents") or []:
                for e in [p] + list(p.get("d") or []):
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
    return {"guard": guard, "blindTest": test, "heldout": held}


def _families(doc: dict):
    for g in doc.get("groups") or []:
        for sg in g.get("subgroups") or []:
            for p in sg.get("parents") or []:
                yield p, list(p.get("d") or [])


def _year(e: dict) -> int:
    try:
        return int(e.get("year") or (e.get("bib") or [{}])[0].get("year") or 0)
    except (TypeError, ValueError):
        return 0


def count(doc: dict, skip: set[str]) -> dict[str, dict]:
    """{rule: {"n", "yes", "examples"}} over the official entries of `doc` not in `skip`."""
    from .listing import family_base
    c = {r: {"n": 0, "yes": 0, "examples": []} for r in RULES}

    def add(rule: str, ok: bool, pdb: str) -> None:
        c[rule]["n"] += 1
        c[rule]["yes"] += ok
        if len(c[rule]["examples"]) < 5:
            c[rule]["examples"].append(pdb)

    shares: list[tuple[float, bool]] = []
    for p, ds in _families(doc):
        fam = [p] + ds
        for e in fam:
            pdb = (e.get("pdb") or "").upper()
            if pdb in skip or _year(e) < SINCE_YEAR or not e.get("name"):
                continue
            name, title = e["name"], (e.get("x") or {}).get("title") or ""
            if e is not p:
                others = [(x.get("name"), str(_year(x))) for x in fam if x is not e and x.get("name")
                          and (x.get("pdb") or "").upper() not in skip]
                base = family_base(others, cap=False)
                if base and re.match(r"[a-z]{4,}\b", base):
                    low = sum(bool(re.match(r"[a-z]", n.strip())) for n, _ in others) / len(others)
                    shares.append((low, bool(re.match(r"[a-z]", name))))
            if not title:
                continue
            if REFINE_TITLE.search(title):
                add("refinement", bool(REFINE_NAME.search(name)), pdb)
            if CONSENSUS.search(title):
                add("consensus", bool(CONSENSUS.search(name)), pdb)
            tn = re.search(r"\bnanodiscs?\b", title, re.I)
            nn = re.search(r"\bnanodiscs?\b", name, re.I)
            if tn and nn and tn[0].lower() == "nanodisc":
                add("nanodisc_number", nn[0].lower() == "nanodisc", pdb)
            if CAM_TITLE.search(title):
                add("calmodulin", bool(re.search(r"calmodulin|\bCaM\b", name, re.I)), pdb)
            if ANTIBODY_WORD.search(title) and not HELPER_OR_G.search(title):
                add("antibody", bool(ANTIBODY_WORD.search(plain(name))), pdb)
            m = ROLE_THEN_NAME.search(title)
            if m and m[2].lower() in plain(name).lower():  # the name names that ligand: with its role?
                role = m[1].split()[-1]
                add("ligand_role", bool(re.search(rf"\b{re.escape(role)}s?\s+(?:\w+\s+)?{re.escape(m[2])}", plain(name), re.I)),
                    pdb)
    # lowercase_family: the share of the family's names in lower case from which the daughter is
    # written in lower case, chosen where the most daughters come out right (ties: the higher share).
    best = max(SHARES, key=lambda t: (sum((lo >= t) == tl for lo, tl in shares), t))
    right = sum((lo >= best) == tl for lo, tl in shares)
    c["lowercase_family"].update({"n": len(shares), "yes": right, "share": best,
                                  "capitaliseAlways": sum(not tl for _, tl in shares)})
    return c


def wilson_lower(k: int, n: int, z: float = 1.96) -> float:
    """95% Wilson lower bound of a rate k/n (0 for no cases)."""
    if not n:
        return 0.0
    p = k / n
    return (p + z * z / (2 * n) - z * ((p * (1 - p) + z * z / (4 * n)) / n) ** 0.5) / (1 + z * z / n)


def decide(counts: dict[str, dict]) -> dict[str, dict]:
    out = {}
    for r in RULES:
        n, k = counts[r]["n"], counts[r]["yes"]
        rate = round(k / n, 3) if n else None
        lo = round(wilson_lower(k, n), 3)
        on = bool(n >= MIN_N and k / n >= MIN_RATE and lo >= MIN_LOWER)
        out[r] = {"n": n, "yes": k, "rate": rate, "lower95": lo, "on": on, "examples": counts[r]["examples"]}
        if not on and n and k / n >= MIN_RATE:
            out[r]["note"] = "low evidence: off until more official cases accumulate"
        if r == "lowercase_family":
            # on only when the learned share beats capitalising every family name
            out[r].update({"share": counts[r].get("share"), "capitaliseAlways": counts[r].get("capitaliseAlways"),
                           "on": bool(n >= MIN_N and k > (counts[r].get("capitaliseAlways") or 0))})
            out[r].pop("examples", None)
    return out


def build(doc: dict | None = None, learn: Path = LEARN) -> dict:
    doc = doc if doc is not None else json.loads(SITE_JSON.read_text(encoding="utf-8"))
    ex = excluded_pdbs(doc, learn)
    skip = set().union(*ex.values())
    rules = decide(count(doc, skip))
    meta = doc.get("meta") or {}
    return {
        "about": "Learned by `python -m mpstruc.naming build` (see mpstruc/naming.py). Counts only: official mpstruc "
                 f"entries of papers from {SINCE_YEAR} on whose PDB title shows the rule's trigger, without the guard "
                 "sample (+ related), the blind test split and the learning dataset's held-out weeks. A rule is on "
                 f"when it held in >= {MIN_RATE:.0%} of >= {MIN_N} entries, with a 95% lower bound >= {MIN_LOWER:.0%}.",
        "source": {"lastEdit": meta.get("lastEdit"), "sha256": (meta.get("sha256") or "")[:12]},
        "excluded": {k: len(v) for k, v in ex.items()},
        "rules": rules,
    }


def write(table: dict, path: Path | None = None) -> None:
    path = path or RULES_PATH
    path.write_text(json.dumps(table, indent=1, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    _load.cache_clear()


def flags(table: dict) -> dict:
    """What changes drafts: each rule's on/off, and for lowercase_family also its learned share
    (a new share changes which daughters are drafted in lower case, so it is guard-checked too)."""
    return {r: (bool(v.get("on")), v.get("share")) if r == "lowercase_family" else bool(v.get("on"))
            for r, v in (table.get("rules") or {}).items()}


# ---------------------------------------------------------------- guard-gated refresh

def guard_names(path: Path) -> dict | None:
    """listing_eval's name scores with the naming table at `path` (None when the guard cannot run)."""
    import subprocess
    env = dict(os.environ, MPSTRUC_NAMING_RULES=str(path))
    try:
        out = subprocess.run([sys.executable, "-m", "mpstruc.listing_eval", "--json"], cwd=ROOT, env=env,
                             capture_output=True, text=True, timeout=int(os.environ.get("NAMING_GUARD_TIMEOUT", "1500")))
        if out.returncode != 0:
            return None
        res = json.loads(out.stdout)
        nm = res["all"]["name"]
        return {"exact": nm["exact"], "ci": nm["ci"], "f1": nm["f1"], "n": nm["n"]}
    except Exception:
        return None


def not_worse(new: dict, old: dict) -> bool:
    return new["n"] == old["n"] and new["exact"] >= old["exact"] and new["f1"] >= old["f1"] - 1e-9


def refresh(guard: bool = False, log=print) -> dict:
    """Rebuild the counts. On/off changes are applied only when the guard is not worse."""
    import tempfile
    old = _load.__wrapped__(str(RULES_PATH)) if RULES_PATH.exists() else {}
    new = build()
    of, nf = flags(old), flags(new)
    changed = sorted(r for r in nf if of and r in of and of[r] != nf[r])
    if not changed or not of:
        write(new)
        log(f"naming: counts refreshed, rules on: {', '.join(r for r, v in nf.items() if v) or 'none'}")
        return {"applied": True, "changed": changed}
    verdict = None
    if guard:
        with tempfile.TemporaryDirectory() as tmp:
            cand = Path(tmp) / "naming_rules.json"
            write(new, cand)
            before, after = guard_names(RULES_PATH), guard_names(cand)
            if before and after:
                verdict = {"before": before, "after": after, "ok": not_worse(after, before)}
    if verdict and verdict["ok"]:
        new["guard"] = verdict
        write(new)
        log(f"naming: rules switched ({', '.join(changed)}); guard names {verdict['before']} -> {verdict['after']}")
        return {"applied": True, "changed": changed, "guard": verdict}
    # Keep the old on/off choices, record the new counts and what is pending.
    for r in changed:
        if r == "lowercase_family":
            (on, share), pend = of[r], nf[r]
            new["rules"][r].update({"on": on, "share": share, "pending": {"on": pend[0], "share": pend[1]}})
        else:
            new["rules"][r]["on"] = of[r]
            new["rules"][r]["pending"] = nf[r]
    new["guard"] = verdict or {"ok": None, "note": "guard not run" if not guard else "guard could not run"}
    write(new)
    log(f"naming: would switch {', '.join(changed)}, kept as before ({'guard worse' if verdict else 'no guard verdict'})")
    return {"applied": False, "changed": changed, "guard": verdict}


# ---------------------------------------------------------------- scoring the learning pairs

def pair_rows(split: str = "train", learn: Path = LEARN) -> list[dict]:
    """Learning records (pair and miss) whose official listing is an entry with a name."""
    from .learnset import split_of
    cut = json.loads((learn / "split.json").read_text(encoding="utf-8")).get("cutoff")
    out = []
    for line in (learn / "pairs.jsonl").read_text(encoding="utf-8").splitlines():
        r = json.loads(line)
        o = r.get("official") or {}
        if r.get("type") not in ("pair", "miss") or not o.get("name"):
            continue
        s = split_of(r.get("snapshot"), cut)
        if split in (s, "all"):
            out.append({**r, "split": s})
    return out


def score_pairs(split: str = "train", log=print) -> dict:
    """Re-draft every named learning record from the official copy it appeared in (the entry and
    its related structures taken out, as listing_eval does) and compare the draft's name."""
    from . import automation, listing_eval, rcsb, template_eval as te
    from .blind import site_db
    from .learnset import git_docs
    te._patch_caches()
    rows = pair_rows(split)
    docs = {(d.get("meta") or {}).get("sha256", "")[:12]: d for _, _, d in git_docs("data/mpstruc.json")}
    public = rcsb.current_entry_ids()
    settings = json.loads((ROOT / "model.json").read_text()) if (ROOT / "model.json").exists() else {}
    conf, model = settings.get("confidence", {}), settings.get("model")
    by_snap: dict[str, list[dict]] = {}
    for r in rows:
        by_snap.setdefault(r["snapshotSha"], []).append(r)
    out = []
    for sha, rs in sorted(by_snap.items()):
        doc = docs.get(sha)
        if doc is None:
            log(f"naming: snapshot {sha} not in git history; {len(rs)} records skipped")
            continue
        db, _ = site_db(doc)
        S = automation._full_summaries(db)
        found = {}
        for g in db.groups:
            for sg in g.subgroups:
                for p in sg.parents:
                    for e in [p] + list(p.daughters):
                        found.setdefault(e.pdbCode.upper(), (g, sg, p, e))
        for i, r in enumerate(rs):
            hit = found.get(r["pdb"].upper())
            if not hit:
                continue
            row = listing_eval.official_row(i, *hit)
            try:
                d = te.draft_row(row, db, S, conf, model, public)
            except Exception as err:  # one bad record does not stop the score
                log(f"naming: {r['pdb']} not drafted ({err})")
                d = None
            name = (((d or {}).get("main") or {}).get("mp") or {}).get("name")
            truth = row["entry"]["name"]
            out.append({"pdb": r["pdb"], "type": r["type"], "split": r["split"], "truth": truth, "draft": name,
                        "exact": te.norm(name) == te.norm(truth), "ci": te.norm(name).lower() == te.norm(truth).lower(),
                        "f1": round(te.f1(name, truth), 3)})
    n = len(out)
    return {"split": split, "n": n, "exact": sum(x["exact"] for x in out), "ci": sum(x["ci"] for x in out),
            "f1": round(sum(x["f1"] for x in out) / n, 3) if n else None, "rows": out}


# ---------------------------------------------------------------- CLI

def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.naming", description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build")
    rf = sub.add_parser("refresh")
    rf.add_argument("--guard", action="store_true", help="run listing_eval before switching a rule on or off")
    sc = sub.add_parser("score")
    sc.add_argument("--split", default="train", choices=("train", "heldout", "all"))
    sc.add_argument("--json", action="store_true")
    a = ap.parse_args(argv)
    if a.cmd == "build":
        t = build()
        write(t)
        print(json.dumps({r: {k: v[k] for k in ("n", "yes", "rate", "on")} for r, v in t["rules"].items()}, indent=1))
    elif a.cmd == "refresh":
        refresh(a.guard)
    elif a.cmd == "score":
        import contextlib
        with contextlib.redirect_stdout(sys.stderr):  # the drafting code's own messages stay out of the JSON
            res = score_pairs(a.split, log=lambda *x: print(*x, file=sys.stderr))
        if a.json:
            print(json.dumps(res, ensure_ascii=False, indent=1))
        else:
            print(f"{res['split']}: {res['n']} names, exact {res['exact']}, case-insensitive {res['ci']}, token F1 {res['f1']}")
            for x in res["rows"]:
                print(f"  {x['pdb']} ({x['type']}) {'=' if x['exact'] else 'x'} f1 {x['f1']}\n    T: {x['truth']}\n    D: {x['draft']}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
