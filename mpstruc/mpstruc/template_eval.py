"""Compare the automation's drafts with the supervisor-approved checklist entries.

    python -m mpstruc.template_eval [--split train|heldout|all] [--write]

For every supervisor-reviewed checklist row (template.py) whose PDB entries
are public, the row's structures (main PDB + its related lines) are drafted
the way the weekly job drafts them:

* the knowledge base is the official mpstruc snapshot (fixtures/, via
  report.source_xml) with the row's own structures taken out, so neither
  their official placement nor their official names can leak into the draft;
* automation.propose places them (parent / daughter / related, subfamily by
  subgroup_scores, owner), every structure kept as a candidate;
* automation.add_listings writes the draft entries (listing.build).

The draft is scored against the approved ('final') text: exact match and
token F1 for name, species, host, domain letter, resolution and method line,
related lines matched by PDB ID, and placement (family, subfamily, parent vs
daughter, family master). Only aggregate numbers are printed or written
(`--write` -> reports/template_baseline.md and the per-row details, which
quote the checklist, to the gitignored cache/template/eval_rows.json).
"""
from __future__ import annotations

import argparse
import dataclasses
import functools
import html
import json
import re
import sys
from collections import Counter, defaultdict

from . import automation, listing, rcsb, template
from .model import Database, load
from .report import ROOT, source_xml

EVAL_JSON = template.TEMPLATE_DIR / "eval_rows.json"
RESULT_JSON = template.TEMPLATE_DIR / "eval_result.json"
REPORT = ROOT / "reports" / "template_baseline.md"
DOMAIN_LETTER = {v: k for k, v in template.DOMAIN_LETTERS.items()}

# ---------------------------------------------------------------- text comparison


def norm(s: str | None) -> str:
    """Plain text for an exact comparison: markup and entities resolved, spaces collapsed,
    no trailing punctuation."""
    return template.plain(s).strip(" ,;:.")


def tokens(s: str | None) -> list[str]:
    return re.findall(r"[a-z0-9]+|[^\x00-\x7f]", norm(s).lower())


def f1(a: str | None, b: str | None) -> float:
    ta, tb = tokens(a), tokens(b)
    if not ta and not tb:
        return 1.0
    if not ta or not tb:
        return 0.0
    common = sum((Counter(ta) & Counter(tb)).values())
    if not common:
        return 0.0
    p, r = common / len(ta), common / len(tb)
    return 2 * p * r / (p + r)


CELL_LINES = {"hek293": "homo sapiens", "hek": "homo sapiens", "expi293": "homo sapiens", "hela": "homo sapiens",
              "sf9": "spodoptera frugiperda", "sf21": "spodoptera frugiperda", "high five": "trichoplusia ni",
              "cho": "cricetulus griseus", "tni": "trichoplusia ni"}


def organism(s: str | None) -> str:
    """Genus initial + species epithet ('e coli'), cell lines as their organism: for an
    'is it the same organism' comparison that ignores strains and abbreviations."""
    p = norm(s).lower()
    for cl, org in CELL_LINES.items():
        if re.match(rf"^{cl}\b", p):
            p = org
            break
    w = re.findall(r"[a-z]+", p)
    return f"{w[0][0]} {w[1]}" if len(w) >= 2 else " ".join(w)


def res_value(s: str | None) -> float | None:
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


# ---------------------------------------------------------------- subfamily names

_ABBR = {"gpcr": "g protein coupled receptors", "gpcrs": "g protein coupled receptors",
         "slc": "solute carrier slc transporter superfamily", "abc": "atp binding cassette abc transporters",
         "mfs": "major facilitator superfamily mfs transporters", "trp": "transient receptor potential trp",
         "etc": "electron transport chain"}


def _sg_tokens(name: str) -> list[str]:
    s = template.plain(name).lower().replace("&", " and ")
    s = re.sub(r"class\s*([a-z0-9]+)\b", r"class \1", s)
    s = re.sub(r"classa\b", "class a", s)
    words = re.findall(r"[a-z0-9]+", s)
    out = []
    for w in words:
        out += _ABBR.get(w, w).split()
    stop = {"and", "the", "of", "family", "proteins", "protein", "s"}
    return [w[:-1] if len(w) > 3 and w.endswith("s") else w for w in out if w not in stop]


def match_subgroup(name: str | None, sg_names: dict[str, str]) -> set[str]:
    """The mpstruc subgroup keys a checklist subfamily name means ('GPCR Class A' ->
    'G Protein-Coupled Receptors: Class A'): best token F1 >= 0.6, all keys of that name."""
    if not name:
        return set()
    t = Counter(_sg_tokens(name))
    best, keys = 0.0, set()
    for key, sg in sg_names.items():
        u = Counter(_sg_tokens(sg))
        common = sum((t & u).values())
        if not common:
            continue
        p, r = common / sum(t.values()), common / sum(u.values())
        sc = 2 * p * r / (p + r)
        if sc > best + 1e-9:
            best, keys = sc, {key}
        elif abs(sc - best) <= 1e-9:
            keys.add(key)
    return keys if best >= 0.6 else set()


# ---------------------------------------------------------------- knowledge base without the row

def without(db: Database, pdbs: set[str]) -> Database:
    """The database with these structures taken out (entries and related codes). A parent
    taken out hands its place to its first remaining daughter, so the family stays."""
    pdbs = {p.upper() for p in pdbs}
    groups = []
    for g in db.groups:
        sgs = []
        for sg in g.subgroups:
            parents = []
            for p in sg.parents:
                daughters = [dataclasses.replace(d, related=[r for r in d.related if r.pdb.upper() not in pdbs])
                             for d in p.daughters if d.pdbCode.upper() not in pdbs]
                if p.pdbCode.upper() in pdbs:
                    if not daughters:
                        continue
                    head, rest = daughters[0], daughters[1:]
                    rest = [dataclasses.replace(d, masterProteinPdbCode=head.pdbCode) for d in rest]
                    parents.append(dataclasses.replace(head, kind="parent", daughters=rest, masterProteinPdbCode=None,
                                                       parent_key=None))
                    continue
                parents.append(dataclasses.replace(p, daughters=daughters,
                                                   related=[r for r in p.related if r.pdb.upper() not in pdbs]))
            sgs.append(dataclasses.replace(sg, parents=parents))
        groups.append(dataclasses.replace(g, subgroups=sgs))
    return dataclasses.replace(db, groups=groups)


def _memo(fn):
    """Serve an rcsb lookup from memory after its first call (its JSON cache is re-read on every call)."""
    store: dict = {}

    @functools.wraps(fn)
    def wrapper(ids, *a, **k):
        ids = list(ids)
        need = sorted({i for i in ids if i not in store})
        if need:
            got = fn(need, *a, **k)
            for i in need:
                store[i] = got.get(i)
        return {i: store.get(i) for i in ids}
    return wrapper


def _patch_caches() -> None:
    for name in ("entry_entities", "entry_summaries", "entry_extras", "entry_families", "entry_details",
                 "entry_keywords"):
        f = getattr(rcsb, name)
        if not getattr(f, "_memo", False):
            g = _memo(f)
            g._memo = True
            setattr(rcsb, name, g)


# ---------------------------------------------------------------- drafting a row

def row_ids(row: dict, public: set[str]) -> list[str]:
    e = row.get("entry") or {}
    ids = [row["mainPdb"]] + [x["pdb"] for x in e.get("related") or []]
    return [p for p in dict.fromkeys(i.upper() for i in ids) if p in public]


def _desc_lines(mp: dict | None) -> tuple[str | None, dict[str, dict]]:
    """(method line, {pdb: {"what", "res"}}) from a draft's description."""
    if not mp or not mp.get("description"):
        return None, {}
    method, rel = None, {}
    for ln in mp["description"].split("<br />"):
        ln = ln.strip()
        m = re.match(r"^(.*?)(?:,\s*([\d.]+)\s*&Aring;)?:\s*([0-9][A-Z0-9]{3})$", ln)
        if m:
            rel[m.group(3)] = {"what": m.group(1), "res": m.group(2)}
        elif method is None:
            method = ln
    return method, rel


def draft_row(row: dict, db: Database, S: dict, conf: dict, model: dict | None, public: set[str]) -> dict | None:
    ids = row_ids(row, public)
    if not ids or ids[0] != row["mainPdb"]:
        return None
    own = set(ids) | {x["pdb"] for x in (row.get("entry") or {}).get("related") or []}
    dbx = without(db, own)
    kb = automation.build_kb(dbx, S)
    props, _ = automation.propose(kb, ids, conf, model, keep=set(ids))
    automation.add_listings(props, dbx, summaries=S)
    by = {p["pdb"]: p for p in props}
    lines: dict[str, dict] = {}
    for p in props:
        _, rel = _desc_lines(p.get("mp"))
        for code, v in rel.items():
            lines.setdefault(code, {**v, "lead": p["pdb"]})
    for p in props:  # a structure placed under an official entry carries its own line
        rl = (p.get("mp") or {}).get("relatedLine")
        if rl and p["pdb"] not in lines:
            _, rel = _desc_lines({"description": rl})
            if p["pdb"] in rel:
                lines[p["pdb"]] = {**rel[p["pdb"]], "lead": p.get("ownerPdb")}
    main = by.get(row["mainPdb"])
    return {"main": main, "props": by, "lines": lines, "kb": kb}


# ---------------------------------------------------------------- scoring

FIELDS = ("name", "species", "host", "domain", "resolution", "method")


def score_row(row: dict, d: dict, sg_names: dict[str, str], sg_group: dict[str, str]) -> dict:
    e = row["entry"] or {}
    main = d.get("main") or {}
    mp = main.get("mp") or {}
    method, _ = _desc_lines(mp)
    out: dict = {"index": row["index"], "drafted": bool(mp)}
    draft = {
        "name": mp.get("name"), "species": mp.get("species"), "host": mp.get("expressedInSpecies"),
        "domain": DOMAIN_LETTER.get(mp.get("taxonomicDomain") or ""), "resolution": mp.get("resolution"),
        "method": method,
    }
    truth = {k: e.get(k) for k in FIELDS}
    for k in FIELDS:
        a, b = draft[k], truth[k]
        if k == "resolution":
            va, vb = res_value(a), res_value(b)
            out[k] = {"exact": va is not None and vb is not None and abs(va - vb) < 0.005,
                      "asWritten": vb is not None and va is not None and f"{va:.2f}" == b,
                      "text": a is not None and b is not None and a.strip() == b.strip(),
                      "has": b is not None}
            continue
        out[k] = {"exact": norm(a) == norm(b), "ci": norm(a).lower() == norm(b).lower(),
                  "f1": f1(a, b), "has": bool(b), "drafted": bool(a)}
        if k in ("species", "host"):
            out[k]["same"] = bool(a and b) and organism(a) == organism(b)
    # related lines, by PDB ID
    rels = []
    for x in e.get("related") or []:
        got = d["lines"].get(x["pdb"])
        r = {"pdb_in_draft": bool(got), "under_main": bool(got and got.get("lead") == row["mainPdb"])}
        if got:
            r.update({"exact": norm(got["what"]) == norm(x["what"]), "ci": norm(got["what"]).lower() == norm(x["what"]).lower(),
                      "f1": f1(got["what"], x["what"]),
                      "res": res_value(got["res"]) is not None and res_value(x["res"]) is not None and
                             abs(res_value(got["res"]) - res_value(x["res"])) < 0.005})
        rels.append(r)
    out["related"] = rels
    truth_codes = {x["pdb"] for x in e.get("related") or []}
    out["extraLines"] = sum(1 for c, v in d["lines"].items() if v.get("lead") == row["mainPdb"] and c not in truth_codes)
    # placement
    pred_sg = main.get("subgroup")
    keys = match_subgroup(row.get("subfamily"), sg_names)
    alts = [a["subgroup"] for a in main.get("alternatives") or []]
    master = row.get("master")
    truth_kind = "parent" if master == "unique" else ("daughter" if master else None)
    out["placement"] = {
        "kind_truth": truth_kind, "kind_pred": main.get("placement"), "rule": main.get("rule"),
        "family_truth": row.get("family"), "family_pred": sg_group.get(pred_sg or ""),
        "sg_mapped": bool(keys), "sg_ok": bool(keys) and pred_sg in keys,
        "sg_top3": bool(keys) and bool(set(alts) & keys),
        "master_truth": master if truth_kind == "daughter" and master != "not-unique" else None,
        "master_pred": main.get("ownerPdb") if main.get("placement") in ("daughter", "review", "related") else None,
    }
    return out


def _pct(n: int, d: int) -> str:
    return f"{100 * n / d:.1f}% ({n}/{d})" if d else "n/a"


def summarise(scores: list[dict]) -> dict:
    out: dict = {"rows": len(scores), "drafted": sum(s["drafted"] for s in scores)}
    for k in FIELDS:
        have = [s for s in scores if s[k]["has"]]
        if k == "resolution":
            out[k] = {"n": len(have), "exact": sum(s[k]["exact"] for s in have),
                      "asWritten": sum(s[k]["asWritten"] for s in have),
                      "text": sum(s[k].get("text", False) for s in have)}
            continue
        out[k] = {"n": len(have), "exact": sum(s[k]["exact"] for s in have), "ci": sum(s[k]["ci"] for s in have),
                  "f1": round(sum(s[k]["f1"] for s in have) / len(have), 3) if have else None,
                  "drafted": sum(s[k]["drafted"] for s in have)}
        if k in ("species", "host"):
            out[k]["same"] = sum(s[k].get("same", False) for s in have)
    # host and domain also when the checklist has none: both empty is a match
    for k in ("host", "domain"):
        out[k]["all_rows_exact"] = sum(s[k]["exact"] for s in scores)
    rel = [r for s in scores for r in s["related"]]
    found = [r for r in rel if r["pdb_in_draft"]]
    out["related"] = {"n": len(rel), "in_draft": len(found), "under_main": sum(r["under_main"] for r in rel),
                      "exact": sum(r["exact"] for r in found), "ci": sum(r["ci"] for r in found),
                      "f1_found": round(sum(r["f1"] for r in found) / len(found), 3) if found else None,
                      "f1_all": round(sum(r.get("f1", 0.0) for r in rel) / len(rel), 3) if rel else None,
                      "res": sum(r["res"] for r in found), "extra_lines": sum(s["extraLines"] for s in scores)}
    pl = [s["placement"] for s in scores]
    fam = [p for p in pl if p["family_truth"] and p["family_pred"]]
    sg = [p for p in pl if p["sg_mapped"]]
    kind = [p for p in pl if p["kind_truth"]]
    mast = [p for p in pl if p["master_truth"]]
    out["placement"] = {
        "family": {"n": len(fam), "ok": sum(p["family_truth"] == p["family_pred"] for p in fam)},
        "subfamily": {"n": len(sg), "ok": sum(p["sg_ok"] for p in sg), "top3": sum(p["sg_top3"] for p in sg),
                      "unmapped": sum(1 for p in pl if not p["sg_mapped"])},
        "kind": {"n": len(kind), "ok": sum(p["kind_truth"] == p["kind_pred"] for p in kind),
                 "confusion": dict(Counter(f"{p['kind_truth']}->{p['kind_pred']}" for p in kind)),
                 "rules": dict(Counter(p["rule"] or "none" for p in pl))},
        "master": {"n": len(mast), "ok": sum(p["master_pred"] == p["master_truth"] for p in mast),
                   "pred_daughter": sum(p["kind_pred"] == "daughter" for p in mast)},
    }
    return out


def report_lines(name: str, s: dict) -> list[str]:
    L = [f"### {name}: {s['rows']} rows ({s['drafted']} drafted)", "",
         "| Field | Rows with a value | Exact | Exact, ignoring case | Token F1 |", "|---|---|---|---|---|"]
    for k in FIELDS:
        v = s[k]
        if k == "resolution":
            L.append(f"| resolution (value) | {v['n']} | {_pct(v['exact'], v['n'])} | | |")
            L.append(f"| resolution (as written, 2 decimals) | {v['n']} | {_pct(v['asWritten'], v['n'])} | | |")
            if "text" in v:
                L.append(f"| resolution (draft text = approved text) | {v['n']} | {_pct(v['text'], v['n'])} | | |")
            continue
        L.append(f"| {k} | {v['n']} | {_pct(v['exact'], v['n'])} | {_pct(v['ci'], v['n'])} | {v['f1']} |")
    for k in ("species", "host"):
        L.append(f"| {k}: same organism (strain, abbreviation or cell line aside) | {s[k]['n']} | "
                 f"{_pct(s[k]['same'], s[k]['n'])} | | |")
    for k in ("host", "domain"):
        L.append(f"| {k} (all rows; both empty = match) | {s['rows']} | {_pct(s[k]['all_rows_exact'], s['rows'])} | | |")
    r = s["related"]
    L += ["", "| Related lines | |", "|---|---|",
          f"| lines in the approved text | {r['n']} |",
          f"| PDB drafted as a related line | {_pct(r['in_draft'], r['n'])} |",
          f"| ... under the main PDB | {_pct(r['under_main'], r['n'])} |",
          f"| wording exact (of drafted) | {_pct(r['exact'], r['in_draft'])} |",
          f"| wording exact, ignoring case | {_pct(r['ci'], r['in_draft'])} |",
          f"| token F1 (drafted / all, missing = 0) | {r['f1_found']} / {r['f1_all']} |",
          f"| resolution right (of drafted) | {_pct(r['res'], r['in_draft'])} |"]
    p = s["placement"]
    L += ["", "| Placement | |", "|---|---|",
          f"| family (group) | {_pct(p['family']['ok'], p['family']['n'])} |",
          f"| subfamily (top 1) | {_pct(p['subfamily']['ok'], p['subfamily']['n'])} |",
          f"| subfamily (in top 3) | {_pct(p['subfamily']['top3'], p['subfamily']['n'])} |",
          f"| subfamily name not matched to mpstruc | {p['subfamily']['unmapped']} rows |",
          f"| parent vs daughter | {_pct(p['kind']['ok'], p['kind']['n'])} |",
          f"| family master (daughters) | {_pct(p['master']['ok'], p['master']['n'])} |",
          "", "Parent/daughter confusion (approved -> drafted): " +
          ", ".join(f"{k} {v}" for k, v in sorted(p["kind"]["confusion"].items())) + ".",
          "Rule that placed the main PDB: " + ", ".join(f"{k} {v}" for k, v in sorted(p["kind"]["rules"].items())) + ".",
          ""]
    return L


def run(split_name: str = "all", write: bool = False) -> dict:
    _patch_caches()
    rows = template.load_rows()
    split = template.load_split(rows)
    rev = [r for r in template.reviewed_rows(rows) if r["clean"]]
    if split_name != "all":
        rev = [r for r in rev if split.get(r["index"]) == split_name]
    public = rcsb.current_entry_ids()
    db = load(source_xml())
    S = automation._full_summaries(db)
    settings_path = ROOT / "model.json"
    settings = json.loads(settings_path.read_text()) if settings_path.exists() else {}
    conf, model = settings.get("confidence", {}), settings.get("model")
    kb_full = automation.build_kb(db, S)
    sg_names, sg_group = kb_full.sg_names, kb_full.sg_group
    # one lookup for every structure, so each row is served from memory
    every = sorted({p for r in rev for p in row_ids(r, public)})
    for f in (rcsb.entry_entities, rcsb.entry_summaries, rcsb.entry_extras, rcsb.entry_families, rcsb.entry_details):
        f(every)
    skipped = Counter()
    scores, details = [], []
    for i, r in enumerate(rev):
        if r["mainPdb"] not in public:
            skipped["main PDB not public"] += 1
            continue
        d = draft_row(r, db, S, conf, model, public)
        if d is None:
            skipped["could not be drafted"] += 1
            continue
        sc = score_row(r, d, sg_names, sg_group)
        sc["split"] = split.get(r["index"])
        sc["inSnapshot"] = r["mainPdb"] in kb_full.by_pdb
        scores.append(sc)
        main = d.get("main") or {}
        details.append({"index": r["index"], "pdb": r["mainPdb"], "split": sc["split"], "score": sc,
                        "draft": {k: (main.get("mp") or {}).get(k) for k in ("name", "species", "expressedInSpecies",
                                                                          "taxonomicDomain", "resolution",
                                                                          "description")},
                        "placement": {k: main.get(k) for k in ("placement", "subgroup", "subgroupName", "ownerPdb",
                                                                "rule")},
                        "lines": d["lines"]})
        if (i + 1) % 25 == 0:
            print(f"  {i + 1}/{len(rev)} rows", file=sys.stderr)
    result = {"split": split_name, "skipped": dict(skipped), "all": summarise(scores),
              "train": summarise([s for s in scores if s["split"] == "train"]),
              "heldout": summarise([s for s in scores if s["split"] == "heldout"]),
              "inSnapshot": sum(s["inSnapshot"] for s in scores)}
    if write:
        EVAL_JSON.write_text(json.dumps(details, ensure_ascii=False, indent=0), encoding="utf-8")
        RESULT_JSON.write_text(json.dumps(result, indent=0), encoding="utf-8")
    return result


def baseline_md(res: dict, cov: dict, split_counts: dict) -> str:
    L = ["# Checklist baseline: drafts vs the supervisor-approved entries", "",
         "Generated by `python -m mpstruc.template_eval --split all --write`. Aggregate numbers only: the",
         "checklist is private curation data and is never committed (it lives in the gitignored",
         "`cache/template/`).", "",
         "## How it is measured", "",
         "* **Truth**: the checklist rows the supervisor marked ready ('Ready for upload', 'Ready to upload',",
         "  'Ok for upload'; any colour), with the corrections applied: red text kept, gray or struck text",
         "  dropped (`mpstruc/template.py`).",
         "* **Draft**: the current code on the path the weekly job uses: `automation.propose` (placement,",
         "  subfamily from `subgroup_scores`, owner) and `automation.add_listings` (`listing.build`), against the",
         "  official mpstruc snapshot with the row's own structures removed, so no official name or placement",
         "  of the row leaks into its draft.",
         "  Caveat: the learned tables the drafts use (`ligand_usage.json`, `style_lexicon.json`) were built",
         "  from the whole snapshot, which includes many of these rows' official entries; that is a small,",
         "  indirect advantage the weekly job does not have for new releases.",
         "* **Fields**: exact match after resolving markup and entities and collapsing spaces; token F1 on",
         "  lower-cased words. Related lines are matched by PDB ID, wherever the draft put them.",
         "* **Placement**: 'Unique family master' = new parent, 'Not unique, family master: X' = daughter of X;",
         "  the checklist's subfamily name is matched to an mpstruc subfamily by its words ('GPCR Class A' ->",
         "  'G Protein-Coupled Receptors: Class A').", "",
         "## Checklist parse", ""]
    for k, v in cov.items():
        L.append(f"* {k}: {v}")
    L += [f"* frozen split of reviewed rows (by row family): {split_counts}", "",
          f"Scored: the {res['all']['rows'] + sum(res['skipped'].values())} reviewed rows with a clean entry; "
          f"rows not drafted: {res['skipped'] or 'none'}. Main PDB already in the official snapshot "
          f"(drafted without it): {res['inSnapshot']} of {res['all']['rows']}.", ""]
    a = res["all"]
    pl, rel = a["placement"], a["related"]
    conf = pl["kind"]["confusion"]
    as_related = sum(v for k, v in conf.items() if k.endswith("->related"))
    L += ["## What the baseline shows", "",
          f"* **Names are the weak point**: {_pct(a['name']['exact'], a['name']['n'])} exact, token F1 "
          f"{a['name']['f1']}. The draft names the protein from the PDB/UniProt (or the family's mpstruc name) and "
          "adds the condition from the PDB title; the approved names use the curators' protein name and their own "
          "condition wording (reports/template_style.md).",
          f"* **Related lines**: {_pct(rel['in_draft'], rel['n'])} of the approved related structures get a "
          f"drafted line, but only {_pct(rel['under_main'], rel['n'])} under the row's main PDB, and their wording "
          f"is exact for {_pct(rel['exact'], rel['in_draft'])} (F1 {rel['f1_found']}). Resolutions are right "
          f"({_pct(rel['res'], rel['in_draft'])}).",
          f"* **Which structure leads**: the main PDB was drafted as a related entry of another structure in "
          f"{as_related} of {pl['kind']['n']} rows (mostly 'same-paper-batch': the automation leads a paper with its "
          "first-deposited structure; curators often pick another one).",
          f"* **Species, resolution, method, domain letter** are mostly right (species same organism "
          f"{_pct(a['species']['same'], a['species']['n'])}, resolution {_pct(a['resolution']['exact'], a['resolution']['n'])}, "
          f"method {_pct(a['method']['ci'], a['method']['n'])} ignoring case, domain {_pct(a['domain']['exact'], a['domain']['n'])} "
          "where written); curators leave the domain letter out in many rows.",
          f"* **Host**: {_pct(a['host']['exact'], a['host']['n'])} exact but {_pct(a['host']['same'], a['host']['n'])} the same "
          "organism: curators write the cell line ('HEK293 cells') or an abbreviated name ('S. frugiperda').",
          f"* **Placement**: subfamily {_pct(pl['subfamily']['ok'], pl['subfamily']['n'])} (top 3 "
          f"{_pct(pl['subfamily']['top3'], pl['subfamily']['n'])}), family master {_pct(pl['master']['ok'], pl['master']['n'])}, "
          f"parent vs daughter {_pct(pl['kind']['ok'], pl['kind']['n'])}.", "",
          "## Parse check", "",
          "Two random samples of 15 reviewed rows (`python -m mpstruc.template check 15 --seed 7` and `--seed 11`,",
          "local only) were compared by hand with the Word file. After fixing what the first sample showed (labels",
          "run together on one line, a subfamily without its label, 'Not a unique family: X'), 29 of the 30 rows",
          "parse correctly in every field; the other is a row whose cell holds only a related line, not an entry",
          "(it is not 'clean' and is not scored).", "",
          "## Results", ""]
    for name in ("all", "train", "heldout"):
        L += report_lines({"all": "All reviewed rows", "train": "TRAIN", "heldout": "HELD-OUT"}[name], res[name])
    return "\n".join(L) + "\n"


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.template_eval")
    ap.add_argument("--split", choices=("train", "heldout", "all"), default="all")
    ap.add_argument("--write", action="store_true",
                    help="write reports/template_baseline.md (aggregate) and cache/template/eval_rows.json")
    ap.add_argument("--json", action="store_true", help="print the aggregate numbers as JSON")
    ap.add_argument("--report-only", action="store_true",
                    help="rewrite reports/template_baseline.md from the last --write run, without drafting again")
    args = ap.parse_args(argv)
    if args.report_only:
        res = json.loads(RESULT_JSON.read_text(encoding="utf-8"))
        args.write = True
    else:
        res = run(args.split, write=args.write)
    if args.json:
        print(json.dumps({k: res[k] for k in ("split", "skipped", args.split if args.split != "all" else "all")},
                         indent=1))
    else:
        print("\n".join(report_lines(args.split, res[args.split if args.split != "all" else "all"])))
    if args.write:
        rows = template.load_rows()
        split = template.load_split(rows)
        REPORT.write_text(baseline_md(res, template.coverage(rows), dict(Counter(split.values()))), encoding="utf-8")
        print(f"wrote {REPORT.relative_to(ROOT)}")


if __name__ == "__main__":
    main(sys.argv[1:])
