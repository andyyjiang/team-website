"""What the supervisor's corrections in the curators' checklist teach about mpstruc style.

    python -m mpstruc.template_style        # writes reports/template_style.md (aggregate only)

Every gray -> red edit (template.py) is put in a field (name, species, host,
domain letter, resolution, method line, related-line wording, family,
subfamily, master, ...) and a category (alias dropped, state wording, ligand
wording, capitalisation, ...). The report gives counts and generic, invented
examples only: the checklist is private, so no row or entry text of it is
ever written to a committed file.
"""
from __future__ import annotations

import re
import sys
from collections import Counter, defaultdict

from . import template
from .report import ROOT

REPORT = ROOT / "reports" / "template_style.md"

ORGANISM_WORDS = r"human|homo sapiens|mouse|murine|rat|bovine|porcine|yeast|bacterial|zebrafish|chicken|e\. coli|" \
                 r"rabbit|drosophila|arabidopsis|oryza sativa|[A-Z][a-z]+ [a-z]+\?"
STATE = r"\bstates?\b|\bforms?\b|conformation|\bapo\b|open|closed|inward|outward|occluded|nucleotide-free|" \
        r"\bE[12]\b|E1P|E2P|desensiti|resting|activated|inactive|intermediate|dimer|monomer|trimer|tetramer|homo|hetero"
LIGAND = r"\bbound\b|complex|\bwith\b|agonist|antagonist|inhibitor|substrate|ligand|modulator|peptide|toxin|nanobody|fab\b"
MUTATION = r"mutant|wild[- ]type|variant|\b[A-Z]\d{1,4}[A-Z]\b|deletion|truncat|\bdelta\b|Δ"
MAP = r"refinement|\bmap\b|consensus|dataset|composite|reconstruction|class\s*\d|focused|masked"
ENV = r"nanodisc|detergent|liposome|\blipid|\bpH\b|\bfrom\b|purified|\bin [A-Za-z]+ (?:cells|membrane)"
ALIAS = r"\balso\b|\baka\b|known as|\bor\b|precursor|\(|\)"


def _alnum(s: str) -> str:
    return re.sub(r"[\W_]+", "", template.plain(s)).lower()


def field_of(row: dict, e: dict) -> str:
    """Which part of the entry an edit is in."""
    cell = e["cell"]
    if template.STATUS.search(e["new"] + e["old"]) and len((e["new"] + e["old"]).split()) <= 6:
        return "status"
    if cell == 0:
        return "row number / curator / date"
    if cell == 1:
        return "main PDB"
    if cell == 3:
        final = row["text"]["final"][3][e["para"]] if e["para"] < len(row["text"]["final"][3]) else ""
        orig = row["text"]["original"][3][e["para"]] if e["para"] < len(row["text"]["original"][3]) else ""
        ln = (final + " " + orig).lower()
        if re.search(r"sub\s*-?\s*family", ln):
            return "subfamily"
        if re.search(r"(?<![a-z])family\s*:", ln) and not re.search(r"master", ln):
            return "family"
        if re.search(r"unique|master|parent\s*:", ln):
            return "master / unique"
        if re.search(r"sort|below|after|before", ln):
            return "sort order"
        if re.search(r"pub\s*med", ln):
            return "PubMed ID"
        # a red value on its own line right after a 'Subfamily:' label
        prev = row["text"]["final"][3][max(0, e["para"] - 3):e["para"]]
        if e["whole"] and any(re.search(r"sub\s*-?\s*family\s*:?\s*$", p, re.I) for p in prev):
            return "subfamily"
        return "comment (column 3)"
    paras = row["text"]["final"][2]
    final = template.clean(paras[e["para"]]) if e["para"] < len(paras) else ""
    orig_paras = row["text"]["original"][2]
    orig = template.clean(orig_paras[e["para"]]) if e["para"] < len(orig_paras) else ""
    rel = template.related_line(final) or template.related_line(orig)
    hdr = template.split_header(final) or template.split_header(orig)
    if e["whole"]:
        if rel:
            return "related line added/removed"
        if hdr:
            return "entry line added/removed"
        if template.is_method_line(final or orig):
            return "method line"
        return "comment (column 2)"
    if rel:
        m = re.search(rf"{template.RES}", final)
        if m and e["pos"] >= m.start() - 1:
            return "related line: resolution / PDB"
        return "related-line wording"
    if hdr:
        h = template.split_header(final) or {}
        name = h.get("name") or ""
        end = final.find(name) + len(name) if name and final.find(name) >= 0 else None
        if end is not None and e["pos"] < end:
            return "name"
        txt = (e["old"] + e["new"]).strip()
        hp = final.lower().find("(expressed")
        if re.fullmatch(r"[EBAV]", txt):
            return "domain letter"
        if hp >= 0 and e["pos"] >= hp:
            m = re.search(rf"{template.RES}", final[hp:])
            if m and e["pos"] >= hp + m.start() - 1:
                return "resolution"
            return "host"
        if re.search(r"\d", txt) and re.search(rf"{template.RES}", final):
            return "resolution"
        return "species"
    if template.is_method_line(final or orig):
        return "method line"
    return "other entry text"


def category_of(e: dict, field: str) -> str:
    old, new = e["old"].strip(), e["new"].strip()
    both = f"{old} {new}"
    if field in ("status", "comment (column 2)", "comment (column 3)", "row number / curator / date"):
        return field
    if field in ("family", "subfamily", "master / unique", "sort order", "PubMed ID", "main PDB",
                 "related line: resolution / PDB", "resolution", "domain letter"):
        return f"{field}: " + ("corrected" if e["type"] == "replace" else
                               "added" if e["type"] == "insert" else "removed")
    if old and new and old.lower() == new.lower():
        return "capitalisation"
    if old and new and _alnum(old) == _alnum(new):
        return "punctuation / spacing / markup" if ("<su" in both) else "punctuation / spacing"
    if not _alnum(old + new):
        return "punctuation / spacing"
    if "<sub" in both or "<sup" in both:
        return "markup (sub/superscript)"
    if re.search(rf"(?i)^(?:{ORGANISM_WORDS})\b", old) and field in ("name", "species", "related-line wording"):
        return "organism word in the name dropped/replaced" if field == "name" else "species spelling"
    if field == "species":
        return "species spelling"
    if field == "host":
        return "host spelling"
    if re.search(MUTATION, both):
        return "mutation / variant wording"
    if re.search(STATE, both, re.I):
        return "state / form wording"
    if re.search(LIGAND, both, re.I):
        return "ligand / partner wording"
    if re.search(MAP, both, re.I):
        return "map / refinement wording"
    if re.search(ENV, both, re.I):
        return "environment / source wording"
    if e["type"] == "delete" and (re.search(ALIAS, old, re.I) or len(old.split()) >= 3):
        return "alias / long form / extra description dropped"
    if e["type"] == "delete":
        return "words removed (other)"
    if e["type"] == "insert":
        if re.fullmatch(r"\(?[A-Z0-9][A-Za-z0-9-]{1,10}\)?(?:\s+or\s+)?", new):
            return "gene / short name added"
        return "words added (other)"
    if re.search(r"\b[A-Z0-9]{2,}[0-9A-Z]*\b", new) and len(new.split()) <= 3 and len(old.split()) >= 1:
        return "protein naming: replaced with gene / short name"
    return "reworded (other)"


# Generic examples, invented (never taken from the checklist).
EXAMPLES = {
    "name": {
        "alias / long form / extra description dropped": "'Xyz channel (also called ABC1), apo form' -> 'Xyz channel (ABC1), apo form'",
        "organism word in the name dropped/replaced": "'Human sodium transporter NTX1' -> 'Sodium transporter NTX1'",
        "gene / short name added": "'Calcium pump member 1 (PMX1)' -> 'Calcium pump member 1 (GENE1 or PMX1)'",
        "protein naming: replaced with gene / short name": "'Human widget transporter' -> 'GENE9 widget transporter'",
        "state / form wording": "'Pump, E1-X-ligand state, class 3' -> 'Pump, in XE1 state'",
        "ligand / partner wording": "'Receptor - Gx complex with Y' -> 'Receptor - Gx complex with bound Y'; 'with in complex with Z' -> 'in complex with Z'",
        "mutation / variant wording": "'Wild-type Abc transporter' -> 'Abc transporter, wild-type'; 'X mutant 1 (variant A)' -> 'X (variant A) mutant'",
        "capitalisation": "'With bound X' -> 'with bound X'",
        "words added (other)": "'AbcQ, apo form' -> 'AbcQ membrane protein, apo form'",
        "words removed (other)": "'Abc-associated widget protein' -> 'widget protein'",
    },
    "related-line wording": {
        "ligand / partner wording": "'bound X, 3.10 Å: 9ABC' -> 'with bound X, 3.10 Å: 9ABC'",
        "state / form wording": "'open, with bound X, open state' -> 'with bound X, open state'",
        "map / refinement wording": "'complex, local refinement, dataset 2' -> 'local refinement'",
        "mutation / variant wording": "'X mutant 2 (variant B)' -> 'X (variant B) mutant'",
        "capitalisation": "'With bound X' -> 'with bound X'",
    },
}


def analyse(rows: list[dict]) -> dict:
    real = template.real_rows(rows)
    by_field: Counter = Counter()
    by_cat: dict[str, Counter] = defaultdict(Counter)
    by_type: Counter = Counter()
    reviewed_edits = 0
    for r in real:
        for e in r["edits"]:
            f = field_of(r, e)
            c = category_of(e, f)
            by_field[f] += 1
            by_cat[f][c] += 1
            by_type[e["type"]] += 1
            reviewed_edits += r["reviewed"]
    # field-level changes between the original and the corrected parse (reviewed rows)
    changed: Counter = Counter()
    rev = template.reviewed_rows(rows)
    rel_changed = rel_total = 0
    for r in rev:
        a, b = r["original"].get("entry") or {}, r.get("entry") or {}
        if a and b:
            for k in ("name", "species", "domain", "host", "resolution", "method"):
                if template.plain(a.get(k)) != template.plain(b.get(k)):
                    changed[k] += 1
            ra = {x["pdb"]: x for x in a.get("related") or []}
            for x in b.get("related") or []:
                rel_total += 1
                y = ra.get(x["pdb"])
                if not y or template.plain(y["what"]) != template.plain(x["what"]) or y["res"] != x["res"]:
                    rel_changed += 1
        for k in ("family", "subfamily", "master"):
            if (r["original"].get(k) or None) != (r.get(k) or None):
                changed[k] += 1
    return {"by_field": by_field, "by_cat": by_cat, "by_type": by_type, "edits": sum(by_field.values()),
            "reviewed_edits": reviewed_edits, "changed": changed, "rel_changed": rel_changed, "rel_total": rel_total,
            "reviewed": len(rev), "rows_with_edits": sum(1 for r in real if r["edits"]), "rows": len(real),
            "norms": norms(rev)}


def norms(rev: list[dict]) -> dict:
    """How the approved entries are written (shares over reviewed rows)."""
    ents = [r["entry"] for r in rev if r.get("entry") and template.entry_is_clean(r["entry"])]
    rels = [x for e in ents for x in e.get("related") or []]
    hosts = Counter(e.get("host") for e in ents if e.get("host"))
    host_kind = Counter()
    for h, n in hosts.items():
        hl = h.lower()
        if "hek" in hl or "cells" in hl:
            host_kind["cell line written ('HEK293 cells', 'Sf9 cells')"] += n
        elif re.match(r"^[A-Z]\.\s", h):
            host_kind["abbreviated genus ('S. frugiperda', 'E. coli')"] += n
        else:
            host_kind["full species name"] += n
    meth = Counter(template.plain(e.get("method")).lower() for e in ents if e.get("method"))
    first = Counter()
    for x in rels:
        w = template.plain(x["what"])
        first["starts lower-case" if w[:1].islower() else "starts upper-case" if w[:1].isupper() else "other"] += 1
    phr = Counter()
    for e in ents:
        n = template.plain(e["name"]).lower()
        for p, rx in (("'with bound'", r"\bwith bound\b"), ("'in complex with'", r"\bin complex with\b"),
                      ("'apo form'", r"\bapo form\b"), ("'apo state'", r"\bapo state\b"),
                      ("'... state'", r"\bstate\b"), ("G-protein complex ('- Gs complex')", r"-\s*g\s*[a-z0-9]*\s+complex")):
            if re.search(rx, n):
                phr[p] += 1
    return {
        "entries": len(ents), "related": len(rels),
        "header resolution with 2 decimals": sum(bool(re.fullmatch(r"\d+\.\d\d", e.get("resolution") or "")) for e in ents),
        "related resolution with 2 decimals": sum(bool(re.fullmatch(r"\d+\.\d\d", x.get("res") or "")) for x in rels),
        "with domain letter": sum(bool(e.get("domain")) for e in ents),
        "with host": sum(bool(e.get("host")) for e in ents),
        "host style": host_kind,
        "method lines": meth.most_common(6),
        "related line first letter": first,
        "name phrases": phr,
        "comma_sep": sum(e.get("sep") == "comma" for e in ents),
    }


def _pct(n: int, d: int) -> str:
    return f"{100 * n / d:.0f}%" if d else "n/a"


def style_md(a: dict) -> str:
    L = ["# Checklist style findings: what the supervisor corrects", "",
         "Generated by `python -m mpstruc.template_style` from the curators' checklist (private: kept only in",
         "the gitignored `cache/template/`). Counts are aggregate; every example below is invented to show",
         "the pattern and is not taken from the checklist.", "",
         "Reading the formatting: red text is the supervisor's correction (kept), gray or struck-through",
         "text is incorrect (dropped). A row counts as reviewed when it says 'Ready for upload' /",
         "'Ready to upload' / 'Ok for upload' (`mpstruc/template.py`).", "",
         "## Overview", "",
         f"* rows with content: {a['rows']}; rows with at least one red or gray edit: {a['rows_with_edits']}",
         f"* edits (maximal red/gray stretches): {a['edits']} "
         f"({', '.join(f'{k} {v}' for k, v in a['by_type'].most_common())}); in reviewed rows: {a['reviewed_edits']}",
         f"* reviewed rows: {a['reviewed']}", "",
         "## Edits by field", "", "| Field | Edits |", "|---|---|"]
    for f, n in a["by_field"].most_common():
        L.append(f"| {f} | {n} |")
    L += ["", "## Field-level changes in reviewed rows (original parse vs corrected parse)", "",
          "| Field | Reviewed rows where the correction changed it |", "|---|---|"]
    for k in ("name", "species", "host", "domain", "resolution", "method", "family", "subfamily", "master"):
        L.append(f"| {k} | {a['changed'].get(k, 0)} |")
    L.append(f"| related lines (wording or resolution, per line) | {a['rel_changed']} of {a['rel_total']} |")
    L += ["", "## Categories within the entry text", ""]
    for f in ("name", "related-line wording", "species", "host", "method line", "other entry text",
              "related line added/removed", "entry line added/removed"):
        cats = a["by_cat"].get(f)
        if not cats:
            continue
        L += [f"### {f} ({sum(cats.values())} edits)", "", "| Category | Edits | Generic example (invented) |", "|---|---|---|"]
        for c, n in cats.most_common():
            L.append(f"| {c} | {n} | {EXAMPLES.get(f, {}).get(c, '')} |")
        L.append("")
    L += ["### Placement and other columns", "", "| Category | Edits |", "|---|---|"]
    for f in ("family", "subfamily", "master / unique", "sort order", "PubMed ID", "main PDB", "resolution",
              "domain letter", "related line: resolution / PDB"):
        for c, n in (a["by_cat"].get(f) or Counter()).most_common():
            L.append(f"| {c} | {n} |")
    L.append("")
    nm = a["norms"]
    e, r = nm["entries"], nm["related"]
    name_cats = a["by_cat"].get("name", Counter()) + a["by_cat"].get("related-line wording", Counter())

    def cn(c: str) -> int:
        return name_cats.get(c, 0)
    L += ["## How approved entries are written (reviewed rows)", "",
          f"* entries parsed cleanly: {e}; their related lines: {r}",
          f"* resolution with two decimals: header {_pct(nm['header resolution with 2 decimals'], e)}, "
          f"related lines {_pct(nm['related resolution with 2 decimals'], r)}",
          f"* domain letter written: {_pct(nm['with domain letter'], e)}; expression host written: {_pct(nm['with host'], e)}",
          "* host style: " + ", ".join(f"{k} {v}" for k, v in nm["host style"].most_common()),
          "* method lines: " + ", ".join(f"'{k}' {v}" for k, v in nm["method lines"]),
          "* related lines: " + ", ".join(f"{k} {v}" for k, v in nm["related line first letter"].most_common()),
          "* phrases in names: " + ", ".join(f"{k} {v}" for k, v in nm["name phrases"].most_common()),
          f"* name and species separated by a comma instead of ':': {nm['comma_sep']}",
          "",
          "## Style rules these corrections imply", "",
          "Counts are edits in the categories above (all rows); the share is over approved entries.", "",
          f"1. **Name: the protein, then its condition.** Edits to names and related lines are mostly about the condition "
          f"(ligand/partner wording {cn('ligand / partner wording')}, state wording {cn('state / form wording')}, "
          f"mutant wording {cn('mutation / variant wording')}) and about what is not the protein's name: an "
          f"organism word ('Human ...') dropped {cn('organism word in the name dropped/replaced')}, aliases and "
          f"long expansions dropped {cn('alias / long form / extra description dropped')}, a gene or short name "
          f"put in {cn('gene / short name added') + cn('protein naming: replaced with gene / short name')}.",
          "2. **Ligands and partners**: 'with bound X' for small molecules, peptides and toxins, 'in complex",
          "   with Y' for proteins and '- G<sub>x</sub> complex' for G proteins; 'bound' is added where it is",
          f"   missing. Approved names use 'with bound' {nm['name phrases'].get(chr(39) + 'with bound' + chr(39), 0)} times and",
          f"   'in complex with' {nm['name phrases'].get(chr(39) + 'in complex with' + chr(39), 0)} times.",
          "3. **States**: the curators' short state ('apo form', 'inward-facing state', 'in E1 state') after a",
          "   comma; dataset or class numbers that only label a map are dropped.",
          "4. **Mutants**: 'X mutant' / 'wild-type' after the protein name, dataset numbering dropped.",
          f"5. **Related lines** name only what differs, '<what>, 3.10 Å: 9ABC', with two decimals "
          f"({_pct(nm['related resolution with 2 decimals'], r)} of approved lines); "
          f"{_pct(nm['related line first letter'].get('starts lower-case', 0), r)} start lower-case.",
          f"6. **Header**: two decimals ({_pct(nm['header resolution with 2 decimals'], e)}), the domain letter between "
          f"double spaces ({_pct(nm['with domain letter'], e)} write it), the host as '(expressed in ...)' "
          f"({_pct(nm['with host'], e)}); hosts are written as the cell line ('HEK293 cells') or the species, often "
          "abbreviated ('S. frugiperda'), so the host field is not a plain copy of the PDB's host organism.",
          f"7. **Placement**: the subfamily is the most corrected column ({a['by_field'].get('subfamily', 0)} edits, "
          f"{a['changed'].get('subfamily', 0)} reviewed rows changed): the correction names the existing mpstruc "
          f"subfamily exactly instead of an informal or wrong one. The master is corrected in "
          f"{a['changed'].get('master', 0)} reviewed rows.",
          ""]
    return "\n".join(L)


def main(argv: list[str] | None = None) -> None:
    rows = template.load_rows()
    a = analyse(rows)
    REPORT.write_text(style_md(a), encoding="utf-8")
    print(f"wrote {REPORT.relative_to(ROOT)}: {a['edits']} edits")


if __name__ == "__main__":
    main(sys.argv[1:])
