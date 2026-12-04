"""How official mpstruc names structures whose protein chain is fused to a partner.

    python -m mpstruc.fusion_names        # writes reports/fusion_names.md (from the caches)

For every official parent and daughter with PDB details in the cache, the chain
that holds a membrane protein is checked for a fused partner: a routine
crystallisation or stabilising partner (BRIL, T4 lysozyme, PGS, rubredoxin,
flavodoxin, xylanase, GFP, ...) by its UniProt entry or its name in the PDB's
chain name, or a designed partner (a de novo fiducial) named in the chain's
name. Then: does the mpstruc name name the partner, and does it give the
insertion site (ICL3, N-terminal, C-terminal)? listing.fusion_partner follows
what this measures. Aggregate counts and public PDB IDs only.
"""
from __future__ import annotations

import json
import re
from collections import Counter

from . import listing, rcsb
from .automation import FUSION_UNIPROT, source_xml
from .model import load
from .report import ROOT
from .text import to_text

# partner: (UniProt accessions, words in a PDB chain name, words in an mpstruc name)
PARTNERS = {
    "BRIL": ({"P0ABE7"}, r"\bbril\b|b562", r"(?<!anti-)bril|b562"),
    "T4 lysozyme": ({"P00720"}, r"t4 lysozyme|endolysin|\bt4l\b", r"lysozyme|t4l"),
    "PGS": ({"Q9ZEU2", "Q9V2J8"}, r"glycogen synthase|\bpgs\d*\b", r"\bpgs|glycogen synthase"),
    "rubredoxin": ({"P0ACJ8"}, r"rubredoxin", r"rubredoxin"),
    "flavodoxin": (set(), r"flavodoxin", r"flavodoxin"),
    "GFP-like": ({"P42212"}, r"green fluorescent|\b[em]?gfp\b|neongreen|venus|cherry", r"gfp|fluorescent|neongreen|venus"),
    # (by UniProt only: a maltose transporter's own chains say 'maltose')
    "MBP": ({"P0AEX9"}, r"^$", r"\bmbp\b|maltose"),
    "thioredoxin": ({"P0AA25"}, r"^$", r"thioredoxin"),
    "glycosidase (xylanase, sialidase, endoglucanase)": (set(), r"xylanase|sialidase|endoglucanase", r"xylanase|sialidase|endoglucanase"),
    "luciferase fragment (LgBiT)": (set(), r"lgbit|luciferase", r"lgbit|luciferase|bit\b"),
}
SITE_WORDS = r"\bicl\s*\d|intracellular loop|\b[nc]-terminal|\becl\s*\d"


def measure(db=None, details: dict | None = None) -> dict:
    db = db or load(source_xml())
    entries = list(db.entries())
    if details is None:  # what is cached only: the measure never asks the PDB
        path = rcsb.CACHE_DIR / "entry_details_v2.json"
        details = json.loads(path.read_text()) if path.exists() else {}
    rows = []
    for e in entries:
        det = details.get(e.pdbCode.upper())
        if not det:
            continue
        name = to_text(e.name or "")
        for ent in listing._protein_entities(det):
            ups, desc = listing._uniprots(ent), listing._desc(ent)
            own = ups - FUSION_UNIPROT
            if not own:
                continue
            kind = None
            for k, (accs, chain_words, _) in PARTNERS.items():
                if ups & accs or (re.search(chain_words, desc, re.I) and re.search(r",|-|/|fus|chim", desc, re.I)):
                    kind = k
                    break
            designed = None
            if not kind:
                for pat in listing.PARTNER_IN_DESC:
                    m = pat.search(desc)
                    if m and not listing.ROUTINE_PARTNER.match(m.group(1)) and listing.DESIGNED.search(desc):
                        designed = m.group(1)
                        break
                kind = "designed" if designed else None
            if not kind:
                continue
            words = PARTNERS[kind][2] if kind in PARTNERS else re.escape(designed or "")
            rows.append({"pdb": e.pdbCode.upper(), "year": e.bibliography.year, "partner": kind,
                         "named": bool(re.search(words, name, re.I)), "site": bool(re.search(SITE_WORDS, name, re.I)),
                         "fusion_word": bool(re.search(r"fusion|construct|chimera", name, re.I)), "name": name})
            break
    by = Counter(r["partner"] for r in rows)
    named = Counter(r["partner"] for r in rows if r["named"])
    return {"entries": len(entries), "with_details": sum(1 for e in entries if details.get(e.pdbCode.upper())),
            "fused": len(rows), "by_partner": dict(by), "named": dict(named),
            "site_written": sum(r["site"] for r in rows),
            "named_examples": [(r["pdb"], r["year"], r["partner"], r["name"]) for r in rows if r["named"]]}


def report_md(m: dict) -> str:
    out = ["# Fusion partners in official mpstruc names", "",
           "Written by `python -m mpstruc.fusion_names` from the 2 Oct 2026 snapshot and the cached PDB",
           f"details ({m['with_details']:,} of {m['entries']:,} official parents and daughters have them).",
           f"{m['fused']} of those entries have a membrane-protein chain fused to a partner.",
           "The counts cover only the entries with cached details, not all of official mpstruc: entries",
           "outside the sample do name routine partners now and then (4U14 'disulfide-stabilized T4",
           "lysozyme (dsT4L)', 6LI1 'with flavodoxin fusion', 9M88 'GPR3 dimer, PGS fusion protein';",
           "9M88 has details but its GPR3 chain has no UniProt entry, so it is not counted). So routine",
           "partners are rarely named, not never.", "",
           "| Partner | Fused entries | Name names the partner |", "|---|---|---|"]
    for k, n in sorted(m["by_partner"].items(), key=lambda kv: -kv[1]):
        out.append(f"| {k} | {n} | {m['named'].get(k, 0)} |")
    out += ["", f"Names that give the insertion site (ICL3, N-/C-terminal, ...): {m['site_written']} of {m['fused']}.", "",
            "Names that do name the partner:", ""]
    out += [f"- {p} ({y}, {k}): {n}" for p, y, k, n in m["named_examples"]]
    out += ["", "**Rule kept in listing.py (fusion_partner).** Routine partners are left out of the name, as",
            "curators do (the five BRIL names are about the construct itself: a modified BRIL, BRIL replacing",
            "a loop, a named StaR-bRIL construct). A designed partner",
            "with no UniProt entry, named in the chain's PDB name, in an entry that says it is designed (a",
            "fiducial, de novo) is named as '<protein> - <PARTNER> (<designed fiducial protein>) <site> fusion'.",
            "The parenthetical wording is not taken from either source: the one official example (21TY)",
            "writes '(artificially designed fiducial marker) complex' and gets no site, which this rule would",
            "word differently, and the curators wrote '(de novo-designed α-helical fiducial protein)', which",
            "the PDB text ('Designing rigid protein fiducials') does not support. It is a placeholder until",
            "the user picks the wording.",
            "No official name gives a site; it is added, from the chain's UniProt alignment and the receptor's",
            "membrane segments, because the curators' own entries for the structures of the designed-fiducial",
            "paper (their report on 9ZJD-9ZJK) write it; it is left out when it cannot be derived.", ""]
    return "\n".join(out)


def main() -> None:
    m = measure()
    path = ROOT / "reports" / "fusion_names.md"
    path.write_text(report_md(m), encoding="utf-8")
    print(json.dumps({k: v for k, v in m.items() if k != "named_examples"}, indent=1))
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
