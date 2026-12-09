"""Writing conventions learned from approved entries, applied to draft listings.

    python -m mpstruc.template_rules build    # -> template_rules.json

The curators' checklist (template.py; private, gitignored) shows how the
supervisor wants entries written; the official mpstruc snapshot shows the
same conventions over many more entries. The rules here are the ones both
agree on, learned as aggregate counts (no row text is stored):

* HOST: how the expression host is written for each organism. Curators write
  the cell line for human cells ('HEK293 cells', not 'Homo sapiens'), the
  abbreviated genus for common hosts ('E. coli', 'S. frugiperda') and never the
  strain ('E. coli', not 'Escherichia coli BL21(DE3)'). The table keeps, per
  organism (genus initial + epithet), how often each written form occurs in the
  approved checklist rows (TRAIN split only) and in official entries of
  2020 onwards; a draft takes the most common form that is a valid way of
  writing its own host (the binomial, its abbreviation, or a cell line of that
  organism), the checklist's when it has at least `MIN_ROWS` rows.
* SPECIES: the source organism without strain, substrain or serovar
  ('Escherichia coli K-12' -> 'Escherichia coli'); names with 'sp.' and
  viruses are kept as the PDB writes them. Counted on official entries.
* LEAD: which structure of a study is the entry its related structures are
  listed under. Curators lead with the apo / ligand-free structure when the
  study has one, otherwise with the first deposited (automation.batch_leads).

`build` re-counts everything and writes template_rules.json; listing.py and
automation.py read that file (they fall back to no rule when it is missing).
"""
from __future__ import annotations

import argparse
import functools
import html
import json
import re
import sys
from collections import Counter, defaultdict

from .report import ROOT

RULES_PATH = ROOT / "template_rules.json"
MIN_ROWS = 3        # checklist rows needed before its form wins over the official one
MIN_OFFICIAL = 5    # official entries needed for a form to be used at all
SINCE_YEAR = "2020"

# Cell lines curators write as the host, and the organism they come from.
CELL_LINES = {"hek293": "homo sapiens", "hek 293": "homo sapiens", "hek-293": "homo sapiens", "hek": "homo sapiens",
              "expi293f": "homo sapiens", "expi293": "homo sapiens", "expi 293": "homo sapiens",
              "293t": "homo sapiens", "293f": "homo sapiens", "293s": "homo sapiens", "293": "homo sapiens",
              "hela": "homo sapiens", "sf9": "spodoptera frugiperda",
              "sf21": "spodoptera frugiperda", "high five": "trichoplusia ni", "hi5": "trichoplusia ni",
              "cho": "cricetulus griseus", "tni": "trichoplusia ni"}
# Words that make a source organism a virus or phage: kept as the PDB writes it.
VIRAL = re.compile(r"virus|phage|viridae|virales", re.I)
# Apo / ligand-free wording in a PDB title (the lead of a study, see automation.batch_leads).
APO_TITLE = re.compile(r"\b(?:apo|apo-state|apo-form|ligand[- ]free|unliganded|substrate[- ]free|"
                       r"nucleotide[- ]free|empty|resting)\b", re.I)
LIGAND_OR_MUTANT_TITLE = re.compile(
    r"\bbound\b|-bound\b|\bin complex with\b|\bcomplexed with\b|"
    r"\bwith (?:the )?(?:inhibitor|agonist|antagonist|ligand|substrate|drug|compound)|"
    r"\b[A-Z]\d{2,4}[A-Z]\b|\bmutant\b|\bmutation\b|\bvariant\b", re.I)


def _plain(s: str | None) -> str:
    s = html.unescape(re.sub(r"<[^>]+>", "", s or "")).replace(" ", " ")
    return re.sub(r"\s+", " ", s).strip(" ,;:.")


def organism_key(name: str | None) -> str:
    """'e coli' for 'Escherichia coli BL21(DE3)', 'E. coli' and 'E.coli'; a cell line
    counts as its organism ('HEK293 cells' -> 'h sapiens')."""
    p = _plain(name).lower()
    for cl, org in CELL_LINES.items():
        if re.match(rf"^{re.escape(cl)}(?![a-z])", p):
            p = org
            break
    w = re.findall(r"[a-z]+", p)
    return f"{w[0][0]} {w[1]}" if len(w) >= 2 else " ".join(w)


# Common names a host or species is sometimes written with, and the organism they mean.
COMMON_NAMES = {"human": "homo sapiens", "mouse": "mus musculus", "rat": "rattus norvegicus",
                "yeast": "saccharomyces cerevisiae", "baker's yeast": "saccharomyces cerevisiae",
                "bovine": "bos taurus", "cattle": "bos taurus", "pig": "sus scrofa", "chicken": "gallus gallus",
                "zebrafish": "danio rerio", "fruit fly": "drosophila melanogaster"}


def _org_words(name: str | None) -> list[str]:
    """Lower-case words of an organism name, cell lines and common names as their organism,
    without bracketed notes ('Homo sapiens (HEK293)'). An abbreviated genus keeps its dot."""
    p = re.sub(r"\([^)]*\)", " ", _plain(name).lower()).strip()
    for cl, org in CELL_LINES.items():
        if re.match(rf"^{re.escape(cl)}(?![a-z])", p):
            p = org
            break
    p = re.sub(r"\s+cells?$", "", p).strip()
    p = COMMON_NAMES.get(p, p)
    return re.findall(r"[a-z0-9][a-z0-9'-]*\.?", p)


def is_cell_line(name: str | None) -> bool:
    """Does a host name a cell line ('HEK293 cells', 'Expi293F cells', 'Homo sapiens (HEK293)',
    'Sf9 cells') rather than an organism? mpstruc writes '(expressed in HEK293 cells)' even for
    human proteins, so a cell line is kept as the host where the organism itself would not be."""
    p = _plain(name).lower()
    parts = [p] + re.findall(r"\(([^)]*)\)", p)
    return any(re.match(rf"^\s*{re.escape(cl)}(?![a-z])", x) for x in parts for cl in CELL_LINES)


def same_species(a: str | None, b: str | None) -> bool:
    """Do two organism names mean the same species? Strains, substrains and serovars aside
    ('Escherichia coli K-12' = 'E. coli BL21(DE3)' = 'E.coli'), a cell line counts as its
    organism ('HEK293 cells' = 'Homo sapiens'). Two species of one genus are not the same
    ('Escherichia coli' / 'Escherichia albertii'), nor two 'sp.' strains with different
    names ('Synechocystis sp. PCC 6803' / 'Synechococcus sp. PCC 7002')."""
    wa, wb = _org_words(a), _org_words(b)
    if not wa or not wb:
        return False
    if len(wa) < 2 or len(wb) < 2:
        return [w.rstrip(".") for w in wa] == [w.rstrip(".") for w in wb]
    ga, gb = wa[0], wb[0]
    ea, eb = wa[1].rstrip("."), wb[1].rstrip(".")

    def genus_same(x: str, y: str) -> bool:
        x0, y0 = x.rstrip("."), y.rstrip(".")
        if x0 == y0:
            return True
        short, long_, raw = (x0, y0, x) if len(x0) < len(y0) else (y0, x0, y)
        # 'E.' or 'E' for 'Escherichia'; 'Sacch.' for 'Saccharomyces'.
        return (len(short) == 1 or raw.endswith(".")) and long_.startswith(short)

    if not genus_same(ga, gb):
        return False
    if ea in ("sp", "spp") or eb in ("sp", "spp"):
        # 'Nostoc sp. PCC 7120': the strain names the organism.
        return [w.rstrip(".") for w in wa[1:]] == [w.rstrip(".") for w in wb[1:]]
    return ea == eb


def binomial(name: str | None) -> str | None:
    """The species without strain, substrain or serovar: 'Escherichia coli K-12' ->
    'Escherichia coli', 'Mycobacteroides abscessus subsp. abscessus' -> 'Mycobacteroides
    abscessus'. Names with 'sp.' ('Nostoc sp. PCC 7120'), viruses and names that do not
    start with a genus and a lower-case epithet are returned unchanged."""
    if not name:
        return name
    w = name.split()
    if len(w) <= 2 or VIRAL.search(name):
        return name
    if not (re.fullmatch(r"[A-Z][a-z]+", w[0]) and re.fullmatch(r"[a-z][a-z-]+", w[1])) or w[1] in ("sp", "sp."):
        return name
    return f"{w[0]} {w[1]}"


def _valid_form(form: str, host: str) -> bool:
    """Is `form` a way of writing the host `host` (RCSB's name): the binomial itself,
    its abbreviation ('E. coli') or a cell line of that organism ('HEK293 cells')?"""
    f = _plain(form)
    b = binomial(_plain(host)) or ""
    if not f or not b:
        return False
    if f.lower() == b.lower():
        return True
    w = b.split()
    if len(w) == 2 and f == f"{w[0][0]}. {w[1]}":
        return True
    fl = f.lower()
    return any(re.match(rf"^{re.escape(cl)}(?![a-z])", fl) for cl in CELL_LINES) and \
        organism_key(f) == organism_key(b) and len(f) <= 30


@functools.lru_cache(maxsize=1)
def load() -> dict:
    try:
        return json.loads(RULES_PATH.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def host_written(host: str | None, rules: dict | None = None) -> str | None:
    """The expression host as curators write it ('Homo sapiens' -> 'HEK293 cells',
    'Escherichia coli BL21(DE3)' -> 'E. coli'); without a learned form, the binomial."""
    if not host:
        return host
    # A host that names no species (an expression vector, 'Mammalia'): the organism curators
    # take it for, learned in field_rules.json ('Mammalian expression vector ...' -> Homo sapiens).
    from .field_rules import host_organism
    host = host_organism(host) or host
    if host.strip() == "Spodoptera":
        # Genus only in the PDB: Sf9/Sf21 cells (mpstruc names frugiperda in 6 of 7 such entries).
        host = "Spodoptera frugiperda"
    rules = load() if rules is None else rules
    rec = (rules.get("host") or {}).get(organism_key(host))
    if rec:
        for source, need in (("checklist", MIN_ROWS), ("official", MIN_OFFICIAL)):
            forms = [(n, f) for f, n in (rec.get(source) or {}).items() if _valid_form(f, host)]
            if forms and sum(n for n, _ in forms) >= need:
                return max(forms, key=lambda x: (x[0], x[1]))[1]
    return binomial(host)


def species_written(species: str | None) -> str | None:
    return binomial(species)


def is_apo_title(title: str | None) -> bool:
    return bool(APO_TITLE.search(title or ""))


def lead_rank(title: str | None) -> int:
    """0 for an apo / ligand-free structure, 2 for one whose title names a bound ligand,
    partner or mutation, 1 otherwise: a study is listed under its lowest rank first."""
    if is_apo_title(title):
        return 0
    return 2 if LIGAND_OR_MUTANT_TITLE.search(title or "") else 1


# ---------------------------------------------------------------- learning

def _official_entries():
    """Official entries, without the guard sample of listing_eval (guard_sample.json) and their
    related structures: the guard scores drafts on those, so the rules must not learn from them."""
    from .listing_eval import guard_pdbs
    from .model import load as load_db
    from .report import source_xml
    db = load_db(source_xml())
    guard = guard_pdbs(db)
    for g in db.groups:
        for sg in g.subgroups:
            for p in sg.parents:
                for e in [p] + list(p.daughters):
                    if e.pdbCode.upper() in guard:
                        continue
                    yield e


def build(write: bool = True) -> dict:
    """Count the conventions on official entries and on the checklist's TRAIN rows."""
    from . import rcsb
    host: dict[str, dict[str, Counter]] = defaultdict(lambda: {"official": Counter(), "checklist": Counter()})
    ents = [e for e in _official_entries() if (e.bibliography and (e.bibliography.year or "") >= SINCE_YEAR)]
    from .listing_eval import frozen
    n_guard = len((frozen() or {}).get("pdbs") or [])
    for e in ents:
        if e.expressedInSpecies:
            f = _plain(e.expressedInSpecies)
            if f and len(f) <= 40 and not f.lower().startswith("expressed"):
                host[organism_key(f)]["official"][f] += 1
    # species: what curators do with a strain in the PDB's source organism
    species = Counter()
    E = rcsb.entry_entities(sorted({e.pdbCode.upper() for e in ents}))
    for e in ents:
        d = E.get(e.pdbCode.upper())
        orgs = [o.get("ncbi_scientific_name") for pe in (d or {}).get("polymer_entities") or []
                for o in pe.get("rcsb_entity_source_organism") or [] if o.get("ncbi_scientific_name")]
        if not orgs or not e.species:
            continue
        sp, off = orgs[0], _plain(e.species)
        b = binomial(sp)
        if b == sp:
            continue
        species["binomial" if off == b else "as PDB" if off == _plain(sp) else "other"] += 1
    # lead: the official entry a study's related structures hang under
    lead = Counter()
    groups = [[e.pdbCode.upper()] + [r.pdb.upper() for r in e.related] for e in ents
              if e.related and (e.bibliography.year or "") >= "2023"]
    summ = rcsb.entry_summaries(sorted({p for g in groups for p in g}))
    title = lambda p: ((summ.get(p) or {}).get("struct") or {}).get("title") or ""
    for g in groups:
        if any(not summ.get(p) for p in g):
            continue
        apo = [p for p in g if is_apo_title(title(p))]
        lead["studies"] += 1
        lead["lead is lowest ID"] += g[0] == min(g)
        if apo:
            lead["studies with an apo title"] += 1
            lead["... lead is an apo structure"] += g[0] in apo
            lead["... lead is the lowest ID"] += g[0] == min(g)
    # checklist (TRAIN split only; private, so only counts of short generic forms are kept)
    rows_used = 0
    try:
        from . import template
        rows = template.load_rows()
        split = template.load_split(rows)
        for r in template.reviewed_rows(rows):
            if not r.get("clean") or split.get(r["index"]) != "train":
                continue
            rows_used += 1
            h = (r.get("entry") or {}).get("host")
            if h and len(_plain(h)) <= 30:
                host[organism_key(h)]["checklist"][_plain(h)] += 1
    except Exception as err:  # no checklist here (CI, a fresh clone): official counts only
        print(f"template_rules: checklist not read ({err})", file=sys.stderr)
    table = {}
    for k, v in sorted(host.items()):
        off = {f: n for f, n in v["official"].most_common() if n >= 2}
        chk = {f: n for f, n in v["checklist"].most_common() if n >= 2}  # forms seen once are not kept
        if sum(off.values()) >= MIN_OFFICIAL or sum(chk.values()) >= MIN_ROWS:
            table[k] = {"official": off, "checklist": chk}
    out = {
        "about": "Learned by `python -m mpstruc.template_rules build` (see mpstruc/template_rules.py). "
                 "Counts only: official mpstruc entries of papers from %s on (the %d entries of listing_eval's "
                 "guard sample left out), and the checklist's TRAIN rows (%d rows)." % (SINCE_YEAR, n_guard, rows_used),
        "host": table,
        "species": {"rule": "source organism without strain/subspecies/serovar; 'sp.' names and viruses as the PDB "
                            "writes them", "official": dict(species)},
        "lead": {"rule": "a study's lead is its apo / ligand-free structure when it has one, else the first deposited",
                 "official 2023+": dict(lead)},
    }
    if write:
        RULES_PATH.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        load.cache_clear()
    return out


def main(argv: list[str] | None = None) -> None:
    ap = argparse.ArgumentParser(prog="python -m mpstruc.template_rules")
    ap.add_argument("cmd", choices=("build", "show"))
    args = ap.parse_args(argv)
    if args.cmd == "build":
        out = build()
        print(f"wrote {RULES_PATH.relative_to(ROOT)}: {len(out['host'])} host organisms; species {out['species']}; "
              f"lead {out['lead']}")
    else:
        print(json.dumps(load(), indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main(sys.argv[1:])
