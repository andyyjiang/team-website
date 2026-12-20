"""Draft mpstruc entries for new PDB structures.

Builds the fields of an mpstruc <protein>/<memberProtein> record (name,
species, taxonomic domain, expression host, resolution, description and
bibliography) from the PDB, written the way mpstruc curators write them.
The conventions below were measured on mpstruc's own text (2024-2026
entries of the 2 and 15 Oct 2026 snapshots):

* The NAME carries the structure's condition: "<protein>, apo form",
  "<protein> - G<sub>s</sub> complex with bound X", "<protein> in complex
  with Y". For a daughter, <protein> is the name mpstruc already uses for
  that protein (its parent's family), not the PDB's entity name.
* The DESCRIPTION's first line is only the method ("cryo-EM structure");
  each related structure follows on its own line as
  "<what differs>, 3.10 &Aring;: 9ABC" (two decimals in 99% of lines).
* A related line names only what DIFFERS within the study: a ligand, partner,
  mutation, pH, state or map that every structure of the group shares is
  left out. Facets are written in the order curators use: mutation,
  complex, bound ligand, environment, pH, temperature, state, class/map.
  Two structures of a study never get the same line when their PDB titles
  differ: the title words that set them apart are added.
* Which bound ligands are named is learned from mpstruc (ligands.py, ligand_usage.json):
  per chemical component and per ligand class, how often curators named it when the
  PDB title mentions it, may mean it, or does not. `ligandNotes` in the draft says, for
  every ligand of the PDB entry, whether it is named and why (plain text, HTML-escaped
  like the other fields: show it as HTML or unescape it, never escape it again).
* Names and descriptions get mpstruc's <sub>/<sup> markup (markup.py).
  Bibliography titles stay as the journal printed them: none of the 803
  titles curated for 2024-2026 papers carries markup.

Credit: parts of this come from PR #4 (branch mpstruc-listing-language, a
collaborator's session), each kept only because it improved the measured
match with curators' text: cutting a protein name at 'in a ...' / 'in DMPC
...' and keeping entities whole (its stem()); a ligand with only a systematic
name taking the name the PDB title gives it; reusing the name of mpstruc
entries with exactly the same proteins when the family gives none (its
known_names, in automation.add_listings). The three gaps its description
listed are fixed here too: the most common spelling of a family name wins,
BRIL / soluble cytochrome b562 and anti-BRIL or anti-Fab antibodies are never
partners, and detergents such as CHAPSO are never ligands. Its 40-residue
peptide cut-off was tried and not kept (100 matches curators better).
"""
from __future__ import annotations

import copy
import functools
import html
import json
import re
import time
from collections import Counter

from . import ligands as ligand_rules
from . import naming as naming_rules
from . import template_rules, uniprot
from .markup import format_text

DOMAINS = ("Eukaryota", "Bacteria", "Archaea", "Viruses")
# Ions written the way mpstruc writes them, and the words a PDB title uses for them.
IONS = {"CA": "Ca<sup>2+</sup>", "MG": "Mg<sup>2+</sup>", "ZN": "Zn<sup>2+</sup>", "MN": "Mn<sup>2+</sup>",
        "NA": "Na<sup>+</sup>", "K": "K<sup>+</sup>", "CL": "Cl<sup>-</sup>", "CU": "Cu<sup>2+</sup>",
        "CU1": "Cu<sup>+</sup>", "FE": "Fe<sup>3+</sup>", "FE2": "Fe<sup>2+</sup>", "CD": "Cd<sup>2+</sup>",
        "LI": "Li<sup>+</sup>", "RB": "Rb<sup>+</sup>", "CS": "Cs<sup>+</sup>", "BA": "Ba<sup>2+</sup>",
        "SR": "Sr<sup>2+</sup>", "NI": "Ni<sup>2+</sup>", "CO": "Co<sup>2+</sup>", "TL": "Tl<sup>+</sup>",
        "GD": "Gd<sup>3+</sup>", "YB": "Yb<sup>3+</sup>", "HG": "Hg<sup>2+</sup>", "PT": "Pt<sup>2+</sup>"}
ION_WORDS = {"CA": r"calcium|ca2\+|ca\b", "MG": r"magnesium|mg2\+", "ZN": r"zinc|zn2\+", "MN": r"manganese|mn2\+",
             "NA": r"sodium|na\+", "K": r"potassium|k\+", "CL": r"chloride|cl-", "CU": r"copper|cu2\+",
             "CU1": r"copper|cu\+", "FE": r"iron|fe3\+", "FE2": r"iron|fe2\+", "CD": r"cadmium|cd2\+",
             "LI": r"lithium|li\+", "RB": r"rubidium|rb\+", "CS": r"caesium|cesium|cs\+", "BA": r"barium|ba2\+",
             "SR": r"strontium|sr2\+", "NI": r"nickel|ni2\+", "CO": r"cobalt|co2\+", "TL": r"thallium|tl\+",
             "GD": r"gadolinium|gd3\+", "YB": r"ytterbium|yb3\+", "HG": r"mercury|hg2\+", "PT": r"platinum|pt2\+"}
# 'Potassium channel', 'sodium-dependent transporter': an ion word naming the protein, not a bound ion.
ION_NOUN = (r"(?:(?:ions?\s+|\d[\w.]*\s+)?(?:channels?|transporters?|pumps?|ATPases?|exchangers?|symporters?|antiporters?|"
            r"co-?transporters?|uniporters?|carriers?|importers?|exporters?|transport\b|efflux|uptake|activated|"
            r"dependent|gated|selective|sensing|transporting|conducting|release|permeable|coupled|"
            r"sensitive|leak))")
# 'ATP synthase', 'IP3 receptor', 'glucose transporter', 'ATP-binding cassette', 'ATP/ADP carrier',
# 'Serotonin 1D (5-HT1D) receptor',
# 'fucoxanthin chlorophyll a/c-binding protein': a ligand's name inside a protein's name.
LIGAND_NOUN = (r"(?:(?:ions?\s+|\d[\w.]*[\s-]+)?(?:\([^)]*\)[\s-]*)?(?:synthases?|synthetases?|receptors?|channels?|transporters?|pumps?|"
               r"exchangers?|symporters?|antiporters?|co-?transporters?|uniporters?|carriers?|importers?|exporters?|"
               r"permeases?|translocators?|binding|gated|dependent|sensitive|sensing|sensors?|"
               r"(?!(?:ph|b|rele|c|incre|dise)ases?\b)[a-z]{3,}ases?)\b)")
NAME_IN_PROTEIN = (rf"(?i:(?:/[\w+-]+)?[\s-]*{LIGAND_NOUN}|"
                   rf"(?:[\s/-]+[\w/]+){{0,3}}?[\s-]*binding\s+(?:proteins?|cassette))")
# Ligands mpstruc writes by a short common name.
COMMON = {"ATP": "ATP", "ADP": "ADP", "AMP": "AMP", "ANP": "AMP-PNP", "ACP": "AMPPCP", "AGS": "ATP&gamma;S",
          "GTP": "GTP", "GDP": "GDP", "GSP": "GTP&gamma;S", "GNP": "GMPPNP", "BEF": "BeF<sub>3</sub><sup>-</sup>",
          "ALF": "AlF<sub>4</sub><sup>-</sup>", "MGF": "MgF<sub>3</sub><sup>-</sup>", "VO4": "vanadate",
          "SRO": "serotonin", "GLU": "glutamate", "GLY": "glycine", "HSM": "histamine", "ACH": "acetylcholine",
          "EPE": "HEPES", "CMP": "cAMP", "PCG": "cGMP", "I3P": "IP<sub>3</sub>", "PIO": "PIP<sub>2</sub>",
          "CLR": "cholesterol", "Y01": "CHS", "RET": "retinal", "HEM": "heme", "SAM": "SAM", "SAH": "SAH",
          "NAD": "NAD<sup>+</sup>", "NAI": "NADH", "FAD": "FAD", "FMN": "FMN", "UQ": "ubiquinone",
          "8PE": "phosphatidylethanolamine", "TTX": "tetrodotoxin", "COA": "CoA", "ACO": "acetyl-CoA",
          "SUC": "succinate", "CIT": "citrate", "GLC": "glucose", "ASP": "aspartate", "PO4": "phosphate"}
# Amino acids as bound ligands: mpstruc writes the three-letter code ('with bound Leu').
COMMON.update({a.upper(): a for a in "Ala Arg Asn Cys Gln His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val".split()})
# Which ligands are named at all (buffers, detergents, lipids, cofactors and most ions are not) is no
# longer a hand-written list: ligands.py learns it from mpstruc (ligand_usage.json).
# Other spellings of common ligands, so the title's own spelling is used ('AMPPNP' vs 'AMP-PNP').
COMMON_ALT = {"ANP": ["AMPPNP", "AMP-PNP", "AppNHp", "ANP"], "ACP": ["AMPPCP", "AMP-PCP", "AppCp"],
              "AGS": ["ATPgammaS", "ATP-gamma-S", "ATPγS"], "GSP": ["GTPgammaS", "GTPγS"],
              "GNP": ["GppNHp", "GMPPNP"], "BEF": ["BeFx", "BeF3", "BeF3-", "BeF"], "ALF": ["AlFx", "AlF4", "AlF4-", "AlF"],
              "MGF": ["MgFx", "MgF3", "MgF"], "MF4": ["MgFx", "MgF4", "MgF"], "AF3": ["AlF3", "AlFx", "AlF"],
              "SRO": ["5-HT", "serotonin"], "I3P": ["IP3", "InsP3"], "PIO": ["PIP2", "PI(4,5)P2"],
              "CMP": ["cAMP"], "PCG": ["cGMP"], "GLU": ["glutamate", "L-glutamate", "Glu"]}
# Short names that mean the ligand only as written ('Pi-bound' is phosphate; 'PI', 'pi-helix' are not).
# Components mpstruc names by a word even when the title gives the formula (titles with VO4:
# 'vanadate' 14, VO<sub>4</sub> 1, VO4 1). A data table, not a rule for every anion (PO4 stays).
COMMON_WORD = {"VO4": "vanadate"}
CASED_ALIAS = {"PO4": r"(?<![A-Za-z0-9])Pi(?![A-Za-z0-9(])"}
# Glued numbers and chain letters count too ('Nanobody35', 'Megabody25', 'Fab30L', 'mFab90': 129 of 2068
# antibody-like PDB entity names in the cache were missed without them); the left word boundary keeps
# 'NDUFAB1' and 'FABP4' out.
ANTIBODY = re.compile(r"\b(m?fabs?\d*[hl]?|nanobod(?:y|ies)\d*|nb\d*|scfv\d*|antibody|heavy chain|light chain|sybody\d*|"
                      r"darpin|megabod(?:y|ies)\d*|igg\d*|vhh|monobody|fv|fragment antigen|antigen[- ]binding|"
                      r"single[- ]chain variable|legobody|anti-?fab)\b", re.I)
STOP = set("a an and the of in on at to by for from with without into via as is under its their".split())


# ---------------------------------------------------------------- small helpers

def _authors(names: list[str] | None) -> str | None:
    """['Ahmed, S.', 'Lee, C.H.'] -> 'Ahmed S, & Lee CH' (mpstruc style)."""
    out = []
    for n in names or []:
        last, _, first = n.partition(",")
        initials = re.sub(r"[^A-Za-z]", "", first)
        out.append(f"{last.strip()} {initials}".strip())
    if not out:
        return None
    return out[0] if len(out) == 1 else ", ".join(out[:-1]) + ", & " + out[-1]


def _cap(s: str) -> str:
    return s[:1].upper() + s[1:] if s else s


def _esc(s: str) -> str:
    """Escape text but keep the <sub>/<sup> tags and entities this module writes itself.

    Only a properly closed pair ('Ca<sup>2+</sup>') becomes markup again; a stray
    or unclosed tag from PDB text is dropped, so it can never subscript the rest
    of a card or leave the XML download unbalanced."""
    s = html.escape(s, quote=False)
    s = re.sub(r"&amp;([A-Za-z]+);", r"&\1;", s)
    s = re.sub(r"&lt;(sub|sup)&gt;((?:[^&<]|&[A-Za-z]+;){1,20}?)&lt;/\1&gt;", r"<\1>\2</\1>", s)
    return re.sub(r"&lt;/?(?:sub|sup)&gt;", "", s)


def _mp(s: str) -> str:
    """Escaped text with mpstruc's sub/superscripts added."""
    return format_text(_esc(s)) or ""


def _join(items: list[str]) -> str:
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def _norm(s: str) -> str:
    """Lowercase, markup-free form for comparisons."""
    s = html.unescape(re.sub(r"<[^>]+>", "", s or ""))
    return re.sub(r"[^a-z0-9α-ω+]+", " ", s.lower()).strip()


FUSION_NAME = re.compile(r"^(green fluorescent protein|gfp|egfp|t4 lysozyme|endolysin|lysozyme|soluble cytochrome b562|"
                         r"bril|maltose(?:/maltodextrin)?[- ]binding.*|maltodextrin[- ]binding.*|thioredoxin.*|"
                         r"rubredoxin|glycogen synthase.*|mcherry|venus|fusion protein|(?:engineered )?.*luciferin.*|"
                         r".*luciferase.*|(?:large|small)? ?bit|nanobit|lgbit|smbit|hibit|nanoluc)$", re.I)


# Fusion tags and crystallisation chaperones (as automation.FUSION_UNIPROT).
FUSION_TAG_UNIPROT = {"P00720", "P0ABE7", "P0AEX9", "P42212", "P0AA25", "Q9ZEU2", "Q9V2J8", "P61626", "P63165",
                      "P0ACJ8", "P02185"}
# Of those, the ones that are never a real binding partner when they come as a chain of their
# own. Maltose-binding protein (P0AEX9) is the substrate-binding partner of the maltose
# transporter ('MalFGK<sub>2</sub>-MBP'), and thioredoxin (P0AA25) has partners of its own.
TAG_ONLY_UNIPROT = FUSION_TAG_UNIPROT - {"P0AEX9", "P0AA25"}
FUSION_TAG_GENES = {"gfp", "cybc", "male", "e", "trxa", "rubr", "lyz", "sumo1", "mb"}
# BRIL (soluble cytochrome b562) written into a fused protein's name: 'OaVMAT2-BRIL',
# 'Adenosine receptor A2a/Soluble cytochrome b562 chimera', 'NorA-BRIL(3A) fusion'.
BRIL_IN_NAME = re.compile(r"\s*(?:[-/,]|\band\b)?\s*(?:E\.? ?coli )?(?:soluble |apo)?cytochrome b562(?:RIL)?"
                          r"(?:\s+(?:complex|chimera|fusion(?: protein)?))?|(?<!anti)(?<!anti-)(?<!anti )-?\bBRIL\b(?:\(\w+\))?(?:\s+fusion)?", re.I)
# Antibodies that only hold the fusion tag or another antibody (anti-BRIL Fab BAG2, anti-Fab nanobody).
HELPER_ANTIBODY = re.compile(r"anti-?\s?bril|anti-?\s?fab|\bBAG2\b|SRP2070|scfv[-\s]?16|\bnb[-\s]?35\b|\bnanobody[-\s]?35\b|fab[-\s]?(?:cb6|16)\b",
                             re.I)


def _is_fusion_tag(e: dict) -> bool:
    """A chain that is only a fusion tag or chaperone (a separate BRIL chain),
    never a partner. Not maltose-binding protein or thioredoxin, which can be
    real partners, and not a chain that fuses a tag to something else
    ('Maltodextrin-binding protein,Autotransporter EspP chimera')."""
    desc, ups = _desc(e), _uniprots(e)
    if re.search(r"malto|thioredoxin", desc, re.I) or (ups and not ups <= TAG_ONLY_UNIPROT):
        return False
    parts = [re.sub(r"\s+(?:chimera|fusion(?: protein)?)$", "", x, flags=re.I).strip() for x in desc.split(",")]
    parts = [x for x in parts if x]
    return bool(parts) and all(FUSION_NAME.match(x) or BRIL_IN_NAME.fullmatch(x) for x in parts)


def _clean_name(desc: str) -> str:
    """PDB entity name -> mpstruc-like protein name: drop fusion partners
    ('X,Green fluorescent protein', 'X/Soluble cytochrome b562 chimera',
    'X-BRIL') and 'Isoform 1 of'."""
    if BRIL_IN_NAME.search(desc) and not FUSION_NAME.match(desc.strip()):
        bare = re.sub(r"^and\s+|\s+and$", "", BRIL_IN_NAME.sub("", desc).strip(" ,/-"), flags=re.I).strip(" ,/-")
        # Each '/'- or ','-separated part loses its own 'chimera' or 'fusion', and a part
        # repeated around the tag goes ('A2a/b562/A2a chimera,b562,A2a' -> 'A2a').
        safe = re.sub(r"(?<![A-Za-z0-9])\d+(?:,\d+)+(?=[-\s)'])", lambda m: m[0].replace(",", "\0"), bare)
        pieces, seen = re.split(r"(\s*[/,]\s*)", safe), set()
        bare = ""
        for i in range(0, len(pieces), 2):
            x = re.sub(r"^(?:chimera|fusion) protein of (?:human )?|\s+(?:chimera|fusion(?: protein)?)$", "",
                       pieces[i].strip(), flags=re.I).strip()
            if x and x.lower() not in seen:
                seen.add(x.lower())
                bare += (pieces[i - 1].strip() if bare else "") + x
        bare = bare.replace("\0", ",")
        if len(bare) >= 3:
            desc = bare
    rep = re.fullmatch(r"(.+?)(?:,\s*\1)+(,.*)?", desc)  # 'X 1,X 1,Fusion protein' -> 'X 1,Fusion protein'
    if rep:
        desc = rep[1] + (rep[2] or "")
    # Commas of a locant ('Inositol 1,4,5-trisphosphate', 'beta-(1,2)-glucan') do not separate parts.
    safe = re.sub(r"(?<![A-Za-z0-9])\d+(?:,\d+)+(?=[-\s)'])", lambda m: m[0].replace(",", "\0"), desc)
    parts = list(dict.fromkeys(p.strip().replace("\0", ",") for p in safe.split(",") if p.strip()))  # 'X,X,X' -> 'X'
    kept = [p for p in parts if not FUSION_NAME.match(p)] or parts
    name = ", ".join(kept)
    return re.sub(r"^isoform \w+ of ", "", name, flags=re.I)


def _method(methods: list[str]) -> str | None:
    m = " ".join(methods).upper()
    if "ELECTRON MICROSCOPY" in m:
        return "cryo-EM structure"
    if "NMR" in m:
        return "solid-state NMR structure" if "SOLID" in m else "NMR structure"
    if "ELECTRON CRYSTALLOGRAPHY" in m:
        return "electron crystallography structure"
    if "X-RAY" in m:
        return "x-ray structure"
    return None


def _res(det: dict | None) -> float | None:
    return (((det or {}).get("rcsb_entry_info") or {}).get("resolution_combined") or [None])[0]


def _title(det: dict | None) -> str:
    return ((det or {}).get("struct") or {}).get("title") or ""


def _protein_entities(det: dict) -> list[dict]:
    return [e for e in det.get("polymer_entities") or []
            if (e.get("entity_poly") or {}).get("rcsb_entity_polymer_type") == "Protein"]


def _uniprots(e: dict) -> set[str]:
    return set((e.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or [])


def _desc(e: dict) -> str:
    return ((e.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "").strip()


def _length(e: dict) -> int | None:
    return (e.get("entity_poly") or {}).get("rcsb_sample_sequence_length")


# ---------------------------------------------------------------- names the title gives

ROLE = re.compile(r"^(?:the |a |an )?(?:(?:partial|full|inverse|allosteric|positive|negative|biased|small[- ]molecule|"
                  r"peptide|endogenous|natural|selective|covalent|irreversible|novel)\s+)*"
                  r"(?:agonists?|antagonists?|inhibitors?|activators?|modulators?|blockers?|openers?|PAMs?|NAMs?|"
                  r"ago-PAMs?|substrates?|drugs?|ligands?|compounds?|molecules?)\s+", re.I)
TITLE_GENERIC = re.compile(
    r"^(?:proteins?|receptors?|(?:super|sub)?complex(?:es)?|nuclear|pores?|cores?|rings?|baskets?|bod(?:y|ies)|"
    r"basal|inner|outer|motors?|assembl(?:y|ies)|structures?|apo|lipids?|nanodiscs?|detergents?|ligands?|substrates?|"
    r"agonists?|antagonists?|inhibitors?|cryo-?em|cryoem|cryo-electron microscopy|x-ray|crystal|human|mouse|rat|"
    r"bovine|yeast|bacterial|full[- ]length|wild[- ]type|wt|mutant|state|form|conformation|the|its|it|an?|"
    r"g[- ]?proteins?|heterotrimer(?:ic)?(?: g[- ]?proteins?)?|g?gustducin|transducin|(?:mini-?)?g(?:s|i|o|q|t|olf|11|12|13)\d?|"
    r"(?:beta|β)-?arrestin-?\d?|arrestin|mini|nanobody\s*\d*|nb\d+|scfv\s*\d*|fab\s*\w*|antibody|calcium|sodium|"
    r"potassium|zinc|magnesium|chloride|ions?|water|membranes?|liposomes?|amphipols?|resolution|angstrom|"
    r"\d+(?:\.\d+)?\s*(?:a|å|angstrom)?|ph\s*[\d.]+)$", re.I)


PROTEINISH = re.compile(r"\b(?:receptors?|channels?|transporters?|proteins?|enzymes?|pumps?|complex|subunits?|"
                        r"domains?|[a-z]+ases?|TMD|LBD|NTD|ECD|CTD|ICD|state|structure)$|^(?:TMD|LBD|NTD|ECD|CTD)\b", re.I)


def title_names(title: str, aliases: set[str] = frozenset()) -> list[str]:
    """Ligand and partner names a PDB title gives, in title order:
    'mGlu2 bound to agonist LY354740 and PAM JNJ-46281222' -> ['LY354740', 'JNJ-46281222'],
    'Human Slo1-Charybdotoxin complex' -> ['Charybdotoxin'] (Slo1 being the protein itself)."""
    t = re.sub(r"\s+", " ", title or "")
    found: list[str] = []
    stop = (r"(?=\s+(?:in|at|under|obtained|from|determined|using|reveal\w*|via|bound|state|structure|with|"
            r"complex|complexes|"
            r"conformation|form|mode|site|pocket|reconstituted|solubili[sz]ed|embedded|captured|after|before|"
            r"during|without)\b|[,;()]|\s+-\s+|$)")
    for m in re.finditer(r"\b(?:bound (?:to|with)|in complex with|complexed with|complex with|with|activated by|"
                         r"inhibited by|occupied by|and|complex structure of|in (?:the )?presence of)\s+(.+?)" + stop,
                         t, re.I):
        for item in re.split(r"\s+and\s+|\s*/\s*|,\s*|\s+&\s+", m[1]):
            found.append(item)
    for m in re.finditer(r"([\w.+]+(?:-[\w.+]+)+)(?=\s+(?:protein\s+)?complex\b)", t):
        found.append(m[1])
    # 'Cryo-EM structure of GGCX-proP2': the same hyphen chain with 'complex' left out, taken
    # only when the protein itself is one of its members.
    m = re.search(r"\bstructure of ([\w.+]+(?:-[\w.+]+)+)\s*$", t, re.I)
    if m and any(_is_alias(x, aliases) for x in _chain(m[1])):
        found.append(m[1])
    for m in re.finditer(r"(?<![\w(,+-])((?:\d+,)*(?:[\w.+-]*\([\w,']+\))?[\w.+-]+)-(?:bound|occupied|loaded)\b", t):
        found.append(m[1])   # 'LSD-bound', 'PI(3,5)P2-bound', '2,4-DB-CoA-bound'
    # 'AR234958 bound Mas1 receptor', 'structure of ThT bound type1 amyloid' (not 'GPR3 bound to X')
    # (not 'GPR3 bound to X', nor 'LolDF bound abaucin': there the protein comes first)
    for m in re.finditer(r"(?<![\w-])([A-Za-z0-9][\w.+-]*)\s+(?:bound|occupied)\b(?!\s+(?:to|with|by|in|at|and|or)\b|\s*[-,;:)]|\s*$)"
                         r"(?=\s+([^,;()]+))", t):
        after = m[2].split()
        if m.start() == 0 or ((re.search(r"[A-Z0-9]", m[1][1:]) or re.search(r"\d", m[1])) and
                              (len(after) >= 2 or re.search(r"[A-Z0-9]", m[2]) or PROTEINISH.search(m[2]))):
            found.append(m[1])
    # 'Slo1-paxilline', 'MCT2-embigin-AR-C155858': a hyphen chain that includes the
    # protein itself or its G protein lists the other members.
    split: list[str] = []
    for item in found:
        parts = _chain(item)
        if len(parts) > 1 and any(_is_alias(p, aliases) or TITLE_GENERIC.match(p) for p in parts):
            split += parts
        else:
            split.append(item)
    out: list[str] = []
    for item in split:
        item = ROLE.sub("", re.sub(r"^(?:(?:the|a|an|human|mouse|rat|bovine|bound)\s+)+", "", item.strip(" ."),
                                   flags=re.I)).strip(" .")
        if not item or len(item) < 2 or len(item.split()) > 4 or len(item) > 40 or TITLE_GENERIC.match(item):
            continue
        if MUTATION.fullmatch(item) or re.fullmatch(r"\d+|[a-z]+", item) and item.lower() in STOP:
            continue
        if _is_alias(item, aliases) or item in out or PROTEINISH.search(item):
            continue
        out.append(item)
    return out


def _chain(item: str) -> list[str]:
    """'MCT2-embigin-AR-C155858' -> ['MCT2', 'embigin', 'AR-C155858'] (a 1-2 capital
    prefix such as 'AR-' or 'L-' belongs to the next piece, as does a bare number)."""
    parts: list[str] = []
    for piece in item.split("-"):
        if parts and (re.fullmatch(r"[A-Z]{1,2}|\d+", parts[-1]) or re.fullmatch(r"\d+", piece)):
            parts[-1] += "-" + piece
        else:
            parts.append(piece)
    return [p for p in parts if p]


def _is_alias(item: str, aliases: set[str]) -> bool:
    """Is `item` just another name of the structure's own protein ('Slo1' for
    the gene SLO, 'NET' for '... transporter (NET)')? A word that merely starts
    the protein's name ('C5a' in 'C5a receptor') is not."""
    k = _norm(item).replace(" ", "")
    if not k:
        return True
    for a in aliases:
        if re.match(rf"{re.escape(_norm(item))} (?:type \d+ )?receptor", _norm(a)):
            continue  # 'neurotensin' is the ligand of 'Neurotensin receptor', not the receptor
        a = _norm(a).replace(" ", "")
        if len(a) < 2:
            continue
        if k == a or k.rstrip("r") == a or (len(a) >= 3 and k.startswith(a) and len(k) - len(a) <= 2) \
                or (len(k) >= 4 and a.startswith(k.rstrip("r"))):
            return True
    return False


# ---------------------------------------------------------------- partners

def _g_label(descs: list[str]) -> str:
    """The G protein of a complex as mpstruc writes it ('G<sub>s</sub>', 'miniG<sub>q</sub>')."""
    alpha = [d for d in descs if not re.search(r"beta|gamma", d, re.I)]
    if not alpha:
        return "G protein"
    for d in alpha:
        m = re.search(r"mini[-\s]?G\(?(s|q|i|o|12|13)\)?(?![a-z])", d, re.I)
        if m:
            return f"miniG<sub>{m[1].lower()}</sub>"
    for d in alpha:
        m = (re.search(r"G\((s|i|o|q|t|olf|z|11|12|13)\)", d, re.I)
             or re.search(r"\bG[-\s]?alpha[-\s]?(s|i|o|q|t|olf|z|11|12|13)", d, re.I)
             or re.search(r"\balpha\s*\((s|i|o|q|t|olf|z|11|12|13)\)", d, re.I)  # 'G subunit alpha (q)'
             or re.search(r"\bGNA(S|I|O|Q|T)", d)
             or re.search(r"subunit alpha-(1[1-6])\b", d)
             or re.search(r"(?<![A-Za-z0-9])G(s|i|o|q|t|olf)\d?(?![A-Za-z0-9])", d, re.I))
        if m:
            return f"G<sub>{m[1].lower()}</sub>"
    return "G protein"


def _title_g(title: str) -> str | None:
    """A G protein or arrestin partner the title names but the model may lack."""
    m = re.search(r"(?:beta|β)[- ]?arrestin[- ]?(\d)", title, re.I)
    if m:
        return f"β-arrestin {m[1]}"
    if re.search(r"\barrestin\b", title, re.I):
        return "arrestin"
    if re.search(r"gustducin", title, re.I):  # mpstruc: 'G<sub>g</sub> complex'
        return "G<sub>g</sub>"
    if re.search(r"transducin", title, re.I):
        return "G<sub>t</sub>"
    m = re.search(r"mini[-\s]?G(s/q|s/i|s|q|i|o|12|13)(?![a-z])", title, re.I)
    if m:
        return f"miniG<sub>{m[1].lower()}</sub>"
    m = re.search(r"(?<![A-Za-z0-9])G(s|i|o|q|t|olf|z)(\d?)(?![A-Za-z0-9])", title)
    if m and re.search(r"complex|coupled|bound|protein|-G", title, re.I):
        return f"G<sub>{m[1].lower()}{m[2]}</sub>"
    if re.search(r"\bG[- ]?proteins?\b(?![- ]coupled)|heterotrimeric G", title, re.I):
        return "G protein"
    return None


def _partner_label(desc: str) -> str:
    d = _clean_name(desc)
    d = re.sub(r",? (?:mitochondrial|chloroplastic|isoform \w+)$", "", d, flags=re.I)
    if re.fullmatch(r"Calmodulin(?:-\d)?", d, re.I):
        return "calmodulin"
    # 'Embigin' -> 'embigin', but keep acronyms and gene-style names ('TARP', 'Kv1.2').
    if re.fullmatch(r"[A-Z][a-z]{3,}(?: [a-z][a-z-]*)*", d):
        return d[0].lower() + d[1:]
    return d


def _is_antibody(desc: str) -> bool:
    return bool(ANTIBODY.search(desc))


def _genes(e: dict) -> list[str]:
    return [g["value"] for o in e.get("rcsb_entity_source_organism") or [] for g in o.get("rcsb_gene_name") or []
            if g.get("value")]


GENERIC_WORD = re.compile(r"^(?:protein|proteins|subunit|chain|domain|family|member|receptor|channel|toxin|complement|"
                          r"alpha|beta|gamma|delta|component|containing|binding|type|like|putative|"
                          r"uncharacteri[sz]ed|precursor|fragment|peptide|isoform|human|potassium|sodium|calcium|"
                          r"complex|complexes|supercomplex|subcomplex|nuclear|pore|core|ring|basket|body|basal|inner|"
                          r"outer|engineered|terminal|n-terminal|c-terminal|structure|structural|regulatory|"
                          r"catalytic|accessory|associated|factor|unit|large|small|light|heavy|mitochondrial|"
                          r"chloroplastic|transporter|system|assembly|motor|state|form|bound|with)$", re.I)


def _said(e: dict, title: str, own: str = "") -> str | None:
    """How the title names a partner chain (its gene symbol or a distinctive
    word of its name that is not also a word of the protein's own name)."""
    own_words = set(_norm(own.replace("|", " ")).split())
    words = [w for w in re.findall(r"[A-Za-z0-9][\w-]*", _desc(e))
             if len(w) >= 3 and w.lower() not in STOP and not GENERIC_WORD.match(w) and _norm(w) not in own_words]
    # Distinctive tokens first ('CX3CL1', 'Nup155'), then plain words ('fractalkine').
    words.sort(key=lambda w: not re.search(r"\d|.[A-Z]", w))
    return _in_title(_genes(e) + words, title)


def partners(det: dict, core: set[str], title: str | None = None, own: str = "") -> dict:
    """Non-core protein chains: the G protein or arrestin, other partners,
    antibodies and peptide ligands (chains of 100 residues or fewer, which
    mpstruc writes as 'with bound X'). Each partner is (label, named in title)."""
    title = _title(det) if title is None else title
    out = {"g": None, "g_from": None, "partners": [], "antibodies": [], "peptides": []}
    g_descs = []
    for e in _protein_entities(det):
        ups, desc = _uniprots(e), _desc(e)
        if not desc or (ups & core) or _is_fusion_tag(e):
            continue  # (a separate BRIL chain is a tag, not a partner: a known gap of PR #4)
        if re.search(r"guanine nucleotide-binding protein|\bG(?:[soqitz]|olf|1[1-6])?[-\s]?proteins?\b(?![-\s]coupled)|\bG[-\s]?alpha|"
                     r"mini[-\s]?G[soqi]\b|\bG\(?[soqi]\)? (?:alpha|subunit)|\bGNA[ISOQT]|gustducin|transducin",
                     desc, re.I):
            g_descs.append(desc)
            continue
        m = re.match(r"(?:beta|β)[- ]arrestin[- ]?(\d)", _clean_name(desc), re.I)
        if m:
            out["g"] = f"β-arrestin {m[1]}"
            continue
        if _is_antibody(desc):
            m = re.search(r"\b(?:Nb|Sb|Fab|scFv|Mb)[-\s]?\w*\d\w*", desc, re.I)
            said = m and _in_title([m[0], m[0].replace(" ", "")], title)
            clone = re.search(r"([A-Za-z0-9][\w.-]*\d[\w.-]*)\s+(?:Fab|Nb|nanobody|scFv|IgG)\b", desc, re.I)
            if not said and clone:
                said = _in_title([clone[0]], title)  # 'MAB-18B Fab light chain' -> 'MAB-18B Fab'
            if HELPER_ANTIBODY.search(desc):
                # The standard G-protein helpers (Nb35, scFv16) and the anti-BRIL Fab or
                # anti-Fab nanobody say nothing about the structure (PR #4).
                said = None
            if (said or desc) not in (x for x, _ in out["antibodies"]):  # heavy and light chain: one Fab
                out["antibodies"].append((said or desc, bool(said)))
            continue
        if re.match(r"mix of\b", desc, re.I):
            continue  # 'Mix of ... gamma subunits': a database description, never a line (lesson 4.4)
        tarp = re.match(r"voltage-dependent calcium channel gamma-([2-8]) subunit", desc, re.I)
        if tarp:  # mpstruc: 'TARP-γ2'
            said, lab = _in_title(["TARP"], title), f"TARP-γ{tarp[1]}"
        elif SEQUENCE.fullmatch(desc.upper()):
            said, lab = None, "peptide"  # 'LYS-LYS-PRO-TYR-...': a bare sequence, never shown as such
        elif _same_complex(desc, own):
            continue  # 'ABC transporter ATP-binding protein' of an ABC transporter: part of the protein itself
        else:
            said = _said(e, title, own)
            lab = _lower_name(said) if said else _partner_label(desc)
            genes = _genes(e)
            if not said and len(lab.split()) >= 4 and genes and re.fullmatch(r"[A-Z][A-Z0-9-]{2,9}", genes[0]):
                lab = genes[0]  # 'Potassium voltage-gated channel subfamily KQT member 3' -> 'KCNQ3'
            elif not said and len(lab.split()) >= 5:
                # 'N-terminal fragment of the engineered fractalkine CX3CL1.44' -> 'CX3CL1.44'
                tok = next((w for w in re.findall(r"[A-Za-z0-9][\w.-]*[A-Za-z0-9]", desc)
                            if len(w) >= 3 and re.search(r"\d|.[A-Z]", w) and not GENERIC_WORD.match(w)
                            and not re.fullmatch(r"[\d.]+|[NC]-terminal|k?Da", w, re.I)), None)
                lab = tok or lab
            if _norm(lab) in {_norm(a) for a in own.split("|")} or _norm(desc) in {_norm(a) for a in own.split("|")}:
                continue  # another copy of the protein itself
        kind = "peptides" if (_length(e) or 999) <= 100 else "partners"
        if lab not in (x for x, _ in out[kind]):
            out[kind].append((lab, bool(said)))
    tg = _title_g(title)
    if g_descs and not out["g"]:
        # The title's own subtype ('Gi3', 'miniGs/q') when it gives one.
        use_title = bool(tg and tg != "G protein" and "arrestin" not in tg)
        out["g"], out["g_from"] = (tg, "title") if use_title else (_g_label(g_descs), "chains")
    if not out["g"]:
        out["g"], out["g_from"] = tg, "title"
    return out


# A peptide named only by its residues ('LYS-LYS-PRO-TYR-ILE-LEU', 'ASP-LE1-PHE-...').
SEQUENCE = re.compile(r"(?:[A-Z0-9]{3}[- ]){3,}[A-Z0-9]{3}")
SUBUNIT_WORDS = re.compile(r"\b(?:atp|atpase|nucleotide|transmembrane|permease|protein|proteins|subunit|subunits|component|domain|"
                           r"periplasmic|substrate-binding|binding|chain|small|large|alpha|beta|gamma|delta|"
                           r"[a-z]|\d+)\b")


def _same_complex(desc: str, own: str) -> bool:
    """Is a partner chain another subunit of the protein itself? True when, without
    subunit words, its name ('ABC transporter') is part of one of the protein's
    own names ('... export ABC transporter permease subunit PmtD')."""
    head = re.sub(r"\s+", " ", SUBUNIT_WORDS.sub(" ", _norm(desc))).strip()
    if len(head.split()) < 2:
        return False
    for a in own.split("|"):
        a = re.sub(r"\s+", " ", SUBUNIT_WORDS.sub(" ", _norm(a))).strip()
        if a and f" {head} " in f" {a} ":
            return True
    return False


# ---------------------------------------------------------------- ligands

def name_pattern(word: str) -> str:
    """A regular expression for a ligand's name as a whole word. A three-capital
    abbreviation ('ATP', 'ADP', 'GDP') also counts in 'MgATP', 'ATPs' and 'ADPVi'."""
    w = re.escape(word)
    if re.fullmatch(r"[A-Z]{3}", word):
        return (rf"(?:(?<![A-Za-z0-9])|(?<=(?<![A-Za-z0-9])Mg)){w}"
                rf"(?:(?![A-Za-z0-9])|(?=s(?![A-Za-z0-9]))|(?=(?:Vi|VO4|AlF[\dx]?|BeF[\dx]?)(?![A-Za-z0-9])))")
    return rf"(?<![A-Za-z0-9]){w}(?![A-Za-z0-9])"


def _in_title(words: list[str], title: str, ligand: bool = False) -> str | None:
    """The first of `words` the title uses, spelled as the title spells it. For a
    ligand's names (`ligand`), not where the word is part of a protein's name
    ('ATP synthase', 'IP3 receptor', 'glutamate transporter')."""
    after = re.compile(NAME_IN_PROTEIN) if ligand else None
    for w in words:
        w = (w or "").strip()
        if len(w) < 2:
            continue
        pattern = name_pattern(w) if ligand else rf"(?<![A-Za-z0-9]){re.escape(w)}(?![A-Za-z0-9])"
        for m in re.finditer(pattern, title, re.I):
            if not (after and after.match(title, m.end())):
                return m.group(0)
    return None


def _readable(name: str) -> bool:
    return 0 < len(name) <= 30 and not re.search(r"\d,\d|\(\d|\[|\{|~|\d[A-Z]?-[a-z]{2,}.*\d|_\d|\d{6,}|\*", name)


def _ligand_names(n: dict) -> tuple[str, str, list[str], str, list[str]]:
    """(chem id, chemical name, the PDB's own synonyms, the entry's description,
    DrugBank synonyms) of a non-polymer entity."""
    comp = ((n.get("nonpolymer_comp") or {}).get("chem_comp") or {})
    cid, name = comp.get("id") or "", comp.get("name") or ""
    syns = (n.get("nonpolymer_comp") or {}).get("rcsb_chem_comp_synonyms") or []
    syn = [s.get("name") or "" for s in syns if (s.get("provenance_source") or "") in ("PDB Reference Data", "Author")]
    drug = [s.get("name") or "" for s in syns if (s.get("provenance_source") or "") == "DrugBank"]
    pdesc = ((n.get("rcsb_nonpolymer_entity") or {}).get("pdbx_description") or "")
    return cid, name, syn, pdesc, drug


def ion_in_text(cid: str, text: str) -> re.Match | None:
    """Where a text speaks of the bound ion ('Ca2+-bound', 'with zinc'), not of a
    protein named after it ('calcium channel', 'Na+/H+ antiporter')."""
    return re.search(rf"(?<![A-Za-z])(?:{ION_WORDS[cid]})(?![\w+/-]*\s*(?:-\s*)?{ION_NOUN})", text, re.I)


def ligand_said(n: dict, title: str) -> str | None:
    """How a title names a non-polymer entity, spelled as the title spells it
    ('AMPPNP' for ANP); for an ion, its chemical ID when the title speaks of
    the bound ion ('calcium-bound', not 'calcium channel'). None if it does not;
    a name inside a protein's name ('ATP synthase') is not the ligand."""
    cid, name, syn, pdesc, drug = _ligand_names(n)
    if cid in IONS:
        return cid if ion_in_text(cid, title) else None
    named = [w for w in [*COMMON_ALT.get(cid, []), COMMON.get(cid), pdesc, name, *syn, *drug] if w]
    if cid in CASED_ALIAS and re.search(CASED_ALIAS[cid], title):
        return re.search(CASED_ALIAS[cid], title)[0]
    names = [v for w in named for v in _variants(re.sub(r"<[^>]+>|&\w+;", "", w)) if _readable(v)]
    return _in_title(names + ([cid] if len(cid) >= 3 and not cid.isdigit() else []), title, ligand=True) or \
        _near_in_title(names, title)


def _edits(a: str, b: str, most: int = 2) -> int:
    """Levenshtein distance, cut off above `most`."""
    if abs(len(a) - len(b)) > most:
        return most + 1
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, cb in enumerate(b, 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb))
        if min(cur) > most:
            return most + 1
        prev = cur
    return prev[-1]


def _near_in_title(names: list[str], title: str) -> str | None:
    """The title's own spelling of a ligand it names slightly differently from the PDB
    (lesson 4.2: mpstruc follows the title 21 times vs the PDB name 2 when they are within
    two edits, title typos included): a run of title words of 7+ letters within 2 edits of
    a chemical name ('Pseudoindoxil' for 'pseudoindoxyl'), or a code without its short
    suffix ('YK01' for 'YK01-b')."""
    words = re.findall(r"[A-Za-z0-9][\w-]*", title or "")
    for w in names:
        w = w.strip()
        base = re.sub(r"-[A-Za-z0-9]{1,2}$", "", w)
        if base != w and re.search(r"\d", base) and len(base) >= 3:
            m = re.search(rf"(?<![A-Za-z0-9-]){re.escape(base)}(?![A-Za-z0-9-])", title or "")
            if m:
                return m[0]
        n = len(w.split())
        if len(w) < 7 or n > 3:
            continue
        for i in range(len(words) - n + 1):
            cand = " ".join(words[i:i + n])
            if len(cand) >= 7 and cand.lower() not in (w.lower(), w.lower() + "s", w.lower() + "es") and \
                    _edits(cand.lower(), w.lower()) <= 2 and \
                    cand[:1].lower() == w[:1].lower():
                return cand
    return None


# Detergents and membrane mimetics a title names as the setting ('in LMNG'), not as a compound.
SETTING = re.compile(r"^(?:LMNG|DDM|GDN|DM|UDM|OG|LDAO|CHAPSO?|SMA|MSP\w*|digitonin|detergents?|nanodiscs?|amphipols?|"
                     r"liposomes?|peptidiscs?|saposin|micelles?|bicelles?|LCP|salipro)$", re.I)
# Classes a compound named by the title may stand for when no ligand's own names explain it.
_SMALL_MOLECULES = ("drug", "nucleotide", "amino acid")
_OTHER_MOLECULES = ("lipid", "cofactor", "sugar")


def names_protein(name: str, det: dict) -> bool:
    """Is a name from a title one of the entry's protein chains ('calmodulin',
    'TARP gamma-2') rather than a compound? One word must start a chain's
    name: 'betaine' in '... betaine transporter' is still the compound."""
    k = _norm(name)
    for e in det.get("polymer_entities") or []:
        d = _norm(_desc(e)) if isinstance(e.get("rcsb_polymer_entity"), dict) else ""
        if k and d and (d == k or d.startswith(k + " ") or (" " in k and k in d)):
            return True
    return False


# What a title calls an ion ('Na+-bound', 'Pi', 'proton'): never a compound to look for among the ligands.
ION_NAME = re.compile(r"(?:[A-Z][a-z]?\d?[+-]{1,2}|[A-Z][a-z]?\(I+\)|P?Pi|protons?|" + "|".join(
    w for v in ION_WORDS.values() for w in v.split("|") if w.isalpha()) + r")(?:\s+ions?)?", re.I)
# Family words (ligands.FAMILY_WORDS) a title may use anywhere, not only after 'bound to' / 'with'.
TITLE_FAMILY = re.compile(
    r"(?<![A-Za-z0-9])((?:lyso-?)?phosphatidyl\w+|phosphatidic acid|PIP\d|L?PI\([\d,]+\)P\d?|PtdIns[\w(),]*|cardiolipin|"
    r"sphingomyelin|ceramide|[\w:,()-]*-CoA|\w*ubiquino(?:ne|l)(?:-\d+)?|menaquinone(?:-\d+)?|plastoquinone|"
    r"vitamin K\d?|S1P|LPA|LPC|LPI|LPE|PtdSer|PtdCho|PtdEtn|PtdGro)(?![A-Za-z0-9])(?!" + NAME_IN_PROTEIN + ")")


def compound_phrases(text: str) -> list[str]:
    """title_names plus the family words (TITLE_FAMILY) the text uses anywhere."""
    out = title_names(text)
    have = {_norm(x) for x in out}
    for m in TITLE_FAMILY.finditer(text):
        if _norm(m[1]) not in have:
            have.add(_norm(m[1]))
            out.append(m[1])
    return out


def _short_peptides(det: dict) -> int:
    """How many of the entry's chains are short peptides ('TYR-DAL-GLY-MEA-ETA', a
    30-residue hormone): what a title's 'bound with DAMGO' then means."""
    n = 0
    for e in det.get("polymer_entities") or []:
        length = (e.get("entity_poly") or {}).get("rcsb_sample_sequence_length")
        desc = ((e.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "") \
            if isinstance(e.get("rcsb_polymer_entity"), dict) else ""
        n += bool((length and length <= 40) or SEQUENCE.fullmatch(desc.strip()))
    return n


def ligands_in_title(det: dict, title: str | None = None, spelling: dict | None = None,
                     seen: dict | None = None, classes: dict | None = None) -> dict[str, str]:
    """chem id -> how the title mentions that ligand, for every ligand it mentions:

    'name'          one of its names or its ID is in the title (ligand_said);
    'fit'           the title names a compound that fits this ligand's chemical names:
                    a common name sharing its stems ('carbamylcholine' for
                    'carbamoylcholine'), or a family word ('PIP2', 'LPA', 'C22-CoA',
                    'phosphatidic acid', 'ubiquinone') when this is the structure's only
                    ligand of that family;
    'abbreviation'  a short name in the title whose letters can be read from its common
                    name ('DCA-bound' for deoxycholic acid); one abbreviation goes to one
                    ligand, the one it fits best;
    'compound'      the title names a compound that no protein chain, ion or ligand name
                    explains, and this is the ligand left for it ('cVA-bound' when the PDB
                    only has '(Z)-octadec-11-enyl acetate'): the heaviest small molecule
                    (then nucleotide, then free amino acid) not otherwise mentioned. A
                    lipid, cofactor or sugar only when it is the one such ligand, the
                    title says the compound is bound ('cVA-bound', 'bound to X') and
                    mpstruc has rarely seen the component: cholesterol and the usual
                    membrane lipids are in most structures whatever the title is about.
                    Never a detergent.

    'name' and 'fit' are firm, 'abbreviation' and 'compound' are guesses
    (ligands.situation); curators' use of the ligand is learned for each apart.
    `spelling`, if given, receives {chem id: the title's word} for 'fit' ligands.
    `seen` {chem id: mpstruc structures with that component} and `classes` {chem id: class}
    default to the learned usage (learning passes its own, so a rebuild never reads the old file)."""
    title = title if title is not None else _title(det)
    out: dict[str, str] = {}
    spelled: list[str] = []
    rest = []   # (class, -weight, id, names) of ligands the title does not name outright
    for n in det.get("nonpolymer_entities") or []:
        cid, name, syn, pdesc, _ = _ligand_names(n)
        if not cid or cid in out or cid in ligand_rules.HARD_EXCLUDE or any(r[2] == cid for r in rest):
            continue
        said = ligand_said(n, title)
        if said:
            out[cid] = "name"
            spelled.append(said if cid not in IONS else "")
        elif cid not in IONS:
            rec = _comp_record(n)
            cls = (classes or {}).get(cid) or ligand_rules.class_of(rec)
            rest.append((cls, -(rec.get("weight") or 0), cid, [name, pdesc, *syn]))
    known = [_norm(x) for x in spelled if x]
    explained = lambda t: any(_norm(t) in x or x in _norm(t) for x in known)
    left = lambda: [r for r in rest if r[2] not in out]
    # An abbreviation goes to the one ligand it fits best ('CHS' is cholesterol hemisuccinate, not cholesterol).
    protein_words = {w for e in det.get("polymer_entities") or [] if isinstance(e.get("rcsb_polymer_entity"), dict)
                     for w in re.findall(r"[A-Za-z0-9]+", _desc(e))}
    for t in _title_abbreviations(title):
        if explained(t) or ligand_rules.is_family_word(t) or t in protein_words:
            continue
        fits = [(_abbreviation_fit(t, r[3]), r) for r in left()]
        fits = [x for x in fits if x[0]]
        if fits:
            out[max(fits, key=lambda x: x[0])[1][2]] = "abbreviation"
            known.append(_norm(t))
    phrases = []
    for t in compound_phrases(title):
        if not _norm(t) or explained(t) or names_protein(t, det) or _is_antibody(t) or NOT_A_LIGAND.match(t) or \
                SETTING.match(t) or ION_NAME.fullmatch(t.strip()):
            continue
        letters = re.sub(r"[^a-z]", "", t.lower())
        fit = next((r[2] for r in left() if r[0] in ligand_rules.FIT_CLASSES and len(letters) >= 6
                    and ligand_rules.stems_fit(t, r[3])), None)
        if fit:
            out[fit] = "fit"
            if spelling is not None:
                spelling[fit] = (t, "stems")
        else:
            phrases.append(t)
    picks = ligand_rules.family_picks(phrases, [(r[2], r[0], r[3]) for r in left()])
    for cid, t in picks.items():
        out[cid] = "fit"
        if spelling is not None and len(picks) == 1:   # with several, which word is whose is not known
            spelling[cid] = (t, "family")
    peptides = _short_peptides(det)
    for t in phrases:
        if ligand_rules.is_family_word(t) or len(t.split()) > 2:
            continue   # a family word the ligands do not settle is nobody's
        if peptides:   # the compound is the peptide chain
            peptides -= 1
            continue
        small = [r for r in left() if r[0] in _SMALL_MOLECULES]
        other = [r for r in left() if r[0] in _OTHER_MOLECULES]
        if small:
            out[min(small, key=lambda r: (_SMALL_MOLECULES.index(r[0]), r[1]))[2]] = "compound"
        elif len(other) == 1 and re.search(rf"{re.escape(t)}[- ]bound|bound (?:to |with )?{re.escape(t)}", title, re.I):
            if seen is None:
                seen = {k: v.get("n", 0) for k, v in (ligand_rules.load_usage().get("comps") or {}).items()}
            if seen.get(other[0][2], 0) <= ligand_rules.RARE:
                out[other[0][2]] = "compound"
    return out


@functools.lru_cache(maxsize=2048)
def _title_abbreviations(title: str) -> tuple[str, ...]:
    """Short capitalised names a title gives to what is bound ('DCA-bound', 'with cVA')."""
    return tuple(t for t in title_names(title)
                 if re.fullmatch(r"[A-Za-z][A-Za-z0-9-]{1,6}", t) and sum(c.isupper() for c in t) >= 2
                 and not NOT_A_LIGAND.match(t))


def _abbreviation_fit(abbr: str, names: list[str]) -> int:
    """Can `abbr` be the abbreviation of a chemical the PDB knows by a common
    name ('DCA' for 'deoxycholic acid', 'cVA' for '11-cis-vaccenyl acetate')?
    Its letters must start the name and come in order in it; systematic (IUPAC)
    names contain almost any letter sequence, so they do not count. 0 if not,
    else 1 + how many of its letters start a word of the name (the better fit)."""
    letters = re.sub(r"[^a-z]", "", abbr.lower())
    best = 0
    if len(letters) < 2:
        return 0
    for w in names:
        w = re.sub(r"^(?:(?:alpha|beta|[dl])-)+", "", _plain(w or ""), flags=re.I)
        low = re.sub(r"[^a-z]", "", w.lower())
        if any(d not in w for d in re.findall(r"\d+", abbr)):
            continue   # 'G6P' is 'glucose-6-phosphate'; 'CP29' is no chlorophyll
        if _readable(w) and not _systematic(re.sub(r"-\d+-", "-", w.lstrip("0123456789-"))) and \
                len(low) >= len(letters) + 4 and \
                low[:1] == letters[0] and re.match(".*".join(letters), low):
            starts = [x[0] for x in re.findall(r"[a-z]+", w.lower())]
            best = max(best, 1 + sum(1 for ch in set(starts) if ch in letters))
    return best


def _comp_record(n: dict) -> dict:
    """The chemical component of a non-polymer entity as ligands.py reads it:
    {id, name, synonyms} plus formula, weight, type and SMILES when enrich() fetched them."""
    nc = n.get("nonpolymer_comp") or {}
    rec = dict(nc.get("record") or {})
    rec["id"] = (nc.get("chem_comp") or {}).get("id") or rec.get("id") or ""
    rec["name"] = rec.get("name") or (nc.get("chem_comp") or {}).get("name") or ""
    if not rec.get("synonyms"):
        rec["synonyms"] = [[x.get("name"), x.get("provenance_source")] for x in nc.get("rcsb_chem_comp_synonyms") or []
                           if x.get("name")]
    return rec


def ligands(det: dict, title: str | None = None, notes: list | None = None) -> list[tuple[str, str, str]]:
    """(chem id, mpstruc label, how) for each bound ligand curators would name;
    `how` is 'title' (the title names it), 'name' (a readable PDB name) or
    'id' (only the chemical ID is known).

    Which ligands are named is learned from mpstruc itself (ligands.py): how
    often curators named this chemical component, or for one mpstruc has
    rarely seen its class (drug, nucleotide, ion, lipid, detergent, ...), when
    the PDB title does / does not mention it. A title that calls the structure
    apo or unliganded names no ligand it does not itself mention. A ligand
    the title names is written the way the title writes it ('LSD', 'paxilline').
    `notes`, if given, receives one {id, name, decision, why} per ligand
    (name and why are HTML-escaped plain text)."""
    title = title if title is not None else _title(det)
    apo = ligand_rules.APO_TITLE.search(title)
    spelling: dict = {}
    in_title = ligands_in_title(det, title, spelling)
    # A nucleotide the title gives only as a state adjective ('GTP-bound', 'GTP-unbound') is
    # said by the state (NUCLEOTIDE_STATE), not again as 'with bound GTP'.
    adj_only = {c for c, w in (("GTP", "GTP"), ("GDP", "GDP"), ("GSP", "GTPγS"))
                if re.search(rf"{w}-(?:bound|unbound)", title, re.I)}
    out: list[tuple[str, str, str]] = []
    for n in det.get("nonpolymer_entities") or []:
        cid, name, syn, pdesc, drug = _ligand_names(n)
        if not cid or cid in ligand_rules.HARD_EXCLUDE or cid in adj_only:
            continue
        said = ligand_said(n, title)
        mentioned = in_title.get(cid)
        d = ligand_rules.decide(_comp_record(n), mentioned)
        if apo and not mentioned and d["decision"] == "named":
            d.update(decision="omitted", why=f"the PDB title says the structure is {apo[0].lower()} and does not "
                                             f"mention this ligand (otherwise: {d['why']})")
        if notes is not None and not any(x["id"] == cid for x in notes):
            # Escaped like every other text field of the draft (a chemical name may hold '<' or '&').
            notes.append({"id": cid, "name": html.escape(d["name"], quote=False), "decision": d["decision"],
                          "why": html.escape(d["why"], quote=False)})
        if d["decision"] != "named":
            continue
        how = "title" if said else "name"
        if cid in IONS:
            label = IONS[cid]
        elif cid in CASED_ALIAS and cid in COMMON and said and re.fullmatch(CASED_ALIAS[cid], said):
            label = COMMON[cid]   # the title's 'Pi' is written out
        elif said and ((cid in COMMON_ALT and cid not in ("ALF", "BEF", "MGF")) or said.upper() != cid):
            label = said
        elif said and said.upper() == cid and len(cid) >= 3 and cid not in CASED_ALIAS:
            # The title names it by its code ('bound with OAA', 'Glu'): mpstruc keeps the
            # depositors' code bare (404 of 526 lines) rather than the chemical name.
            label = said
        elif cid in COMMON:
            label = COMMON[cid]
        else:
            # A readable common name before a systematic one ('auxin'-style synonyms
            # before '1H-indol-3-ylacetic acid'), then the shortest.
            # (DrugBank synonyms include other languages' names, so only the PDB's own are used.)
            # ('choline ion' is written 'choline')
            nice = list(dict.fromkeys(re.sub(r"(?<=[a-z]{5})\s+ion$", "", _bare(_chem_case(w)), flags=re.I)
                                      for w in [pdesc, name, *syn] if w and _readable(w)))
            if nice and _systematic(nice[0]):
                nice.sort(key=lambda w: (_systematic(w), len(w)))
            word, kind = spelling.get(cid) or ("", "")
            if word and (not nice or _systematic(nice[0])):
                # The PDB has only a systematic name: the title's own word for it ('PI(4,5)P2', 'LPA').
                label, how = next((v for v in COMMON.values() if _plain(v) == word), word), "title"   # 'PIP2' with its subscript
            elif nice:
                label = _chem_case(nice[0])
            else:
                label, how = cid, "id"
        if cid in COMMON_WORD:  # 'vanadate' for the title's VO4 (14 vs 2)
            label = COMMON_WORD[cid]
        elif title.isupper() and label == said and re.fullmatch(r"[A-Z]{5,}", label or ""):
            label = label.lower()  # 'BIXAFEN' from an all-caps title: written in normal case (6 of 6)
        label = _lower_name(label)
        if label not in (l for _, l, _ in out):
            out.append((cid, label, how))
    # Ligands the title names come first, in the title's order; curators rarely list more than four.
    pos = lambda lab: (title.lower().find(_plain(lab).lower()) if _plain(lab).lower() in title.lower() else 999)
    out.sort(key=lambda x: pos(x[1]))
    for cid, _, _ in out[4:]:
        _unname(notes, cid, "the structure has more than four ligands curators would name; the first four are listed")
    return out[:4]


def _unname(notes: list | None, cid: str, why: str) -> None:
    """Record that a ligand the rule would name is left out of the text after all."""
    for x in notes or []:
        if x["id"] == cid and x["decision"] == "named":
            x.update(decision="omitted", why=why)


def _variants(name: str) -> list[str]:
    """Other ways a title writes a chemical name: without stereo prefixes
    ('(S)-(-)-nicotine' -> 'nicotine'), without 'ion' ('thiocyanate ion') and as the anion ('imidodiphosphoric acid'
    -> 'imidodiphosphate'). The last item is the plainest form."""
    out = [name]
    bare = _bare(name)
    if bare != name:
        out.append(bare)
    m = re.fullmatch(r"([A-Za-z][A-Za-z -]{4,}?)(?:\s*\(\d?[+-]\))?\s+ion", name.strip(), re.I)
    if m:
        out.append(m[1])  # 'THIOCYANATE ION' -> 'THIOCYANATE', 'AZIDE ION' -> 'AZIDE'
    for w in list(out):
        anion = re.sub(r"(?:(?<=phosph)or|(?<=sulf)ur)?(ic|ous) acid$", lambda m: ("ate" if m[1].lower() == "ic" else "ite") if m[0].islower() else
                       ("ATE" if m[1].upper() == "IC" else "ITE"), w, flags=re.I)
        if anion != w:
            out.append(anion)
    return out


def _bare(name: str) -> str:
    """'(S)-(-)-nicotine' -> 'nicotine', 'D-malate' -> 'malate'."""
    return re.sub(r"^(?:\((?:[RSEZ+-]|\d+[RSEZ])(?:,\s*\d*[RSEZ])*\)-|(?-i:[DL]-(?=[a-z])))+", "", name, flags=re.I) or name


def _systematic(name: str) -> bool:
    """A systematic (IUPAC-style) chemical name rather than a common one."""
    return bool(re.search(r"\d-|-\d|\(\w*\)-|\[|yl[a-z]*[- ][a-z-]*yl|oxy-|amino-", name, re.I))


ELEMENTS = set("H B C N O F P S K V W I U FE MN MG CA CU ZN CO NI MO CL NA SE BR".split())


def _chem_case(name: str) -> str:
    """mpstruc's case for a PDB chemical name written in capitals: drug names in
    lower case ('PAXILLINE' -> 'paxilline') but locants, stereo descriptors and
    formulas kept ('1H-indol-3-ylacetic acid', '(S)-nicotine', 'Fe2/S2 cluster')."""
    if not (name.isupper() and len(name) > 4):
        return name
    words = []
    for w in re.split(r"(\s+)", name):
        letters = re.findall(r"[A-Z]+", w)
        if letters and re.search(r"\d", w) and all(l in ELEMENTS for l in letters):
            words.append(re.sub(r"[A-Z]+", lambda m: m[0][0] + m[0][1:].lower(), w))  # 'FE2/S2' -> 'Fe2/S2'
            continue
        w = w.lower()
        w = re.sub(r"(?<![a-z])(\d+(?:,\d+)*)h-", lambda m: m[1] + "H-", w)          # 1H-, 9H-
        w = re.sub(r"\(([rsez])\)", lambda m: f"({m[1].upper()})", w)                 # (S)-
        w = re.sub(r"\((\d+)([rsez])\)", lambda m: f"({m[1]}{m[2].upper()})", w)
        w = re.sub(r"(?<![a-z])([nos])(,[nos])*-(?=[a-z\d(])", lambda m: m[0].upper(), w)  # N-benzyl, N,N-
        w = re.sub(r"^([dl])-(?=[a-z])", lambda m: m[1].upper() + "-", w)               # L-glutamate
        w = re.sub(r"(?<![a-z])coa(?![a-z])", "CoA", w)                                 # dodecyl-CoA
        words.append(w)
    return "".join(words)


def _plain(s: str) -> str:
    return html.unescape(re.sub(r"<[^>]+>", "", s))


def _lower_name(label: str) -> str:
    """mpstruc writes drug and toxin names in lower case ('with bound paxilline':
    599 of 697 'with bound' names in 2023-2026 entries); acronyms stay as they are."""
    if not re.fullmatch(r"[A-Z][a-z]{3,}(?:[ -][A-Za-z0-9]+)*", label):
        return label
    # Every Title-case word, not only the first ('Succinic Acid' -> 'succinic acid': mpstruc
    # writes such title names all lower case 6 of 6 times, 'succinic Acid' never); acronyms
    # and codes stay.
    return re.sub(r"(?<![\w-])[A-Z][a-z]+(?!\w)", lambda m: m[0].lower(), label)


# ---------------------------------------------------------------- what the title says

_SIDE = r"(?:inward|outward|cytoplasmic|periplasmic|extracellular|intracellular|lumenal|cytosolic)"
_DEGREE = r"(?:(?:partially|fully)[- ])?(?:open|closed|occluded)"
STATE_ADJ = (r"apo|unliganded|open|closed|active|inactive|inactivated|deactive|desensiti[sz]ed|resting|latent|primed|engaged|"
             r"unlatched|latched|pre-?active|pre-?open|pre-?fusion|"
             r"intermediate|occluded|inhibited|auto-?inhibited|ligand-free|nucleotide[- ]free|substrate-free|"
             r"G[TD]P(?:γS|gammaS)?-(?:bound|unbound)|"
             rf"{_SIDE}[- ](?:facing(?:[- ]{_DEGREE})?|{_DEGREE})|"
             r"(?:partially|fully)[- ](?:open|closed|occluded)|conductive|non-?conductive|post-?translocation|"
             r"pre-?translocation|"
             r"E1|E2|E1P|E2P|E1-ATP|E2-Pi|E2P?-BeF\w*|E1P-ADP|turnover|"
             r"(?:Ca|Na|K|Zn|Mg|Cu|Ca2\+|Na\+|K\+)-(?:bound|free)|"
             r"monomeric|dimeric|trimeric|tetrameric|pentameric|hexameric|(?:\d+-fold[- ])?a?symmetric(?:al)?")
# '4-fold symmetrical open state': a symmetry word qualifying the state it precedes.
STATE_MOD = r"(?:\d+-fold[- ])?a?symmetric(?:al)?"
FACETS = [
    ("ph", re.compile(r"\bpH\s*[-=:]?\s*(\d+(?:\.\d+)?)", re.I), lambda m: f"pH {m[1]}"),
    ("temp", re.compile(r"\b(?:at\s+)?(-?\d{1,3}(?:\.\d)?)\s*(?:°\s*C|degrees? C|deg C|oC)\b", re.I),
     lambda m: f"{m[1]} °C"),
    ("temp", re.compile(r"\b(?:at\s+)(\d{2,3})\s*K\b"), lambda m: f"{m[1]} K"),
    # 'inward facing partially open 2 conformation' -> 'inward facing partially open state 2'
    ("state", re.compile(rf"(?<![\w-])((?:{STATE_MOD}\s+)?(?:{STATE_ADJ}))"
                         r"(?:\s+(\d)(?=[\s-]+(?:state|conformation|form)\b|\s*[,;)]|\s*$))?"
                         r"(?:[\s-]+(?P<noun>state|conformation|form|conformational state)(?:\s+(\d|I{1,3}|IV)(?![\w.]))?)?"
                         r"(?![\w-])",
                         re.I), lambda m: _state_phrase(m)),
    ("cls", re.compile(r"\b((?i:state|class|conformation|conformer|form|model|type))(?:\s+(\d{1,2}[a-z]?|[A-D]|I{1,3}[ab]?|IV)|"
                       r"(\d{1,2}))\b(?![-.]\d)"),
     lambda m: f"{m[1].lower()} {m[2] or m[3]}"),
    ("delay", re.compile(r"(?<![\w.])(\d+(?:\.\d+)?\s?(?:fs|ps|ns|µs|μs|us|ms))\b"), lambda m: m[1]),
    # Time points: '300-seconds post reaction initiation' -> '300 seconds'
    ("delay", re.compile(r"(?<![\w.-])(\d+(?:\.\d+)?(?:-\d+(?:\.\d+)?)?)[- ]?(seconds?|secs?|minutes?|mins?|hours?|hrs?)\b",
                         re.I),
     lambda m: f"{m[1]} " + {"sec": "seconds", "secs": "seconds", "min": "minutes", "mins": "minutes", "hr": "hours",
                              "hrs": "hours"}.get(m[2].lower(), m[2].lower())),
    ("dom", re.compile(r"\b(peripheral arm|membrane arm|membrane domain|matrix arm|soluble domain|(?:LBD|NTD|ATD)-TMD|"
                       r"TMD|LBD|NTD|ATD|ECD|ICD|CTD|(?:N|C)-terminal domain|transmembrane domain|extracellular domain|"
                       r"cytoplasmic domain|ligand[- ]binding domain)\b", re.I),
     lambda m: m[1] if m[1].isupper() or "-T" in m[1] else m[1].lower()),
    ("conc", re.compile(r"\b(\d+(?:\.\d+)?)\s?([mµμnu]M)\s+([A-Za-z][\w+-]*)"),
     lambda m: f"{m[1]} {m[2].replace('u', 'µ')} {m[3]}"),
    ("env", re.compile(r"\b(?:in\s+((?:(?:[A-Z][A-Z0-9]{3,}|MSP\w*|lipid|copolymer|saposin|DMPC|POPC|POPE|POPG|"
                       r"brain[- ]lipid|soy[- ]lipid)\s+){0,3})|(?:(?:lipid|MSP\w*|saposin)\s+)?)(nanodiscs?|amphipols?|(?:proteo)?liposomes?|"
                       r"peptidiscs?|SMALPs?|digitonin|LMNG|DDM|GDN|UDM|detergent|bicelles?|"
                       r"native membranes?|membrane vesicles?)\b", re.I),
     lambda m: _env_phrase(m[2], m[1])),
    ("cls", re.compile(r"\b(consensus(?: map| refinement)?|composite(?: map| model)?|focused(?: refinement| map)?|"
                       r"local(?:ly)?[- ]refine(?:d|ment)(?: map)?|focus(?:ed)?[- ]refined|(?:gating[- ]ring )?masked|"
                       r"monomer|dimer|trimer|tetramer|pentamer|hexamer|heptamer|octamer|protomer)\b", re.I),
     lambda m: re.sub(r"^gating ring", "gating-ring",
                      re.sub(r"^locally[- ]refined.*|^local[- ]refine.*", "local refinement", m[1].lower()))),
]
# Point mutations: one-letter residue, 2-4 digit position, new residue ('E123A'; 'A2A' is a name, not a mutation).
MUTATION = re.compile(r"(?<![A-Za-z0-9])([ACDEFGHIKLMNPQRSTVWY]\d{2,4}[ACDEFGHIKLMNPQRSTVWY*])(?![A-Za-z0-9])")
ONE_LETTER = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
              "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
              "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
# 'Trp718Ala variant': mpstruc writes substitutions with one-letter codes ('W718A mutant').
MUTATION3 = re.compile(r"(?<![A-Za-z0-9])(" + "|".join(ONE_LETTER) + r")(\d{1,4})(" + "|".join(ONE_LETTER) + r")(?![A-Za-z0-9])")


# A nucleotide state the title gives as an adjective is copied as written ('GTP-bound',
# 'nucleotide free'): GTP/GDP written 'X-bound' 7 times since 2015, 'with bound GTP/GDP' 0;
# 'nucleotide-free' titles keep it in the name 11 of 14.
NUCLEOTIDE_STATE = re.compile(r"G[TD]P(?:γS|gammaS)?-(?:bound|unbound)|nucleotide[- ]free", re.I)


def _state_phrase(m: re.Match) -> str:
    adj, num = m[1], (m[2] or m[4]) if m.lastindex and m.lastindex >= 2 else None
    num = f" {num}" if num else ""
    # The title's own noun: '<adj> conformation' is written 'conformation' (240 vs 19 'state'
    # since 2018), '<adj> form' 'form' (98 vs 1); 'state' otherwise.
    noun = (m["noun"] or "").lower()
    noun = noun if noun in ("conformation", "form") else "state"
    if NUCLEOTIDE_STATE.fullmatch(adj):
        g = re.match(r"(G[TD]P(?:γS|gammaS)?)-(\w+)", adj, re.I)
        nuc = f"{g[1][:3].upper()}{g[1][3:]}-{g[2].lower()}" if g else re.sub(r"\s+", " ", adj.lower())
        return f"{nuc} {noun}{num}" if m["noun"] else nuc
    if re.fullmatch(r"apo|unliganded", adj, re.I):
        return adj.lower()  # curators keep the title's own word ('unliganded' for 13 of 15 such titles)
    if re.fullmatch(r"(?:mono|di|tri|tetra|penta|hexa)meric", adj, re.I):
        return f"{adj.lower()} form"
    if re.fullmatch(STATE_MOD, adj, re.I):  # '(holo, asymmetric)': curators write just 'asymmetric'
        return adj.lower()
    if re.fullmatch(r"E\w.*", adj) or re.match(r"(?:Ca|Na|K|Zn|Mg|Cu)\b", adj):
        return f"{adj} {noun}{num}"  # 'E2P state', 'Ca2+-bound state'
    return f"{adj.lower()} {noun}{num}"


# A state the title names with a word outside STATE_ADJ ('one-flash state', 'cold-open state',
# 'extended state', 'E2-AlF state'): official mpstruc keeps the title's '<qualifier> state' for a
# hyphenated qualifier in 70 of 73 names and lines and for a one-word '-ed' / '-al' qualifier, 'dark'
# or 'ground' in 86 of 96 (2020+ papers, guard and held-out structures left out; lesson 3.4). Not
# '<ligand>-bound state' (a bound ligand is written 'with bound X'), not a compound holding a protein
# or mutation code ('D454N-EDTA state') and no other single word ('synthase state', 'light state'):
# the title's phrase is kept for only 139 of 273 of those.
OTHER_STATE = re.compile(r"(?<![\w-])((?:[A-Za-z][A-Za-z0-9']*-)+[A-Za-z][A-Za-z0-9']*|[A-Za-z]+)\s+state"
                         r"(?:\s+(\d|I{1,3}|IV)(?![\w.-]))?(?![\w-])", re.I)
_OTHER_STATE_WORD = re.compile(r"[a-z]{3,}(?:ed|al)|dark|ground", re.I)
# Participles and '-al' words that describe the study or the map, not the protein's state.
_NOT_A_STATE = re.compile(
    r"identified|observed|unobserved|resolved|unresolved|determined|refined|proposed|predicted|related|combined|mixed|"
    r"defined|undefined|reported|described|named|called|designated|assigned|selected|averaged|modell?ed|solved|"
    r"obtained|conformational|functional|structural|physiological|final|additional|several|total|crystal|signal|"
    r"terminal|potential|typical|original|principal|identical|individual|special|general", re.I)


def _other_state(m: re.Match) -> str | None:
    """'<qualifier> state' as the name and the lines write it, or None when the qualifier is a
    word STATE_ADJ already reads, a bound ligand, a code or not a state word at all."""
    w, num = m[1], m[2]
    if re.fullmatch(STATE_ADJ, w, re.I):
        return None
    parts = w.split("-")
    if len(parts) > 1:
        if re.fullmatch(r"bound|unbound|free|loaded|depleted", parts[-1], re.I) or \
                any(len(x) >= 4 and re.search(r"\d", x) for x in parts):
            return None
        if re.fullmatch(r"\w*ase|receptor|channel|transporter|complex|protein|subunit|domain", parts[-1], re.I):
            return None  # a protein's own name before a numbered state ('V-ATPase state 1')
    elif not _OTHER_STATE_WORD.fullmatch(w) or _NOT_A_STATE.fullmatch(w):
        return None
    if all(re.fullmatch(r"[A-Z]?[a-z']+", x) for x in parts):
        w = w.lower()  # 'Gated state', 'Super-Open State'; a code keeps its capitals ('E2-AlF state')
    return f"{w} state" + (f" {num}" if num else "")


def _env_phrase(w: str, qual: str = "") -> str:
    w = w if w.isupper() else w.lower()
    qual = " ".join(q if re.search(r"[A-Z]{2}|\d", q) else q.lower() for q in (qual or "").split())
    if qual and re.match(r"nanodisc|peptidisc|liposome|bicelle", w, re.I):
        # The title's qualified phrase as written ('in MSP2N2 lipid nanodisc'): qualifier kept
        # in 53 of 75 names and lines, the title's number in 55 of 75.
        return f"in {qual} {w}"
    if re.match(r"nanodisc|amphipol|liposome|proteoliposome|peptidisc|bicelle|smalp", w, re.I):
        return "in " + (w if w.endswith("s") else w + "s")
    return f"in {w}"


def title_facets(title: str) -> dict[str, list[str]]:
    """Condition phrases a PDB title states: pH, temperature, state,
    class/conformation number, membrane mimetic, map type and mutations."""
    out: dict[str, list[str]] = {}
    for kind, rx, fmt in FACETS:
        for m in rx.finditer(title or ""):
            p = fmt(m)
            if kind == "state" and p.split()[0] in ("state", "form"):
                continue
            lst = out.setdefault(kind, [])
            if p not in lst and not any(p in q for q in lst):
                lst.append(p)
    for m in OTHER_STATE.finditer(title or ""):
        p = _other_state(m)
        lst = out.get("state", [])
        if p and p not in lst and not any(p in q for q in lst):
            out.setdefault("state", []).append(p)
    # 'partially open state 1' already says 'state 1'
    if out.get("cls") and out.get("state"):
        out["cls"] = [c for c in out["cls"] if not any(c in s for s in out["state"])]
        if not out["cls"]:
            del out["cls"]
    muts = _dedupe_mutations(MUTATION.findall(title or "") +
                             [ONE_LETTER[m[1]] + m[2] + ONE_LETTER[m[3]] for m in MUTATION3.finditer(title or "")])
    if muts:
        out["mut"] = muts
    con = construct_phrase(title)
    if con:
        out["construct"] = [con]
    return out


def construct_phrase(title: str | None) -> str | None:
    """A construct code in the title as words: '(FL)' / 'full-length' -> 'full length',
    '(del2-25)' / 'Δ2-25' -> 'N-terminal (2-25) truncated' (from the first residues) or
    'Δ(30-45)'. mpstruc writes Δ 53, truncated 17 and full length 71 times, and never a
    'X(del2-25)' code string."""
    t = title or ""
    m = re.search(r"(?:\(|\b)(?:del|Δ|delta)\s?(\d+)\s?[-–]\s?(\d+)\)?", t, re.I)
    if m:
        a, b = int(m[1]), int(m[2])
        return f"N-terminal ({a}-{b}) truncated" if a <= 5 else f"Δ({a}-{b})"
    if re.search(r"\(FL\)|\bfull[- ]length\b", t):
        return "full length"
    return None


def _dedupe_mutations(muts: list[str]) -> list[str]:
    """One substitution per position: 'I4657M' and 'C4657M' cannot both be right,
    so the first one given (the title's, then the depositors') is kept."""
    out, seen = [], set()
    for m in muts:
        pos = m[1:-1]
        if pos not in seen:
            seen.add(pos)
            out.append(m)
    return out


def mutations(det: dict, core: set[str]) -> list[str]:
    """Point mutations the depositors list on the membrane protein's chains."""
    out = []
    for e in _protein_entities(det):
        if core and not (_uniprots(e) & core):
            continue
        out += MUTATION.findall((e.get("rcsb_polymer_entity") or {}).get("pdbx_mutation") or "")
    return _dedupe_mutations(out)


# ---------------------------------------------------------------- one structure's facets

def _aliases(det: dict, core: set[str], extra: list[str] = ()) -> set[str]:
    """Names of the structure's own protein: entity names, gene symbols and the mpstruc name."""
    mine = [e for e in _protein_entities(det) if _uniprots(e) & core] or \
           [e for e in _protein_entities(det) if not _is_antibody(_desc(e))][:1]
    out = set(extra)
    for x in extra:
        out |= set(re.findall(r"\(([^(),]{2,12})\)", x))
    for e in mine:
        out |= set(_genes(e))
        out.add(_desc(e))
        out |= {w for w in re.findall(r"\(([A-Za-z0-9-]{3,})\)", _desc(e))}
    return {a for a in out if a}


# Title words that describe the sample, never a small molecule ('dimer-GPR3-Gs complex').
NOT_A_LIGAND = re.compile(r"^(?:monomers?|dimers?|trimers?|tetramers?|pentamers?|hexamers?|oligomers?|protomers?|"
                          r"heterodimers?|homodimers?|complex(?:es)?|states?|forms?|sugars?|ligands?|substrates?|"
                          r"compounds?|drugs?|inhibitors?|agonists?|antagonists?|lipids?|nascent|apo|holo)$", re.I)


# A G protein the title names ('Go heterotrimer', 'Gi1 hetero trimer', 'mini-Gs') is the complex's
# partner, never the name of a bound compound ('... - G<sub>o</sub> complex with bound G<sub>o</sub>
# heterotrimer' was drafted for 9PQD).
G_PARTNER_TERM = re.compile(r"hetero[- ]?trimer|(?<![A-Za-z0-9])(?:mini[- ]?)?G(?:[soqitz]|olf|\d{2})\d?(?![a-z0-9])|"
                            r"G[- ]?proteins?\b|arrestin", re.I)


def _chem_names(det: dict, cid: str) -> list[str]:
    """Every name the PDB gives a chemical: its name, description and synonyms."""
    for n in det.get("nonpolymer_entities") or []:
        nc = n.get("nonpolymer_comp") or {}
        if ((nc.get("chem_comp") or {}).get("id") or "") == cid:
            return [w for w in [(nc.get("chem_comp") or {}).get("name"),
                                (n.get("rcsb_nonpolymer_entity") or {}).get("pdbx_description"),
                                *[s.get("name") for s in nc.get("rcsb_chem_comp_synonyms") or []]] if w]
    return []


def _fits_ligand(term: str, names: list[str], own_words: set[str], several: bool) -> bool:
    """Can a title's name `term` be the ligand the PDB knows only by a systematic
    name? It must be one word that is not the protein's own name ('KG-OXGR1') or
    a word for the sample ('dimer'), and look like a short name for a chemical:
    a code or abbreviation ('2-APB', 'UK5099', 'cVA') or a common name that shares
    two stems with one of the PDB's names ('propylamine' for '3-aminopropane').
    With several ligands, an abbreviation's letters must also come in order in
    one of their names ('PHQ' for '2-phenyl-hydroquinone'), so it goes to the right one."""
    if not re.fullmatch(r"\S+", term) or NOT_A_LIGAND.match(term):
        return False
    words = _norm(term).split()
    if any(w in own_words for w in words) or not words:
        return False
    low = [re.sub(r"[^a-z]", "", _plain(n).lower()) for n in names]
    letters = re.sub(r"[^a-z]", "", term.lower())
    if re.search(r"\d", term) and re.fullmatch(r"[A-Za-z]{0,6}-?\d[\w-]*", term) and \
            sum(c.isalpha() for c in term) <= 6:
        return True  # a code name ('UK5099', 'VUF6884', 'G6P', '2-OG', 'F4', '5c')
    if len(re.findall(r"[A-Z]", term)) >= 2 and len(term) <= 8:
        if not several:
            return True
        return any(re.search(".*".join(letters), n) for n in low) if letters else False
    # A common name: two separate 4-letter stems found in one of the PDB's names.
    for n in low:
        hits, i = 0, 0
        while i <= len(letters) - 4:
            if letters[i:i + 4] in n:
                hits, i = hits + 1, i + 4
            else:
                i += 1
        if hits >= 2:
            return True
    return False


def facets(det: dict, core: set[str], use_entity_mutations: bool = True, aliases: list[str] = ()) -> dict:
    """Everything that can tell one structure of a study from another, as
    mpstruc phrases grouped by kind: mut, g (G protein/arrestin), cplx,
    bound, apo, env, ph, temp, state, cls. 'named' lists the partners and
    ligands the PDB title itself names."""
    title = _title(det)
    f: dict = title_facets(title)
    names = set(_desc(e) for e in _protein_entities(det))
    f["mut"] = [m for m in f.get("mut", []) if not any(m in n for n in names | set(aliases))]
    if use_entity_mutations:
        f["mut"] = _dedupe_mutations(f["mut"] + mutations(det, core))
    own = "|".join(_aliases(det, core, aliases))
    pt = partners(det, core, title, own)
    tnames = title_names(title, _aliases(det, core, aliases))
    used = {_norm(x) for x, said in pt["partners"] + pt["peptides"] if said}
    free = [t for t in tnames if _norm(t) not in used]
    notes: list = []
    ligs = ligands(det, title, notes)
    used |= {_norm(l) for _, l, _ in ligs}
    used |= {_norm(x) for x, _ in pt["partners"]}
    free = [t for t in free if _norm(t) not in used and not any(_norm(t) in u or u in _norm(t) for u in used if u)
            and not any(_norm(t).split()[0] in u.split() for u in used if u and len(_norm(t).split()[0]) >= 4)]
    peptides = []
    # Not the subunits of a large complex (photosystem II, complex I): short chains there are
    # subunits, named only when the title names them.
    n_core = sum(1 for e in _protein_entities(det) if _uniprots(e) & core)
    small = len(pt["partners"]) + len(pt["peptides"]) <= 3 and n_core <= 3
    own_words = set(_norm(own.replace("|", " ")).split())
    for lab, said in pt["peptides"]:
        if not small and not said:
            continue
        if not said and free:
            lab, said = _lower_name(free.pop(0)), True
        peptides.append((lab, said))
    bound = [(lab, how) for _, lab, how in ligs]
    # A small molecule known only by its chemical ID, then one known only by a
    # systematic name ('2-aminoethyl diphenylborinate'), takes the name the title
    # gives it ('2-APB'; the systematic case is from PR #4), unless that name is a
    # word of the protein's own name ('A2A').
    order = [i for i, b in enumerate(bound) if b[1] == "id"] + \
            [i for i, b in enumerate(bound) if b[1] == "name" and _systematic(b[0])]
    for i in order:
        if bound[i][1] == "id":
            pick = next((t for t in free if _norm(t) not in own_words and not NOT_A_LIGAND.match(t) and
                         not G_PARTNER_TERM.search(t) and re.fullmatch(r"\S+(?: [a-z]\S*)?(?: [A-Z0-9]{1,3})?", t)), None)
        else:
            names = _chem_names(det, ligs[i][0]) + [bound[i][0]]
            pick = next((t for t in free if _fits_ligand(t, names, own_words, len(ligs) > 1)), None)
        if pick:
            free.remove(pick)
            bound[i] = (_lower_name(pick), "title")
    sys_left = [i for i in order if bound[i][1] == "name"]
    if len(sys_left) == 1 and len(ligs) == 1:
        # '<X> bound <protein>': the title's own name for the one ligand the PDB knows only
        # by a systematic name ('Itaconic acid bound OXGR1-Gq', not '2-methylidenebutanedioic
        # acid'; mpstruc uses a systematic-looking name in 16 of 978 such lines).
        m = re.search(r"(?:^|\bof\s+(?:the\s+)?|\bwith\s+)((?:[A-Za-z][\w'-]*\s)?[A-Za-z][\w'-]*)[- ]bound\b", title)
        x = m and m[1].strip()
        if x and not any(NOT_A_LIGAND.match(w) or GENERIC_WORD.match(w) or _norm(w) in own_words for w in x.split()) \
                and not _is_antibody(x) and not any(_norm(x) in _norm(a) for a in own.split("|") if a):
            bound[sys_left[0]] = (_lower_name(x), "title")
    for (cid, _, _), b in zip(ligs, bound):
        if b[1] == "id":
            _unname(notes, cid, "curators would name a ligand like this, but the PDB gives it no readable name "
                                "and the title names no compound for it")
    f["lig_ids"] = [cid for cid, _, _ in ligs]
    bound = [b for b in bound if b[1] != "id"]  # a bare chemical ID ('A1EYI') means nothing to a reader
    f["ligandNotes"] = notes
    # One ligand the title does not name and one compound name the title gives: the
    # title's name is the one curators use ('LSD', not 'lysergic acid diethylamide').
    unnamed = [i for i, b in enumerate(bound) if b[1] == "name"]
    spare = [t for t in free if _norm(t) not in own_words and re.fullmatch(r"\S+(?: [A-Z0-9])?", t)]
    if len(unnamed) == 1 and len(spare) == 1 and len(bound[unnamed[0]][0].split()) >= 3:
        bound[unnamed[0]] = (_lower_name(spare[0]), "title")
    bound = [(lab, how == "title") for lab, how in bound]
    f["g"] = [pt["g"]] if pt["g"] else []
    f["g_from"] = pt["g_from"]
    f["cplx"] = [x for x, _ in pt["partners"]][:3] if small else [x for x, s in pt["partners"] if s][:3]
    f["bound"] = [x for x, _ in peptides] + [x for x, _ in bound]
    f["named"] = {x for x, s in pt["partners"] + peptides + bound if s}
    f["ab"] = [x for x, s in pt["antibodies"] if s]
    for word in ("apo", "unliganded"):  # the title's own word for 'no ligand'
        if word in f.get("state", []):
            f["state"].remove(word)
            f.setdefault("apo", [word])
    # The noun the title gives 'apo' (lesson 3.6): 'apo state' 42 / 'apo form' 20 when the title
    # says apo state, 'apo form' 24 / 'apo state' 5 for a bare apo (2023+ names and lines).
    noun = re.search(r"\bapo[- ](state|form|conformation)\b", title or "", re.I)
    f["apo_noun"] = f"apo {noun[1].lower()}" if noun else "apo form"
    if f.get("conc"):
        said_conc = {_norm(c.split()[-1]) for c in f["conc"]}
        f["bound"] = [b for b in f["bound"] if _norm(b) not in said_conc]
    # 'in GDN detergent': the detergent's name is enough
    if len(f.get("env", [])) > 1 and "in detergent" in f["env"]:
        f["env"].remove("in detergent")
    return f


def _states(states: list[str]) -> list[str]:
    """'inward-open state', 'substrate-free state' -> 'inward-open, substrate-free state'."""
    if len(states) < 2 or not all(x.endswith(" state") for x in states):
        return list(states)
    return [", ".join(x[:-len(" state")] for x in states) + " state"]


def _mut_phrase(muts: list[str]) -> str:
    return "/".join(muts) + " mutant"


def _phrase(f: dict, method_prefix: str = "") -> str:
    """Facets -> one mpstruc phrase, in curator order."""
    bits = []
    if f.get("mut"):
        bits.append(_mut_phrase(f["mut"]))
    lead = ""
    if f.get("g"):
        lead = f"{f['g'][0]} complex"
    if f.get("cplx"):
        lead = (lead + " " if lead else "") + "in complex with " + _join(f["cplx"])
    if f.get("bound"):
        lead = (lead + " " if lead else "") + "with bound " + _join(f["bound"])
    elif f.get("apo"):
        lead = (lead + ", " if lead else "") + f["apo"][0]
    if f.get("conc"):
        lead = (lead + ", " if lead else "") + "with " + _join(f["conc"])
    if lead:
        bits.append(lead)
    if f.get("dom"):
        bits.insert(0, ", ".join(f["dom"]))
    if f.get("construct"):
        bits.insert(0, ", ".join(f["construct"]))
    for k in ("env", "ph", "temp", "delay", "state", "cls", "ab", "rest"):
        bits += [f"in complex with {x}" for x in f.get(k) or []] if k == "ab" else \
            _states(f.get(k) or []) if k == "state" else f.get(k) or []
    s = ", ".join(bits)
    return f"{method_prefix}{s}" if s else method_prefix.rstrip(": ")


# ---------------------------------------------------------------- what differs within a study

def _title_words(title: str) -> list[str]:
    # 'in situ' stays one word; '2:2' keeps its colon; a glued 'state1' / 'State3A' is
    # written 'state 1' / 'state 3A' as mpstruc does (38 of 48 such lines).
    t = re.sub(r"\b(in|ex) (situ|vivo|vitro|silico)\b", r"\1~\2", title or "", flags=re.I)
    t = re.sub(r"\b(state|class|form|conformation)(\d+[A-Za-z]?)\b", lambda m: f"{m.group(1).lower()}~{m.group(2)}",
               t, flags=re.I)
    return [w.replace("~", " ") for w in re.findall(r"[A-Za-z0-9α-ωΑ-Ω][\w+().'/~-]*(?::\d+)*", t)]


def _comma_after(title: str) -> list[bool]:
    """For each of _title_words(title): is it followed by a comma in the title?"""
    t = re.sub(r"\b(in|ex) (situ|vivo|vitro|silico)\b", r"\1~\2", title or "", flags=re.I)
    t = re.sub(r"\b(state|class|form|conformation)(\d+[A-Za-z]?)\b", r"\1~\2", t, flags=re.I)
    return [bool(re.match(r"\s*,", t[m.end():])) and t[:m.end()].count("(") <= t[:m.end()].count(")")
            for m in re.finditer(r"[A-Za-z0-9α-ωΑ-Ω][\w+().'/~-]*(?::\d+)*", t)]


TITLE_NOISE = re.compile(r"^(?:cryo-?em|cryoem|structure|structures|of|human|the|a|an|determined|obtained|by|"
                         r"cryo-electron|microscopy|x-ray|crystal|resolution|angstrom|angstroms|å|a|map|model|"
                         r"reconstruction|data|dataset|collected|using|serial|synchrotron|crystallography|"
                         r"goniometer(?:-compatible)?|chip(?:-based)?|platform|beamline|\d+-well)$", re.I)
# Words that say nothing on their own: dropped from the ends of a run of title words.
FILLER = re.compile(r"^(?:presence|absence|complex|complexed|state|structure|bound|form|conformation|"
                    r"basal|condition|conditions|sample|post|after|before|following)$", re.I)
NUMBER_UNIT = re.compile(r"^(?:kev|ev|å|a|angstroms?|kda|da|mm|µm|μm|nm|k)$", re.I)


def _sentence_case(title: str, all_caps: bool) -> str:
    """A Title Case or ALL CAPS PDB title in the case mpstruc writes lines: plain capitalised
    words lower case (lines under Title Case titles are mostly lower case 57 of 64, under
    ALL CAPS titles 3 of 3); acronyms, codes with digits and gene symbols keep theirs."""
    words = re.findall(r"\b[A-Za-z][a-z]{3,}\b|\b[A-Z]{4,}\b", title)
    caps = re.findall(r"\b[A-Z][a-z]{3,}\b", title)
    if not (all_caps or (words and len(caps) / len(words) > 0.6)):
        return title
    t = re.sub(r"(?<![\w/-])[A-Z][a-z]+(?![\w/<])", lambda m: m[0].lower(), title)
    if all_caps:
        t = re.sub(r"\b[A-Z]{4,}\b", lambda m: m[0].lower(), t)
    return t


# Title words a related line never repeats (lesson 4.1/4.4): sample words, helper antibodies
# and a slash-joined depositor code ('MOR/Gi/Lofentanil', already said by the facets).
LINE_SAMPLE = re.compile(r"^(?:native|endogenous|bovine|porcine|human|mouse|rat|murine|yeast|bacterial|mammalian|"
                         r"megabody|megabodies|mb\d+|nanobody|nb\d+|fab|sybody|scfv\d*)$", re.I)
DEPOSITOR_CODE = re.compile(r"[A-Za-z][\w-]*(?:/[\w-]+){2,}")


def _line_drop(aliases) -> set[str]:
    """Words of the entry's own protein name (aliases) that a line under it never repeats
    (a related title holding the entry name's first word omits it 773 vs 59)."""
    out = set()
    for a in aliases or ():
        for w in re.findall(r"[A-Za-z][\w-]{3,}", a or ""):
            if not GENERIC_WORD.match(w) and not re.search(r"\d", w):
                out.add(w.lower())
    return out


def _distinct_title(titles: list[str], i: int, covered: str, drop: set[str] = frozenset()) -> str | None:
    """_distinct_title_words on the titles in sentence case (_sentence_case), keeping the
    title's own connective before a run ('with bound EGTA', 'in MSP2N2 lipid nanodisc'):
    one-word lines are 64 of 4,060 since 2018, nearly all oligomer or state words.
    `drop`: words of the entry's own name, never repeated (_line_drop)."""
    ts = [_sentence_case(t, titles[i].isupper()) for t in titles]
    out = _distinct_title_words(ts, i, covered, drop)
    if out and not re.match(r"(?:with|in|under|at|bound)\b", out):
        first = out.split(",")[0].split()[0]
        m = re.search(r"\b(with|in)\s+" + re.escape(first), ts[i], re.I)
        if m and m.group(1).lower() == "with":
            # A compound code after the title's 'with' is a bound ligand ('with bound F12', lesson 4.3).
            compound = (re.search(r"\d", first) and re.search(r"[A-Za-z]", first)) or re.fullmatch(r"[A-Z]{3,}", first)
            out = ("with bound " if compound else "with ") + out
        elif m and re.search(r"nanodisc|MSP|lipid|detergent|LMNG|DDM|GDN|liposome|amphipol|micelle|digitonin|"
                             r"saposin|peptidisc|bicelle|membrane", out.split(",")[0], re.I):
            out = "in " + out  # a setting keeps its 'in' ('in MSP2N2 lipid nanodisc')
    return out


# Leftover words in three or more separate runs, two or more of them a lone ordinary word, are
# not a description ('transporter, reference, phenylalanine-arginine beta-naphthylamide' from a
# title that shares little with the lead's): the line then gives only what the PDB data says
# differs (curator feedback on 33WJ / 32VC). Runs that are codes or states ('CIII2, IA, Wild,
# cold temperature') stay: dropping every three-run line lowered the guard's token F1
# (0.677 -> 0.676), this form leaves it unchanged.
SALAD_RUNS, SALAD_LONE = 3, 2


def _distinct_title_words(titles: list[str], i: int, covered: str, drop: set[str] = frozenset()) -> str | None:
    """Fallback: the run(s) of words in title i that the other titles lack.
    Decimal numbers (resolutions, '9.5 keV'), numbers with units and filler words
    are left out; whole numbers that name a class or state ('visible 2') stay."""
    key = lambda w: w.lower().strip("().,")
    sets = [{key(w) for w in _title_words(t)} for t in titles]
    common = set.intersection(*sets) if sets else set()
    words = _title_words(titles[i])
    commas = _comma_after(titles[i])
    runs, run = [], []
    taken = -1
    for j, w in enumerate(words):
        if j == taken:
            continue
        k = key(w)
        nxt = key(words[j + 1]) if j + 1 < len(words) else ""
        if re.fullmatch(r"\d+\.\d+", k) or (re.fullmatch(r"\d+", k) and NUMBER_UNIT.match(nxt)) or \
                (NUMBER_UNIT.match(k) and j and re.fullmatch(r"\d+(?:\.\d+)?", key(words[j - 1]))):
            if run:  # a measurement ends the run and is dropped, with its unit
                runs.append(run)
            run = []
            continue
        ident = j > 0 and re.fullmatch(r"[A-Z]", w)  # 'chain A', 'form B'
        if k == "ph" and re.fullmatch(r"\d+(?:\.\d+)?", nxt):  # the pH is a facet of its own
            if run:
                runs.append(run)
            run = []
            continue
        if LINE_SAMPLE.match(k) or k in drop or DEPOSITOR_CODE.fullmatch(w.strip("(),")):
            if run:
                runs.append(run)
            run = []
            continue
        if k not in common and (ident or (k not in STOP and not TITLE_NOISE.match(k))):
            if not run and j and key(words[j - 1]) in ("with", "under", "at") and w[:1].isalpha() \
                    and key(words[j - 1]) not in common:
                run.append(key(words[j - 1]))  # 'with HQE', 'under pmf condition', not a bare 'HQE'
            run.append(w.strip("(),").rstrip(".") if j == len(words) - 1 else w.strip("(),"))
            if re.fullmatch(r"\d+", k) and len(run) == 1 and nxt and nxt not in STOP:
                run.append(words[j + 1].strip("(),"))  # '2493 GW/cm2', not a bare '2493'
                taken = j + 1
        elif run and k in STOP and k not in common:
            run.append(w)
        else:
            if run:
                runs.append(run)
            run = []
        if run and j < len(commas) and commas[j] and "," not in w:
            runs.append(run)  # the title's comma ends the run ('under pmf condition, state 3A')
            run = []
    if run:
        runs.append(run)
    cov = _norm(covered)
    out = []
    for r in runs:
        while r and (r[-1].lower() in STOP or (FILLER.match(r[-1]) and len(r) == 1)):
            r = r[:-1]
        while r and (r[0].lower() in STOP or FILLER.match(r[0])) and not (r[0] in ("with", "under", "at")
                                                                           and len(r) > 1):
            r = r[1:]
        txt = " ".join(r)
        if txt and _norm(txt) not in cov and not re.fullmatch(r"[\d.]+", txt) and txt not in out:
            out.append(txt)
    if len(out) >= SALAD_RUNS and sum(bool(re.fullmatch(r"[a-z]+", x)) for x in out) >= SALAD_LONE:
        return None
    s = ", ".join(out)
    # A lone letter or number ('C' from 'channel C complex with 3') tells a reader nothing.
    if re.fullmatch(r"(?:with |under |at )?(?:[A-Za-z]|[\d.]+)", s):
        return None
    return s if 0 < len([w for w in s.split() if w not in ("with", "under", "at")]) <= 8 else None


PRIMARY = ("mut", "g", "cplx", "bound", "conc", "ph", "state", "dom", "ab", "construct")  # compared with the whole group
MINOR = ("temp", "env", "cls", "delay")  # shown only when the related structures differ among themselves
# What a related line never repeats from the lead: the membrane mimetic (nanodisc,
# liposome). mpstruc repeats a shared setting in 37 of 171 lines; pH, open/closed state
# and detergents it usually does repeat, so only 'env' is dropped (guard: exact 58 -> 61).
# The lead's G protein and named antibodies are not repeated either: under entries whose name
# has a G protein, 271 lines name none and 29 repeat it (a line still names a different one).
# A partner chain the lead also has is not repeated either ('in complex with calmodulin' under a
# calmodulin complex): a token the head's title shares appears in 13.5% of lines, one only the
# related title has in 56%.
HEAD_KEYS = ("env", "g", "ab", "cplx")


def differences(group: list[tuple[str, dict | None]], core: set[str], aliases: list[str] = ()) -> dict[str, str]:
    """{pdb: phrase} naming only what sets each structure of `group` apart
    (the first structure is the lead, described by the entry's name).

    Whatever every structure shares (bound partners, ligands, pH, mutations,
    membrane mimetic ...) is left out; if only the ligands differ the phrase
    is just 'with bound X'. When nothing in the PDB data differs, the words
    of its title that the other titles lack are used, then 'additional
    structure'."""
    present = [(p, d) for p, d in group if d]
    if not present:
        return {p: "additional structure" for p, _ in group}
    titles = [_title(d) for _, d in present]
    # Engineering mutations listed on every chain are noise unless a title speaks of mutants.
    talk_mut = any(re.search(r"mutant|mutation|variant|substitution", t, re.I) or MUTATION.search(t) for t in titles)
    fs = [facets(d, core, use_entity_mutations=talk_mut, aliases=aliases) for _, d in present]
    gkey = _g_keys(fs)
    methods = [_method([m.get("method", "") for m in d.get("exptl") or []]) for _, d in present]
    others = fs[1:] if len(fs) > 2 else fs
    out = {}
    for i, (pdb, d) in enumerate(present):
        own: dict = {}
        for k in PRIMARY + MINOR:
            mine = fs[i].get(k) or []
            pool = fs if k in PRIMARY or i == 0 else others
            kf = gkey if k == "g" else (lambda x: x)
            common = set.intersection(*({kf(x) for x in f.get(k) or []} for f in pool))
            if k in PRIMARY and i > 0 and len(fs) > 3:
                # What the lead has and most of the study shares goes without saying
                # ('latent state', not 'G<sub>i</sub> complex, latent state', when one
                # structure of the study is a nanobody complex instead).
                lead = {kf(x) for x in fs[0].get(k) or []}
                common |= {x for x in lead if sum(x in {kf(y) for y in f.get(k) or []} for f in fs) * 2 > len(fs)}
            if i > 0 and k in HEAD_KEYS:
                # A related line names only what sets it apart from the entry it sits
                # under: what the lead has is not repeated, even when another related
                # structure of the study lacks it.
                common |= {kf(x) for x in fs[0].get(k) or []}
            keep = [x for x in mine if kf(x) not in common]
            if keep:
                own[k] = keep
        if fs[i].get("apo") and not all(f.get("apo") for f in fs):
            own["apo"] = fs[i]["apo"]
        prefix = ""
        if methods[i] and methods[0] and methods[i] != methods[0]:
            prefix = methods[i].replace(" structure", "") + ": "
        phrase = _phrase(own, prefix)
        if not phrase or phrase == prefix.rstrip(": "):
            rest = _distinct_title(titles, i, phrase, _line_drop(aliases))
            if not rest and i > 0 and set(fs[i].get("bound") or []) != set(fs[0].get("bound") or []):
                # It only lacks a ligand the lead has: say what it does have.
                rest = _phrase({"bound": fs[i]["bound"]} if fs[i].get("bound") else {"apo": fs[i].get("apo") or ["apo"]})
            if not rest and i > 0:
                # Same title, but a different compound with no readable name: name it by its
                # chemical ID for the curator to replace (identical-title pairs: ligand named
                # in 54 of 126 lines, a bare resolution in 5).
                new_ids = [c for c in fs[i].get("lig_ids") or [] if c not in (fs[0].get("lig_ids") or [])]
                if new_ids and set(fs[i].get("lig_ids") or []) != set(fs[0].get("lig_ids") or []):
                    rest = "with bound " + _join(new_ids)
            phrase = f"{prefix}{rest}" if rest else (prefix + "additional structure")
        out[pdb] = phrase
    _tell_apart(out, present, titles)
    for p, _ in group:
        out.setdefault(p, "additional structure")
    return out


def _g_keys(fs: list[dict]):
    """How G proteins are compared within a study: 'G<sub>i1</sub>' is the same
    partner as 'G<sub>i</sub>'; and when the titles name one subtype ('Gq') but
    the chain names give another ('Gi', the same engineered chimera), they are
    one partner too, so neither is listed as a difference."""
    base = lambda x: re.sub(r"(<sub>[a-z]+)\d+(</sub>)", r"\1\2", x)
    alias: dict[str, str] = {}
    gs = [(f["g"][0], f.get("g_from")) for f in fs if f.get("g")]
    if len(gs) == len(fs) and not any("arrestin" in g for g, _ in gs):
        by_title = {base(g) for g, src in gs if src == "title"}
        by_chain = {base(g) for g, src in gs if src != "title"}
        if len(by_title) == 1 and len(by_chain) == 1 and by_title != by_chain:
            alias[next(iter(by_chain))] = next(iter(by_title))
    return lambda x: alias.get(base(x), base(x))


def _tell_apart(out: dict[str, str], present: list[tuple[str, dict]], titles: list[str]) -> None:
    """Structures of a study whose phrases came out the same although their PDB
    titles differ get the title words that set them apart from each other
    ('open state, 4-fold symmetrical' vs 'open state, 2-fold symmetrical')."""
    groups: dict[str, list[int]] = {}
    for i, (pdb, _) in enumerate(present):
        groups.setdefault(out[pdb], []).append(i)
    for phrase, idx in groups.items():
        tt = [titles[i] for i in idx]
        if len(idx) < 2 or len({_norm(t) for t in tt}) < 2:
            continue
        for n, i in enumerate(idx):
            extra = _distinct_title(tt, n, phrase if phrase != "additional structure" else "")
            if not extra:
                continue
            pdb = present[i][0]
            out[pdb] = phrase[:-len("additional structure")] + extra if phrase.endswith("additional structure") \
                else f"{phrase}, {extra}"


# ---------------------------------------------------------------- names

_COND = re.compile(
    r"(?:,\s+|\s+-\s+|\s*-\s*(?=(?:mini[- ]?)?G<sub>|(?:mini[- ]?)?G\s?protein|β-arrestin|&beta;-arrestin|beta-arrestin|"
    r"(?:mini[- ]?)?G[soqi]\b)|\s+|;\s*)"
    r"(?=with\b|bound\b|in complex\b|complexed\b|apo\b|in (?:the|an?)\b|in (?-i:[A-Z][A-Z0-9]{2,})\b|in (?:lipid|nanodisc|detergent|LMNG|DDM|GDN|"
    r"digitonin|amphipol|MSP|saposin|peptidisc|total|native|liposome|presence|absence)|in [a-z]+[- ]facing|"
    r"[A-Z]\d+[A-Z](?:/[A-Z]\d+[A-Z])* mutant|mutant\b|[\w-]+-(?:bound|free)\b|[\w-]+[- ]facing\b|"
    r"(?:open|closed|inactive|active|resting|desensiti[sz]ed|occluded|inhibited|intermediate)\b|pH\b|E\d\b|"
    r"state\b|form\b|(?:mini[- ]?)?G<sub>|(?:mini[- ]?)?(?-i:G[soqi]\d?)(?:\b|-)|G protein|β-arrestin|&beta;-arrestin|beta-arrestin|focused|local\b|"
    r"consensus|composite|full[- ]length|crystal|x-ray|cryo|structure\b)", re.I)


# Symbols that name a complex of several proteins (mpstruc's TIM22 / TIM23 / TOM / SAM / LH2
# complex families, photosystems and other machines), so '<SYMBOL> complex' keeps 'complex'.
COMPLEX_SYMBOL = re.compile(r"TIM\d+|TOM\d*|TOC\d*|TIC\d*|SAM\d*|LH\d+|PSI+|NDH\d*|EMC|OST|BAM|MCU|SEC\d*|"
                            r"TAT|OXA\d*|MAM|ERMES|MICOS|CBB3|SQR|FRD|ATP|NADH", re.I)


def base_name(name: str | None) -> str | None:
    """An mpstruc name without its condition:
    'C5a receptor (C5aR) - G<sub>i</sub> complex, with bound C5a' -> 'C5a receptor (C5aR)'.
    Commas inside brackets ('(MCT2, SLC16 family)') or words ('Inositol-1,4,5-')
    do not end the protein name."""
    if not name:
        return None
    s = re.sub(r"\s+", " ", name).strip()
    cut = len(s)
    for m in re.finditer(r",\s|;\s*", s):
        # An entity's ';' ('&alpha;', '&Delta;') does not end the name.
        if m[0][0] == ";" and re.search(r"&#?\w+$", s[:m.start()]):
            continue
        if _depth_at(s, m.start()) == 0:
            cut = m.start()
            break
    for m in _COND.finditer(s):
        if m.start() < cut and _depth_at(s, m.start()) == 0 and m.start() > 0:
            # '&quot; with ...': the ';' belongs to the entity.
            cut = m.start() + (s[m.start()] == ";" and bool(re.search(r"&#?\w+$", s[:m.start()])))
            break
    out = s[:cut]
    # '<protein> <SYMBOL> complex with <partner>' says '<protein> in complex with <partner>':
    # the 'complex' belongs to the condition, not to the protein's name ('Mas-related GPCR
    # (MRGPR) MRGPRX2 complex with PAMP-12', 'GPR43 free fatty-acid receptor 2 (FFAR2) complex
    # with bound acetic acid'). Only after a lone gene-like symbol: 'NHE1-CHP1 complex',
    # 'FtsE-FtsX complex', 'BamABCDE complex' and 'cytochrome bc1 complex' name a complex.
    # Symbols of multi-protein complexes keep it ('TIM22 complex with bound GGC1',
    # 'Translocase of outer mitochondrial membrane (TOM) complex with bound Tom22', 'LH2
    # complex', 'Photosystem I (PSI) complex'): COMPLEX_SYMBOL.
    if re.match(r"\s*(?:with|bound)\b", s[cut:], re.I):
        m = re.search(r"(?:^|\s)\(?([A-Z][A-Z0-9]{2,})\)?\s+complex$", out)
        if m and not COMPLEX_SYMBOL.fullmatch(m.group(1)):
            out = out[:m.end(1)] + (")" if out[m.end(1):m.end(1) + 1] == ")" else "")
    # Lower case only: 'Monoamine Oxidase A' keeps its 'A'. A word that only led into
    # the setting goes too ('RyR1 ryanodine receptor embedded in a lipid bilayer').
    out = re.sub(r"(?:\s+(?:in|with|and|of|at|from|by|for|to|the|a|an|embedded|reconstituted|incorporated|"
                 r"solubili[sz]ed|inserted|expressed|purified|captured|trapped|determined|bound))+$", "", out)
    out = out.strip(" ,-") if re.search(r"&#?\w+;$", out.strip(" ,-")) else out.strip(" ,;-")
    return out or name.strip()


def _depth_at(s: str, i: int) -> int:
    d = 0
    for ch in s[:i]:
        d += ch in "(["
        d -= ch in ")]"
    return max(d, 0)


def family_base(names: list[tuple[str | None, str | None]], cap: bool | None = None) -> str | None:
    """The protein name mpstruc uses most for a family, from (name, year)
    pairs of the entries that share the protein; ties go to the newest.
    Names that differ only in case or markup ('D3' / 'D<sub>3</sub>') count
    as one name, written in its most common spelling (PR #4 listed picking
    the newest spelling as a known gap)."""
    seen: dict[str, dict] = {}
    for name, year in names:
        b = base_name(name)
        if not b:
            continue
        rec = seen.setdefault(_norm(b), {"n": 0, "year": "", "spell": Counter(), "last": {}})
        rec["n"] += 1
        rec["year"] = max(rec["year"], year or "")
        rec["spell"][b] += 1
        rec["last"][b] = max(rec["last"].get(b, ""), year or "")
    if not seen:
        return None
    rec = max(seen.values(), key=lambda r: (r["n"], r["year"]))
    best = max(rec["spell"], key=lambda b: (rec["spell"][b], rec["last"][b]))
    # A family mpstruc writes in lower case keeps it ('gastric H<sup>+</sup>,K<sup>+</sup>-ATPase',
    # 'lipoprotein ... LolCDE') when most of its names do. Daughters (2020 on) of families whose
    # usual name is in lower case: keeping lower case once at least 60% of the family's names
    # start in lower case writes 100 of 117 in the right case, capitalising always 26 of 117
    # (naming lesson 3.9). The share is learned (naming_rules.json, lowercase_family.share).
    if cap is None:
        share = naming_rules.lowercase_share()
        lows = [bool(re.match(r"[a-z]", (n or "").strip())) for n, _ in names if n]
        cap = share is None or not lows or sum(lows) / len(lows) < share
    if re.match(r"[a-z]{4,}\b", best) and cap:
        return _cap(best)
    return best


# Words that do not make a protein name on their own.
_GENERIC = set("""protein proteins subunit subunits chain chains polypeptide domain family putative
uncharacterized transmembrane membrane complex fragment precursor probable isoform like""".split())
_EDGE = set("""of from the a an in with and bound by to at for on structure""".split())


def complex_name(title: str | None, mine: list[dict], known: list[str] = ()) -> str | None:
    """The name of a complex of several proteins, as its PDB title writes it: the
    longest title phrase that enough of its chains' names contain ('Toxoplasma gondii
    cytochrome c oxidase from the respiratory supercomplex III2-IV', with chains
    'Cytochrome c oxidase subunit 3', 'Cytochrome c oxidase polypeptide II', ... ->
    'cytochrome c oxidase'). None unless at least two chains and a third of them
    share it. When an mpstruc name in `known` (the subfamily's parents) is the same
    phrase, its spelling is used ('Cytochrome C Oxidase')."""
    names = list(dict.fromkeys(_desc(e).lower() for e in mine if _desc(e)))
    words = re.findall(r"[A-Za-z0-9][\w()'+-]*", title or "")
    best = None
    for n in range(min(6, len(words)), 1, -1):  # one word ('Flagellar', 'ATP') is not a name
        for i in range(len(words) - n + 1):
            ws = words[i:i + n]
            if ws[0].lower() in _EDGE or ws[-1].lower() in _EDGE:
                continue
            if len(ws[-1]) == 1 and ws[-1] != "I":  # 'cytochrome c' of 'cytochrome c reductase'
                continue
            if not any(w.lower() not in _GENERIC and w.lower() not in _EDGE and len(w) > 2 for w in ws):
                continue
            phrase = " ".join(ws)
            pat = re.compile(r"(?<![\w-])" + re.escape(phrase.lower()) + r"(?![\w-])")
            hits = sum(bool(pat.search(x)) for x in names)
            if hits >= 2 and 3 * hits >= len(names) and (best is None or (n, hits) > (best[1], best[0])):
                best = (hits, n, phrase)
    if not best:
        return None
    phrase = best[2]
    for k in known:
        b = base_name(k)
        if b and _norm(re.sub(r"<[^>]+>", "", b)) == _norm(phrase):
            return b
    return _cap(phrase)


_TITLE_LEAD = re.compile(
    r"^(?:the\s+)?(?:(?:cryo-?em|cryoem|crystal|x-ray|in situ|high-resolution|composite|consensus|"
    r"atomic|near-atomic|single-particle)\s+)*(?:structures?|maps?|models?|reconstructions?|coordinates?)\s+of\s+"
    r"(?:the\s+|an?\s+)?", re.I)
_TITLE_CUT = re.compile(r"\s+(?:from|in complex with|complexed with|with|without|bound|in|at|on|by|during|"
                        r"reveals?|captured|solved|determined|co-?purified|purified|isolated|reconstituted|attached|tethered|"
                        r"solubili[sz]ed)\b|\s*[,;(]|\s+:|:\s|\s+-\s+", re.I)
COMPLEX_WORD = re.compile(r"\b(?:complex|supercomplex|super-complex|system|apparatus|machinery|synthase|"
                          r"photosystem|respirasome|translocon|holo-?enzyme|PSI|PSII)\b", re.I)
# Leading words that describe the sample, not the protein ('In situ', 'Wild-type', 'human').
_TITLE_SAMPLE = re.compile(r"^(?:in situ|human|mouse|rat|bovine|porcine|yeast|bacterial|mammalian|native|endogenous|"
                           r"full-length|intact|wild-?type|wt|apo|the)\s+", re.I)
# A phrase that ends in one of these is a topic, not a name ('... related protein structures',
# 'Lipid droplet biogenesis').
_TITLE_TOPIC = re.compile(r"\b(?:structures|biogenesis|formation|assembly pathway|function|transport|"
                          r"trafficking|signal(?:l)?ing|activation|inhibition|maturation)$", re.I)
# What follows these in the title is a partner of the complex ('X in complex with Y', 'X complex with Y').
_TITLE_PARTNER = re.compile(r"\b(?:in complex with|complexed with|complex with|bound to|together with)\s+"
                            r"(?:the\s+|an?\s+)?(?P<partner>[^,;()]+)", re.I)


def _strip_organism(t: str, species: str | None) -> str:
    """'Escherichia coli X', 'E coli X', 'E. coli X', 'Thermus termophillus X' (misspelt epithet after
    the genus) and the PDB's genus written differently ('Mycobacterium abscessus' for
    'Mycobacteroides abscessus') -> 'X'."""
    ws = re.findall(r"[A-Za-z]+", species or "")
    if len(ws) < 1:
        return t
    genus, epithet = ws[0], (ws[1] if len(ws) > 1 else None)
    g = rf"(?:{re.escape(genus)}|{re.escape(genus[0])}\.?|[A-Z][a-z]+(?=\s+{re.escape(epithet)}\b))" if epithet \
        else re.escape(genus)
    m = re.match(rf"^{g}(?:\s+(?P<ep>[a-z][a-z-]+))?\s+(?=\S)", t)
    if not m:
        return t
    rest = t[m.end():]
    ep = m.group("ep")
    if ep and epithet and ep != epithet:
        import difflib
        if difflib.SequenceMatcher(None, ep, epithet).ratio() < 0.75:   # not a misspelling of it
            return t if not re.match(rf"^{re.escape(genus)}\s", t) else t[len(genus):].lstrip()
    return rest if (ep or m.group(0).strip() == genus) else t


def title_complex_name(title: str | None, mine: list[dict], species: str | None = None) -> str | None:
    """The name of a complex of several different proteins as its PDB title gives it, the way
    curators name such entries ('Structure of cytosol-open ABCD4-LMBD1' -> 'ABCD4-LMBD1',
    'Cryo-EM structure of Chlamydomonas reinhardtii chloroplast F1Fo-ATP synthase' -> 'Chloroplast
    F1Fo-ATP synthase'): the method lead-in, the organism, sample words ('In situ', 'Wild-type'),
    a leading state ('Open conformation ...': the state goes to the condition) and everything
    from the first condition ('from', 'with', 'in', '(' ...) on are dropped. None unless what is
    left names the proteins (shares a word or gene with their chains) or a complex ('... complex',
    'PSI-LHCI supercomplex'), and None when the cut drops a partner the chains name ('X in complex
    with Y'): the chains' names then keep it."""
    full = _TITLE_LEAD.sub("", (title or "").strip())
    t = full
    for _ in range(4):
        before = t
        t = re.sub(r"^(?:[\w-]+\s+)?(?:state|form|conformation)\s+of\s+(?:the\s+)?", "", t, flags=re.I)  # 'apo state of X'
        t = re.sub(rf"^(?:{STATE_ADJ})\s+(?:state|form|conformation)\s+", "", t, flags=re.I)  # 'Open conformation X'
        t = _TITLE_SAMPLE.sub("", t)
        t = _strip_organism(t, species)
        if t == before:
            break
    m = _TITLE_CUT.search(t)
    t = t[:m.start()] if m else t
    t = t.strip(" .")
    t = re.sub(r"^(?:human|mouse|rat|bovine|porcine|yeast|bacterial|mammalian|native|endogenous|full-length|"
               r"intact|wild-type)\s+", "", t, flags=re.I)
    t = re.sub(rf"^(?:{STATE_ADJ}|[\w]+-(?:open|closed|facing|bound|free|locked))\s+", "", t, flags=re.I).strip(" .-")
    if not t or len(t) > 60 or len(t.split()) > 6 or any(len(w) > 30 and w.isalpha() for w in t.split()) or \
            not set(re.findall(r"[a-z0-9]+", t.lower())) - _GENERIC - _EDGE:
        return None   # a run-together typo ('Candida aurisglycosyl...') is no name
    # A sentence ('Structural basis of ...', 'Insights into ...'), a topic or a title in capitals is no name.
    if re.match(r"(?:structural|molecular|mechanistic)\s+(?:basis|insights?|mechanism|snapshots?)|mechanisms?\b|"
                r"insights?\b|snapshots?\b|how\b|why\b|structures?\b|conformations?\b|states?\b", t, re.I) \
            or re.search(r"\b(?:catalysis|reveals?|basis|mechanism|dynamics|recognition|regulation)\b", t, re.I) \
            or _TITLE_TOPIC.search(t) \
            or len(re.findall(r"\b[A-Z]{5,}\b", t)) >= 2:
        return None
    # A state or ligand word ends the name ('X betaine-bound open state' -> 'X').
    m = re.search(rf"\s+(?:[\w-]+-(?:bound|free|open|closed|facing|locked)|(?:{STATE_ADJ})\s+(?:state|form|conformation))\b",
                  t, re.I)
    if m:
        t = t[:m.start()].strip(" .-")
    if not t:
        return None
    own = {w.lower() for e in mine for w in re.findall(r"[A-Za-z0-9]{3,}", _desc(e) + " " + " ".join(_genes(e)))}
    own -= {"protein", "subunit", "chain", "domain", "family", "uncharacterized", "putative", "probable", "the", "and"}
    words = {w.lower() for w in re.findall(r"[A-Za-z0-9]{3,}", t)}
    genes = {g.lower() for e in mine for g in _genes(e)}
    if not (words & own or COMPLEX_WORD.search(t) or any(g in t.lower() for g in genes if len(g) >= 3)):
        return None
    # A partner the title names after the cut, and one of the chains is ('... in complex with the
    # LHC-like protein HliD', 'TamA complex with TamB'): the phrase would lose it.
    for pm in _TITLE_PARTNER.finditer(full):
        pw = {w.lower() for w in re.findall(r"[A-Za-z0-9]{3,}", pm.group("partner"))} - _GENERIC - _EDGE
        if pw & (own | genes) and not pw & words:
            return None
    return t if re.match(r"[a-z]+\d", t) else _cap(t)   # 'p24 complex' keeps its lower-case gene


def pdb_name(mine: list[dict], title: str | None = None) -> str | None:
    """Protein name from the PDB entity names, mpstruc-style: 'SLC16A7
    Monocarboxylate transporter 2' (gene symbol first when the name does not
    already contain it).

    With `title` (the PDB title), the gene symbol goes first only when the title
    itself uses it: mpstruc's name holds the gene in 201 of 209 entries whose
    title has it, but in only 111 of 684 whose title does not (they use the
    title's short name, 'Kir7.1', 'GlyT2', instead)."""
    names = []
    for e in mine:
        if SEQUENCE.fullmatch(_desc(e).upper()):
            continue  # a bare residue sequence is not a protein name
        d = _clean_name(_desc(e))
        # 'Calcium-transporting ATPase 8, plasma membrane-type' -> 'Calcium-transporting ATPase 8'
        d = re.sub(r",\s+(?=[a-z])[^,]*$", "", d)
        if d and d not in names:
            names.append(d)
    if not names:
        return None
    name = " / ".join(names[:2])
    # PDB charges as mpstruc writes them: 'H(+)/Cl(-) exchange' -> 'H<sup>+</sup>/Cl<sup>-</sup> exchange'
    name = re.sub(r"\b([A-Z][a-z]?)\((\d?[+-])\)", r"\1<sup>\2</sup>", name)
    # The gene symbol only goes before a single protein name, never before a list of fused parts.
    # When the PDB lists a fusion tag's gene first (cybC for BRIL, GFP), no gene is added, as
    # before the tag was dropped from the name: the protein's own gene would then go before
    # receptor names the PDB already spells out ('HTR1A 5-hydroxytryptamine receptor 1A'),
    # which curators do not write, and it scored no better against their names.
    genes = _genes(mine[0]) if len(names) == 1 and ", " not in name else []
    gene = genes[0] if genes and genes[0].lower() not in FUSION_TAG_GENES else None
    if title and len(names) == 1 and SYSTEMATIC.search(name):
        short = _title_short_name(title)
        if short:
            # A systematic entity name ('Potassium channel subfamily K member 6', 'Probable
            # G-protein coupled receptor 75') is never mpstruc's name (copied 1 of 72): the
            # title's short name with the entity's class noun, the gene as an alias.
            nouns = re.findall(r"\b(receptor|channel|transporter|exchanger|pump|protein|[a-z]{4,}ase)s?\b", name, re.I)
            noun = nouns[-1].lower() if nouns else ""
            noun = "" if not noun or noun in short.lower() else f" {noun}"
            alias = f" ({gene.upper()})" if gene and _norm(gene) != _norm(short) and \
                re.fullmatch(r"[A-Za-z][A-Za-z0-9-]{1,9}", gene) else ""
            return f"{short}{noun}{alias}"
    if gene and re.fullmatch(r"[A-Za-z][A-Za-z0-9-]{1,9}", gene) and re.search(r"\d|^[A-Z]{3,}$", gene) \
            and not re.fullmatch(r"[A-Z]{1,4}\d{3,}\w*|[a-z]{2,}\d{3,}\w*", gene) \
            and not any(_norm(g) in _norm(name).split() for g in genes):
        # Curators write gene symbols in capitals, also for mouse and rat genes
        # ('Trpm5' -> 'TRPM5', as in the approved checklist rows).
        if re.fullmatch(r"[A-Z][a-z]{2,}\d+[a-z]?\d*", gene):
            gene = gene.upper()
        if title is not None:
            gene = _title_symbol(gene, title)
        if gene:
            name = f"{gene} {name}"
    return _cap(name)


# UniProt/PDB names in a systematic form, which mpstruc rewrites (pdb_name).
SYSTEMATIC = re.compile(r"\bmember \d|\bsubfamily\b|^probable |^putative |^uncharacteri[sz]ed|^transmembrane protein \d|"
                        r"family protein\b|domain-containing protein|^g-protein coupled receptor \d", re.I)
_NOT_SHORT = re.compile(r"^(?:cryo-?em|em|x-ray|xfel|gpcr|bril|fab\w*|nb\d*|scfv\d*|mb\d+|dna|rna|atp|adp|gtp|gdp|"
                        r"(?:mini-?)?g[soqi]?\d*|g\d+|apo|wt|[A-Z][a-z]?\d?[+-]|pH\d.*|\d.*|[ivx]+)$", re.I)


def _title_short_name(title: str) -> str | None:
    """The first short protein name in a PDB title: a word with a digit or two capitals
    ('TWIK-2', 'V1aR', 'TMEM164', 'GPR75'), not a method, G protein, helper, ion or point
    mutation; of a compound 'ADGRG6-Gs' or 'TMEM164-substrate' its first part."""
    for m in re.finditer(r"[A-Za-z0-9][\w.+-]*[\w+]|[A-Za-z0-9]", title or ""):
        w = m[0].strip(".-")
        before, after = title[:m.start()].lower().split()[-1:], title[m.end():].lower().split()[:1]
        if before in (["with"], ["bound"], ["to"], ["and"]) or after in (["bound"], ["-bound"]) or \
                re.match(r"-bound", title[m.end():], re.I) or "_" in w or \
                re.search(r"-(?:bound|free|loaded|treated|activated)$", w, re.I):
            continue  # a ligand ('AZD-3 bound', 'with QO-58') or a depositor's map code ('Wza_C1')
        parts = w.split("-")
        if len(parts) > 1 and re.match(r"[A-Za-z]", parts[1]) and (re.search(r"\d", parts[0]) or
                                                                    sum(c.isupper() for c in parts[0]) >= 2):
            w = parts[0]  # 'ADGRG6-Gs', 'Nav1.5-E1784K'; 'TWIK-2' stays whole
        if len(w) < 3 or len(w) > 12 or _NOT_SHORT.match(w) or MUTATION.fullmatch(w) or _is_antibody(w) or \
                ("-" in w and not re.search(r"\d", w)):  # 'Pore-Forming' is Title Case, not a name
            continue
        if re.search(r"\d", w) and re.search(r"[A-Za-z]{2}", w) or sum(c.isupper() for c in w) >= 2 and \
                not w.isupper() or re.fullmatch(r"[A-Z]{3,}\d+[A-Z]?\d*", w):
            return w
    return None


def _title_symbol(gene: str, title: str) -> str | None:
    """The short name to put before a new protein's name, as the PDB title gives it.

    The gene symbol as the title spells it, also after a species prefix
    ('AtDiT1' -> 'DiT1' for gene DIT1); else a symbol the title gives in brackets
    ('(Kir7.1)' for KCNJ13: mpstruc uses the title's short name, 78% in families
    with a common nomenclature); else the gene itself."""
    pat = re.escape(gene).replace(r"\-", "[-.]")  # 'DIT2-1' is 'DiT2.1' in the title
    m = re.search(rf"(?<![A-Za-z0-9])(?:[A-Z][a-z]|[a-z])?({pat})(?![A-Za-z0-9])", title, re.I)
    if m:
        return m.group(1) if re.search(r"[A-Z]", m.group(1)) else gene
    b = re.search(r"\(([A-Za-z][A-Za-z-]*\d[\w.]*)\)", title)
    if b and len(b.group(1)) <= 10 and not MUTATION.fullmatch(b.group(1)):  # '(R477S)' is a mutant, not a name
        return b.group(1)
    # Without either, the gene stays: dropping it lowered name token F1 on the guard
    # (0.676 -> 0.674), as mpstruc often names the gene as an alias ('(SLC12A3)').
    return gene


def name_condition(det: dict, core: set[str], aliases: list[str] = (), notes: list | None = None) -> str:
    """The lead structure's own condition as it goes into its mpstruc name:
    ' - G<sub>s</sub> complex with bound X', ' in complex with Y', ', apo form'.
    Partners and ligands are named only when the PDB title names them or
    they are drugs/substrates; complex subunits and cofactors are not."""
    f = facets(det, core, use_entity_mutations=False, aliases=aliases)
    if notes is not None:
        notes.extend(f.get("ligandNotes") or [])
    named = f.get("named", set())
    title = _title(det)
    bits = ""
    # The setting follows the protein directly ('X in nanodiscs, apo form', 'X in nanodiscs
    # with bound Y'): 87 of 109 settings in official names of 2023 on (and the approved
    # checklist rows) are attached with a space and most come before the rest.
    if f.get("env"):
        env = [x if x.startswith("in ") else f"in {x}" for x in f["env"]]
        if naming_rules.on("nanodisc_number") and re.search(r"\bnanodisc\b", title, re.I) and \
                not re.search(r"\bnanodiscs\b", title, re.I):
            # The title's own number (naming lesson 3.12): 'nanodisc' titles are written 'in
            # nanodisc' in official names 42 of 51 times.
            env = [re.sub(r"\bnanodiscs\b", "nanodisc", x) for x in env]
        bits += " " + " and ".join(env)
    if f.get("mut"):
        bits += ", " + _mut_phrase(f["mut"])
    if f.get("g"):
        bits += f" - {f['g'][0]} complex"
    cplx = [x for x in f.get("cplx", []) if x in named]
    if naming_rules.on("calmodulin") and "calmodulin" in f.get("cplx", []) and "calmodulin" not in cplx and \
            not any(naming_rules.CAM_TITLE.search(a or "") for a in aliases):  # 'SK channel calmodulin complex'
        # A calmodulin chain the title names by its abbreviation ('KCNQ2-CaM'): official names
        # name calmodulin whenever the title does (naming lesson 3.10), spelled as the title has it.
        m = naming_rules.CAM_TITLE.search(title)
        if m:
            cplx.append("CaM" if m[0] == "CaM" else "calmodulin")
    if naming_rules.on("antibody") and f.get("ab") and not f.get("g"):
        # An antibody the title names with its clone, not a routine helper (Nb35, scFv16, anti-BRIL
        # Fab), in a structure without a G protein or arrestin (naming lesson 3.11). Not a megabody:
        # official names give one 4 times in 10 (lesson 6).
        cplx += [_antibody_label(x) for x in f["ab"] if _antibody_label(x) not in cplx
                 and not re.match(r"megabody|mb[-\s]?\d", x, re.I)]
    if cplx:
        bits += " in complex with " + _join(cplx)
    if f.get("bound"):
        bound = f["bound"]
        if naming_rules.on("ligand_role"):
            # The ligand's role as the title gives it ('agonist SIM1', 'antagonist S5A1'): kept in
            # official names 46 of 67 times the title has it (naming lesson 3.14).
            bound = [f"{r} {x}" if (r := naming_rules.role_of(x, title)) else x for x in bound]
        bits += " with bound " + _join(bound)
    tail = []
    if f.get("apo") and not f.get("bound"):
        tail.append(f.get("apo_noun") or "apo form" if f["apo"][0] == "apo" else f["apo"][0])
    tail += f.get("ph", []) + _states(f.get("state", []))
    # 'class 2' stays in the name (11 of 11 titles that give one; lines 94 of 102).
    tail += [c for c in f.get("cls", []) if re.fullmatch(r"class \S+", c)]
    # A local / focused refinement or consensus map stays in the name, last (naming lesson 3.13).
    tail += [x for x in _refinement(f.get("cls", [])) if x not in tail]
    if tail:
        bits += ", " + ", ".join(tail)
    return bits


def _antibody_label(said: str) -> str:
    """'Nb25' -> 'nanobody Nb25', 'Mb25' -> 'megabody Mb25', 'Sb1' -> 'sybody Sb1' (as official names
    write a bare clone code); a label that already says what it is ('Fab175', 'UIC2 Fab') stays."""
    for code, word in (("Nb", "nanobody"), ("Mb", "megabody"), ("Sb", "sybody")):
        if re.fullmatch(rf"{code}[-\s]?\w*\d\w*", said, re.I):
            return f"{word} {code}{said[2:].lstrip('- ')}"
    return said


def _refinement(cls: list[str]) -> list[str]:
    out = []
    for c in cls:
        if re.match(r"local", c) and naming_rules.on("refinement"):
            out.append("local refinement")
        elif re.match(r"focus", c) and naming_rules.on("refinement"):
            out.append("focused refinement")
        elif re.match(r"consensus", c) and naming_rules.on("consensus"):
            out.append(c)
    return list(dict.fromkeys(out))


def family_wording(cond: str, family_names: list[tuple[str | None, str | None]]) -> str:
    """Write the condition the way the protein's mpstruc entries already do: curators keep
    a family's wording ('apo state' in one family, 'apo form' in another; 'inward-open
    conformation' vs '... state'). Only a wording the family uses more often than the
    draft's is taken; with no family the draft's wording stays."""
    if not cond or not family_names:
        return cond
    text = " | ".join(re.sub(r"<[^>]+>", "", n or "").lower() for n, _ in family_names)
    def n(p: str) -> int:
        return len(re.findall(p, text))
    if "apo form" in cond and n(r"\bapo state\b") > n(r"\bapo form\b"):
        cond = cond.replace("apo form", "apo state")
    def noun(m: re.Match) -> str:
        adj = re.escape(m.group(1).lower())
        if n(rf"\b{adj} conformation\b") > n(rf"\b{adj} state\b"):
            return f"{m.group(1)} conformation"
        return m.group(0)
    return re.sub(r"\b((?:inward|outward|cytoplasmic|periplasmic|extracellular|intracellular|lumen|cytosol)"
                  r"[- ](?:open|facing|closed|occluded))(?: state)\b", noun, cond)


# ---------------------------------------------------------------- designed fusion partners

# How official mpstruc names a membrane protein fused to a partner (python -m
# mpstruc.fusion_names, reports/fusion_names.md: 243 fused entries among the 2,144 official
# entries with cached PDB details, about half of official mpstruc; outside that sample a few
# do name one - 4U14 dsT4L, 6LI1 flavodoxin, 9M88 PGS): routine partners are rarely named - BRIL 5 of 124
# (those name the construct itself: a modified BRIL, BRIL replacing a loop), T4 lysozyme 0 of
# 50, GFP-like 0 of 26, PGS 0 of 12, LgBiT 0 of 10, xylanase / sialidase / endoglucanase 0 of
# 6, MBP 0 of 5, rubredoxin 0 of 5, flavodoxin 0 of 3 - while the one designed fiducial fused
# to a receptor (21TY, ARK1) is named: '<protein> - ARK1 (artificially designed fiducial
# marker) complex ...'. No name gives an insertion site (0 of 243). So only a designed
# partner of no UniProt entry, in a structure whose paper is about it, is named. The
# '(designed fiducial protein)' wording is this tool's own, not 21TY's nor the curators'
# ('de novo-designed α-helical fiducial protein'): the user is to choose it.
ROUTINE_PARTNER = re.compile(
    r"bril|b562|cytochrome|t4\s*l|lysozyme|endolysin|gfp|fluorescent|neon|venus|cherry|bit$|lgbit|hibit|smbit|nanoluc|"
    r"luciferase|luc$|pgs\d*$|glycogen|rubredoxin|flavodoxin|xylanase|sialidase|endoglucanase|thioredoxin|trx|maltose|mbp|"
    r"sumo|myoglobin|darpin|halo|snap|flag|strep|his\d*|tag|fab|scfv|nb\d*|nanobody|mini|gs|gi|gq|go", re.I)
PARTNER_IN_DESC = (
    re.compile(r"[A-Za-z0-9)]-([A-Z][A-Za-z0-9]{1,7})\s+(?:fusion|chimera)\b", re.I),
    re.compile(r"\bfused\s+(?:to|with)\s+(?:an?\s+|the\s+)?(?:de\s+novo[- ]designed\s+|designed\s+|computationally designed\s+)?"
               r"([A-Z][A-Za-z0-9]{1,7})\b", re.I),
)
DESIGNED = re.compile(r"\bdesign|de novo|fiducial", re.I)
MIN_INSERT = 50  # residues of a chain aligned to no UniProt entry that make a fused partner


def fusion_insert(align: dict[str, list], length: int | None, tm: list[list[int]], acc: str) -> tuple[int, str | None] | None:
    """The largest stretch of a chain that no UniProt entry covers (a fused partner), as
    (its length, where it sits in `acc`'s membrane topology): 'N-terminal' before the
    first membrane segment, 'C-terminal' after the last, and for a 7-TM receptor the loop
    between two segments ('ICL3' between the fifth and the sixth, 'ICL2' between the third
    and the fourth, 'ECL2' between the fourth and the fifth); None elsewhere (a membrane
    protein of another topology, a position inside a segment) or without a topology. None when no stretch
    of MIN_INSERT residues is uncovered.
    align: {accession: [[entity_start, uniprot_start, length], ...]} (rcsb.entry_chains /
    membrane.checked_coverage); length: the chain's length."""
    regions = sorted(r for r in align.get(acc) or [] if r[2] >= 15)  # a few residues matched by chance are noise
    if not regions:
        return None
    covered = {r[0] + j for rs in align.values() for r in rs if r[2] >= 15 for j in range(r[2])}
    best = None

    def gap(first: int, last: int, pos: float) -> None:
        nonlocal best
        n = sum(1 for i in range(first, last + 1) if i not in covered)
        if n >= MIN_INSERT and (best is None or n > best[0]):
            best = (n, pos)
    gap(1, regions[0][0] - 1, regions[0][1] - 0.5)
    for a, b in zip(regions, regions[1:]):
        gap(a[0] + a[2], b[0] - 1, a[1] + a[2] - 0.5)
    if length:
        gap(regions[-1][0] + regions[-1][2], length, regions[-1][1] + regions[-1][2] - 0.5)
    if not best:
        return None
    n, pos = best
    tm = sorted(tm or [])
    site = None
    if tm:
        if pos < tm[0][0]:
            site = "N-terminal"
        elif pos > tm[-1][1]:
            site = "C-terminal"
        elif len(tm) == 7:
            # A 7-TM receptor (N-terminus outside): the loop after TM k is intracellular
            # loop (k+1)/2 for odd k, extracellular loop k/2 for even k. A position inside a
            # segment (an insertion that replaced part of it) gives no site.
            k = next((i + 1 for i in range(6) if tm[i][1] - 3 <= pos <= tm[i + 1][0] + 3), None)
            if k:
                site = f"ICL{(k + 1) // 2}" if k % 2 else f"ECL{k // 2}"
    return n, site


def fusion_partner(det: dict, core: set[str], coverage: list | None, tm: dict[str, list] | None,
                   own: str = "") -> dict | None:
    """A designed partner fused to the protein, as curators name it, or None.

    {"label": 'BROL', "about": 'designed fiducial protein', "site": 'ICL3' or None}: the
    protein's chain carries MIN_INSERT or more residues of no UniProt entry (coverage:
    membrane.checked_coverage of the entry, one item per polymer entity), its PDB name
    names that partner ('MRGPRX2-BROL Fusion', 'GIPR fused to BREL'), the partner is no
    routine helper (BRIL, T4 lysozyme, GFP, PGS, LgBiT, xylanase: rarely named, see
    ROUTINE_PARTNER), and the entry says it is designed (a fiducial, de novo) in the
    chain's name, the PDB title or the paper's title. own: the protein's names ('|'-joined)."""
    if not det or not coverage:
        return None
    tm = tm or {}
    cit = det.get("rcsb_primary_citation") or {}
    words = " ".join([_title(det), cit.get("title") or ""])
    own_n = {_norm(a) for a in own.split("|") if a}  # (its PDB name may hold the partner: not word by word)
    for item in coverage:
        align = item.get("align") or {}
        accs = [a for a in align if a in core and len(tm.get(a) or []) >= 2]
        if not accs:
            continue
        ent = next((e for e in _protein_entities(det) if set(accs) & _uniprots(e)), None)
        if not ent:
            continue
        desc = _desc(ent)
        label = None
        for pat in PARTNER_IN_DESC:
            for m in pat.finditer(desc):
                tok = m.group(1)
                if not ROUTINE_PARTNER.fullmatch(tok) and not ROUTINE_PARTNER.match(tok) and _norm(tok) not in own_n \
                        and not any(tok.lower() == g.lower() for g in _genes(ent)):
                    label = tok
                    break
            if label:
                break
        if not label or not DESIGNED.search(desc + " " + words):
            continue
        ins = fusion_insert(align, _length(ent) or len(item.get("seq") or "") or None, tm.get(accs[0]) or [], accs[0])
        if not ins:
            continue
        text = f"{desc} {words}"
        about = ("de novo-designed" if re.search(r"de novo", text, re.I) else
                 "designed" if re.search(r"\bdesign", text, re.I) else "")
        noun = "fiducial protein" if re.search(r"fiducial", text, re.I) else "fusion protein"
        return {"label": label, "about": f"{about} {noun}".strip(), "site": ins[1]}
    return None


def fusion_phrase(f: dict | None) -> str:
    """' - BROL (designed fiducial protein) ICL3 fusion' (the site only when it is known)."""
    if not f:
        return ""
    return f" - {f['label']} ({f['about']}){' ' + f['site'] if f.get('site') else ''} fusion"


# ---------------------------------------------------------------- the draft

def _line(phrase: str, res: float | None, pdb: str) -> str:
    """A related line. When nothing but the dataset differs, mpstruc gives just the
    resolution ('2.80 &Aring;: 9ABC'); it never writes 'additional structure' (0 of
    4503 lines since 2020)."""
    r = f"{res:.2f} &Aring;" if res else ""
    if phrase == "additional structure" and r:
        return f"{r}: {pdb}"
    if phrase.endswith(": additional structure"):
        # Only the method differs: mpstruc writes 'x-ray structure, 2.70 &Aring;: 7ZL9' (7 of 7 such lines).
        return f"{_mp(phrase[:-len(': additional structure')])} structure{', ' + r if r else ''}: {pdb}"
    return f"{_mp(phrase)}{', ' + r if r else ''}: {pdb}"


def _host(mine: list[dict]) -> str | None:
    """'expressed in' as mpstruc writes it, from the first core entity with a host.

    Blank when the protein was made in its own organism (the PDB host is the source
    species: E. coli in E. coli, yeast in yeast, Thermus in Thermus): mpstruc leaves it
    blank in 126 of 141 such entries since 2015. A cell line of the source organism is the
    exception: human proteins made in human cells keep 'HEK293 cells' as mpstruc writes it
    (364 of 379 filled; the site owner's choice)."""
    for e in mine:
        hs = [o.get("ncbi_scientific_name") for o in e.get("rcsb_entity_host_organism") or []
              if o.get("ncbi_scientific_name")]
        if not hs:
            continue
        srcs = [o.get("ncbi_scientific_name") for o in e.get("rcsb_entity_source_organism") or []
                if o.get("ncbi_scientific_name")]
        written = template_rules.host_written(hs[0])
        if srcs and template_rules.same_species(hs[0], srcs[0]) and not template_rules.is_cell_line(written):
            return None
        return written
    return None


def host_for(species: str | None, host: str | None) -> str | None:
    """The written host, or None when it is the species the listing names (any strain or
    abbreviation of it): 'expressed in' is left out then. A cell line ('HEK293 cells') is
    kept even when it comes from that species, as mpstruc writes it."""
    if not host or (species and template_rules.same_species(host, species)
                    and not template_rules.is_cell_line(host)):
        return None
    return host


TAG_PART = re.compile(r"lgbit|hibit|smbit|\btag$|^synthetic construct$", re.I)


def _soluble_parts(e: dict) -> set[str]:
    """Normalised UniProt names of the soluble (no TM segment) proteins fused into an entity
    that also holds a membrane protein: the carriers of a chimera (a xylanase, sialidase or
    GFP fragment as well as BRIL and T4L)."""
    us = list((e.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or [])
    if len(us) < 2:
        return set()
    try:
        feats, ents = uniprot.membrane_features(us), uniprot.entries(us)
    except Exception:
        return set()
    tm = {u for u in us if (feats.get(u) or {}).get("tm")}
    if not tm:
        return set()
    return {_part_key((ents.get(u) or {}).get("name") or "") for u in us if u not in tm and ents.get(u)} - {""}


def _part_key(s: str) -> str:
    return re.sub(r"\(fragment\)|[^a-z0-9]", "", (s or "").lower())


def _species(mine: list[dict], everything: list[dict] = ()) -> str | None:
    """The organism of the target protein, never of a fusion part: for a chimera
    ('Soluble cytochrome b562,Proto-oncogene Mas,LgBiT tag', organisms E. coli, human,
    synthetic) the name parts are matched with the source organisms and carrier parts
    skipped: fusion tags, and the soluble UniProt proteins fused to a membrane one
    ('Endo-1,4-beta-xylanase,GPR139'; a comma between digits is a chemical locant, not a
    part break). If parts and organisms do not pair up, the most frequent non-tag organism,
    a tie broken by the organisms of all the structure's protein entities (`everything`).
    On mpstruc entries since 2015 with a multi-organism entity: 48 + 15 fixed, 0 broken."""
    for e in mine:
        orgs = [o.get("ncbi_scientific_name") for o in e.get("rcsb_entity_source_organism") or []
                if o.get("ncbi_scientific_name")]
        parts = [x.strip() for x in re.split(r"(?<=\D),|,(?=\D)", _desc(e))]
        if len(orgs) > 1 and len(parts) == len(orgs):
            soluble = _soluble_parts(e)
            for part, org in zip(parts, orgs):
                if FUSION_NAME.match(part) or BRIL_IN_NAME.fullmatch(part) or TAG_PART.search(part) \
                        or TAG_PART.search(org) or _part_key(part) in soluble:
                    continue
                return org
        real = [o for o in orgs if not TAG_PART.search(o)] or orgs
        if real:
            key = lambda o: " ".join(o.split()[:2]).lower()
            c = Counter(key(o) for o in real)
            tied = [o for o in real if c[key(o)] == max(c.values())]
            if len({key(o) for o in tied}) > 1 and everything:
                w = Counter(key(o.get("ncbi_scientific_name") or "") for x in everything
                            for o in x.get("rcsb_entity_source_organism") or [])
                best = max(w[key(o)] for o in tied)
                tied = [o for o in tied if w[key(o)] == best]
            return tied[0]
    return None


def build(det: dict | None, core: set[str], related: list[tuple[str, dict | None]] = (),
          context: dict | None = None) -> dict | None:
    """Draft mpstruc fields for one structure.

    `related` lists (pdb, details) of structures from the same study that are
    suggested as its related entries; each becomes a description line naming
    only what differs ('pH 6.0, deactive state, 3.10 &Aring;: 9R13').

    `context` (optional) carries what mpstruc already holds:
      family_names  [(name, year)] of mpstruc entries with the same protein:
                    their protein name is reused instead of the PDB's;
      subgroup_names  names of the parents in the suggested subfamily: a
                    complex named from its title takes their spelling;
      group         [(pdb, details)] of the entry this one would be listed
                    under and its related structures: used to write
                    `relatedLine`, the line to add to that entry;
      coverage, tm  the entry's chains against UniProt (membrane.checked_coverage)
                    and {accession: membrane segments}: a designed fusion partner
                    and its insertion site are named from them (fusion_partner).
    Text fields are mpstruc raw markup (entities escaped; <br />, <sub>,
    <sup> allowed).
    """
    if not det:
        return None
    context = context or {}
    ents = _protein_entities(det)
    mine = [e for e in ents if _uniprots(e) & core]
    mine = mine or [e for e in ents if not _is_antibody(_desc(e))] or ents
    orgs = [o for e in mine for o in e.get("rcsb_entity_source_organism") or []]
    hosts = [o.get("ncbi_scientific_name") for e in mine for o in e.get("rcsb_entity_host_organism") or []]
    species = _species(mine, _protein_entities(det))
    lineage = {l.get("name") for o in orgs for l in o.get("taxonomy_lineage") or []}
    domain = next((d for d in DOMAINS if d in lineage), None)
    res = _res(det)

    fam = family_base(context.get("family_names") or [])
    base = fam or pdb_name(mine, (det.get("struct") or {}).get("title") or "")
    # A complex of several proteins (or chains with only generic names) goes by the
    # complex's name in the title, not its first two chains ('Transmembrane protein /
    # Cg8 family protein' for 9I4Y, a cytochrome c oxidase).
    named = list(dict.fromkeys(_desc(e) for e in mine if _desc(e)))
    plain = base and not fam and not (set(_norm(base).split()) - _GENERIC)
    cplx = None
    if not fam and (len(named) >= 3 or plain):
        cplx = complex_name((det.get("struct") or {}).get("title"), mine, context.get("subgroup_names") or [])
    if not fam and not cplx and base and " / " in base:
        # Two or more different proteins with no mpstruc name: the complex's name in the
        # PDB title, as curators write it ('ABCD4-LMBD1 complex', 'PSI-LHCI supercomplex'),
        # not the first two chains' names.
        cplx = title_complex_name((det.get("struct") or {}).get("title"), mine, species)
    if cplx:
        base, fam = cplx, cplx if "<" in cplx or "&" in cplx else None
    aliases = [html.unescape(re.sub(r"<[^>]+>", "", base))] if base else []
    name = None
    notes: list = []
    cond = family_wording(name_condition(det, core, aliases, notes), context.get("family_names") or [])
    if cplx and cond:
        # A state or partner the complex's name already gives is not repeated ('PSII intermediate
        # ..., intermediate state' -> 'PSII intermediate ...'; 'WtpA:WtpB in complex with WtpB' -> 'WtpA:WtpB').
        low = html.unescape(re.sub(r"<[^>]+>", "", cplx)).lower()
        has = lambda w: re.search(rf"(?<![\w-]){re.escape(w.lower())}(?![\w-])", low)
        cond = re.sub(r",\s*([\w-]+)\s+(?:state|form|conformation)(?=,|$)",
                      lambda m: "" if has(m.group(1)) else m.group(0), cond)

        def partners(m: re.Match) -> str:
            kept = [x for x in re.split(r",\s*|\s+and\s+", m.group(1)) if x and not has(x)]
            return f" in complex with {_join(kept)}" if kept else ""
        cond = re.sub(r" in complex with (.+?)(?= with bound |,|$)", partners, cond)
    # A designed partner fused to the protein that the paper is about is named, with where
    # it is inserted ('<protein> - BROL (designed fiducial protein) ICL3 fusion with bound
    # E23'); routine partners (BRIL, T4 lysozyme, ...) never are (fusion_partner).
    fus = fusion_partner(det, core, context.get("coverage"), context.get("tm"), "|".join(_aliases(det, core, aliases)))
    if fus and base and not fam:
        # The PDB's own name may carry the partner ('MRGPRX2-BROL Fusion').
        bare = re.sub(rf"\s*[-/,]?\s*\b{re.escape(fus['label'])}\b(?:\s+(?:fusion|chimera)(?: protein)?)?", "", base, flags=re.I).strip(" ,/-")
        base = bare or base
    if fus and fam and re.search(rf"\b{re.escape(fus['label'])}\b", fam):
        fus = None  # the family's own name already gives it
    if base:
        # A reused mpstruc name is already raw markup; a PDB name is plain text.
        name = (base if fam else _mp(base)) + _mp(fusion_phrase(fus)) + _mp(cond)
        name = format_text(name)

    lines = []
    method = _method([m.get("method", "") for m in det.get("exptl") or []])
    if method:
        lines.append(method)
    pdb = (det.get("rcsb_id") or "").upper() or "_LEAD"
    if related:
        diff = differences([(pdb, det)] + list(related), core, aliases)
        for rp, rd in related:
            rres = _res(rd)
            lines.append(_line(diff[rp], rres, rp))
    related_line = None
    group = [g for g in context.get("group") or [] if g[0] != pdb]
    if group:
        diff = differences(group + [(pdb, det)], core, aliases)
        related_line = _line(diff[pdb], res, pdb)

    cit = det.get("rcsb_primary_citation") or {}
    pm = cit.get("pdbx_database_id_PubMed")
    pages = "-".join(dict.fromkeys(p for p in (cit.get("page_first"), cit.get("page_last")) if p)) or None
    out = {
        "name": name,
        # Written as curators write them (template_rules.json): no strain, and the host as
        # 'HEK293 cells' / 'E. coli' / 'S. frugiperda'.
        "species": _esc(template_rules.species_written(species)) if species else None,
        "taxonomicDomain": domain,
        "expressedInSpecies": _esc(host_for(species, _host(mine))) if hosts and hosts[0] and host_for(species, _host(mine)) else None,
        # Two decimals, as curators write it ('3.10'; 1142 of 1151 official entries since 2023).
        "resolution": f"{res:.2f}" if res else None,
        "description": "<br /> ".join(lines) or None,
        "bibliography": {
            "pubMedId": str(pm) if pm and int(pm) > 0 else None,
            "authors": html.escape(_authors(cit.get("rcsb_authors")) or "", quote=False) or None,
            "year": str(cit["year"]) if cit.get("year") else None,
            # As the journal printed it: mpstruc adds no markup to 2024-2026 paper titles.
            "title": html.escape(cit["title"], quote=False) if cit.get("title") else None,
            "journal": html.escape(cit["journal_abbrev"], quote=False)
            if cit.get("journal_abbrev") and cit["journal_abbrev"] != "To Be Published" else None,
            "volume": cit.get("journal_volume"), "issue": cit.get("journal_issue"), "pages": pages,
            "doi": cit.get("pdbx_database_id_DOI"),
        },
        "pdbTitle": _title(det) or None,
        # Why each bound ligand of the PDB entry is, or is not, in the name (see ligands.py).
        "ligandNotes": notes,
    }
    if related_line:
        out["relatedLine"] = related_line
    return out


# ---------------------------------------------------------------- extra PDB fields

EXTRA_QUERY = (
    "query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id "
    "polymer_entities { rcsb_polymer_entity { pdbx_description pdbx_mutation } "
    "entity_poly { rcsb_sample_sequence_length } "
    "rcsb_entity_source_organism { rcsb_gene_name { value } } } "
    "nonpolymer_entities { rcsb_nonpolymer_entity { pdbx_description } "
    "nonpolymer_comp { chem_comp { id } rcsb_chem_comp_synonyms { name provenance_source } } } } }")


def enrich(details: dict[str, dict | None], batch: int = 100, max_age_s: float = 30 * 86400) -> dict[str, dict | None]:
    """Add the fields a listing needs beyond rcsb.entry_details (mutations,
    chain lengths, gene names, ligand synonyms) to each entry, in place.
    Cached in cache/listing_extras.json; skipped quietly if the PDB is unreachable."""
    from . import rcsb
    path = rcsb.CACHE_DIR / "listing_extras.json"
    cache: dict = {}
    if path.exists() and time.time() - path.stat().st_mtime < max_age_s:
        cache = json.loads(path.read_text())
    todo = sorted({p.upper() for p, d in details.items() if d} - cache.keys())
    try:
        for i in range(0, len(todo), batch):
            chunk = todo[i:i + batch]
            data = rcsb._post_json(rcsb.GRAPHQL, {"query": EXTRA_QUERY, "variables": {"ids": chunk}})
            found = {e["rcsb_id"]: e for e in (data.get("data") or {}).get("entries") or [] if e}
            for pid in chunk:
                cache[pid] = found.get(pid)
        if todo:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(cache))
    except Exception as err:  # the listing still works without these fields
        print(f"listing: could not fetch extra PDB fields ({err})")
    def comp_ids(det: dict) -> set[str]:
        return {((n.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("id")
                for n in det.get("nonpolymer_entities") or []} - {None}
    records: dict = {}
    try:  # formula, weight, type and SMILES of each ligand: what ligands.classify() goes by
        # (if the PDB cannot be reached this still returns every record already cached)
        records = ligand_rules.chem_comps(sorted({c for d in details.values() if d for c in comp_ids(d)}))
    except Exception as err:
        print(f"listing: could not read chemical components ({err})")
    for pid, det in details.items():
        x = cache.get(pid.upper()) if det else None
        if x or (det and comp_ids(det) & records.keys()):
            details[pid] = det = copy.deepcopy(det)  # never alter rcsb's cached records
            if x:
                _merge(det, x)
            for n in det.get("nonpolymer_entities") or []:
                rec = records.get(((n.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("id"))
                if rec:
                    n["nonpolymer_comp"]["record"] = rec
    return details


def _merge(det: dict, x: dict) -> None:
    pool = list(x.get("polymer_entities") or [])
    for e in det.get("polymer_entities") or []:
        d = _desc(e)
        hit = next((p for p in pool if _desc(p) == d), None)
        if not hit:
            continue
        pool.remove(hit)
        e.setdefault("rcsb_polymer_entity", {})["pdbx_mutation"] = (hit.get("rcsb_polymer_entity") or {}).get("pdbx_mutation")
        e.setdefault("entity_poly", {})["rcsb_sample_sequence_length"] = (hit.get("entity_poly") or {}).get("rcsb_sample_sequence_length")
        genes = [o.get("rcsb_gene_name") for o in hit.get("rcsb_entity_source_organism") or []]
        for o, g in zip(e.get("rcsb_entity_source_organism") or [], genes):
            o["rcsb_gene_name"] = g
    syn = {((n.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("id"): n for n in x.get("nonpolymer_entities") or []}
    for n in det.get("nonpolymer_entities") or []:
        cid = ((n.get("nonpolymer_comp") or {}).get("chem_comp") or {}).get("id")
        if cid in syn:
            n["rcsb_nonpolymer_entity"] = syn[cid].get("rcsb_nonpolymer_entity")
            n["nonpolymer_comp"]["rcsb_chem_comp_synonyms"] = (syn[cid].get("nonpolymer_comp") or {}).get("rcsb_chem_comp_synonyms")
