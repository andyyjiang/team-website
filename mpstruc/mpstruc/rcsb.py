"""Minimal cached RCSB PDB client (holdings only, for now)."""
from __future__ import annotations

import http.client
import json
import os
import re
import time
import urllib.error
import urllib.request
from pathlib import Path

CACHE_DIR = Path(os.environ.get("MPSTRUC_CACHE", Path(__file__).resolve().parent.parent / "cache"))
BASE = "https://data.rcsb.org/rest/v1/holdings"


def _get_json(url: str, cache_name: str, max_age_s: float) -> object | None:
    path = CACHE_DIR / cache_name
    if path.exists() and time.time() - path.stat().st_mtime < max_age_s:
        return json.loads(path.read_text())
    req = urllib.request.Request(url, headers={"User-Agent": "mpstruc-curation-tool"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                data = json.load(r)
            break
        except urllib.error.HTTPError as e:
            if e.code == 404:
                data = None
                break
            if attempt == 3:
                raise
        except (urllib.error.URLError, TimeoutError, ConnectionError, http.client.HTTPException):
            if attempt == 3:
                raise
        time.sleep(2 ** (attempt + 1))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data))
    return data


def current_entry_ids(max_age_s: float = 86400) -> set[str]:
    return set(_get_json(f"{BASE}/current/entry_ids", "current_entry_ids.json", max_age_s) or [])


def unreleased_entry_ids(max_age_s: float = 86400) -> set[str]:
    return set(_get_json(f"{BASE}/unreleased/entry_ids", "unreleased_entry_ids.json", max_age_s) or [])


def removed_entry(pdb_id: str, max_age_s: float = 30 * 86400) -> dict | None:
    """Holdings record for an obsoleted entry, or None if RCSB has none."""
    data = _get_json(f"{BASE}/removed/{pdb_id}", f"removed/{pdb_id}.json", max_age_s)
    return (data or {}).get("rcsb_repository_holdings_removed")


GRAPHQL = "https://data.rcsb.org/graphql"
_SUMMARY_FIELDS = """rcsb_id
  struct { title }
  exptl { method }
  rcsb_entry_info { resolution_combined }
  rcsb_accession_info { initial_release_date }
  rcsb_primary_citation { pdbx_database_id_DOI pdbx_database_id_PubMed title year journal_abbrev }"""


def _post_json(url: str, payload: dict) -> dict:
    body = json.dumps(payload).encode()
    req = urllib.request.Request(url, data=body, headers={
        "Content-Type": "application/json", "User-Agent": "mpstruc-curation-tool"})
    for attempt in range(6):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except (urllib.error.URLError, TimeoutError, ConnectionError, http.client.HTTPException):
            if attempt == 5:
                raise
            time.sleep(2 ** (attempt + 1))
    raise RuntimeError("unreachable")


GRAPHQL_ATTEMPTS = 4


def _graphql_ok(q: str, chunk: list[str], post=None, sleep=None) -> dict:
    """One GraphQL chunk, retried while the reply carries "errors".

    RCSB leaves IDs it does not know out of "entries" without any error, so a reply
    with "errors" (even one that also has entries, often a list of nulls when a
    query fails partway) is a failed lookup, never "the PDB knows none of these":
    caching it as None would quietly drop every PDB-side data issue of the chunk.
    It is re-posted with backoff (a transient error reply is common) and raises
    after the last attempt; network errors are retried inside _post_json.
    """
    post, sleep = post or _post_json, sleep or time.sleep
    for attempt in range(GRAPHQL_ATTEMPTS):
        data = post(GRAPHQL, {"query": q, "variables": {"ids": chunk}})
        if not data.get("errors"):
            return data
        if attempt == GRAPHQL_ATTEMPTS - 1:
            raise RuntimeError(f"RCSB GraphQL error after {GRAPHQL_ATTEMPTS} attempts: {str(data['errors'])[:200]}")
        sleep(2 ** (attempt + 1))
    raise RuntimeError("unreachable")


def entry_summaries(pdb_ids: list[str], batch: int = 200, max_age_s: float = 7 * 86400) -> dict[str, dict]:
    """Title, method, resolution, release date and primary citation per entry.

    Cached as one JSON file; only IDs missing from the cache are fetched.
    Entries the PDB does not know (obsolete, typos) are cached as None.
    """
    path = CACHE_DIR / "entry_summaries.json"
    cache: dict[str, dict | None] = {}
    if path.exists() and time.time() - path.stat().st_mtime < max_age_s:
        cache = json.loads(path.read_text())
    todo = sorted({p.upper() for p in pdb_ids} - cache.keys())
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        q = "query($ids: [String!]!) { entries(entry_ids: $ids) { %s } }" % _SUMMARY_FIELDS
        data = _graphql_ok(q, chunk)
        found = {e["rcsb_id"]: e for e in (data.get("data") or {}).get("entries") or [] if e}
        for pid in chunk:
            cache[pid] = found.get(pid)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(cache))
    return {p: cache.get(p.upper()) for p in pdb_ids}


_ENTITY_FIELDS = """rcsb_id
  rcsb_accession_info { initial_release_date deposit_date }
  rcsb_primary_citation { pdbx_database_id_DOI pdbx_database_id_PubMed }
  polymer_entities {
    rcsb_id
    rcsb_polymer_entity { pdbx_description }
    rcsb_polymer_entity_container_identifiers { uniprot_ids auth_asym_ids }
    rcsb_entity_source_organism { ncbi_taxonomy_id ncbi_scientific_name }
    entity_poly { rcsb_entity_polymer_type }
    rcsb_polymer_entity_annotation { type annotation_id name }
  }"""


def entry_entities(pdb_ids: list[str], batch: int = 100, max_age_s: float = 30 * 86400) -> dict[str, dict | None]:
    """Polymer entities per entry: UniProt IDs, organisms, polymer type, Pfam/membrane annotations.

    Cached as one JSON file (large; not committed). Unknown entries map to None.
    """
    path = CACHE_DIR / "entry_entities.json"
    cache: dict[str, dict | None] = {}
    if path.exists() and time.time() - path.stat().st_mtime < max_age_s:
        cache = json.loads(path.read_text())
    todo = sorted({p.upper() for p in pdb_ids} - cache.keys())
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        q = "query($ids: [String!]!) { entries(entry_ids: $ids) { %s } }" % _ENTITY_FIELDS
        data = _post_json(GRAPHQL, {"query": q, "variables": {"ids": chunk}})
        found = {e["rcsb_id"]: e for e in (data.get("data") or {}).get("entries") or [] if e}
        for pid in chunk:
            cache[pid] = found.get(pid)
        if (i // batch) % 10 == 0 or i + batch >= len(todo):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(cache))
    return {p: cache.get(p.upper()) for p in pdb_ids}


def entry_keywords(pdb_ids: list[str], batch: int = 200, max_age_s: float = 30 * 86400) -> dict[str, list[str] | None]:
    """UniProt keyword IDs (e.g. KW-0812 Transmembrane) over all protein entities of each entry."""
    path = CACHE_DIR / "entry_keywords.json"
    cache: dict[str, list[str] | None] = {}
    if path.exists() and time.time() - path.stat().st_mtime < max_age_s:
        cache = json.loads(path.read_text())
    todo = sorted({p.upper() for p in pdb_ids} - cache.keys())
    q = ("query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id polymer_entities { "
         "uniprots { rcsb_uniprot_keyword { id } } } } }")
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        data = _post_json(GRAPHQL, {"query": q, "variables": {"ids": chunk}})
        found = {}
        for e in (data.get("data") or {}).get("entries") or []:
            if not e:
                continue
            kws = {k["id"] for pe in e.get("polymer_entities") or [] for u in pe.get("uniprots") or []
                   for k in u.get("rcsb_uniprot_keyword") or []}
            found[e["rcsb_id"]] = sorted(kws)
        for pid in chunk:
            cache[pid] = found.get(pid)
        if (i // batch) % 10 == 0 or i + batch >= len(todo):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(cache))
    return {p: cache.get(p.upper()) for p in pdb_ids}


def entry_extras(pdb_ids: list[str], batch: int = 150, max_age_s: float = 30 * 86400) -> dict[str, dict | None]:
    """Per entry: UniProt keywords per accession, and when its citation was added.

    {"kw": {uniprot: [KW-...]}, "released": date, "db_ref_updates": [dates of
    'Database references' revisions after release]} -- the PDB adds or updates
    the primary citation in such revisions, so a citation that arrived later
    was not known in the structure's release week.
    """
    path = CACHE_DIR / "entry_extras.json"
    cache: dict[str, dict | None] = {}
    if path.exists() and time.time() - path.stat().st_mtime < max_age_s:
        cache = json.loads(path.read_text())
    todo = sorted({p.upper() for p in pdb_ids} - cache.keys())
    q = ("query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id "
         "rcsb_accession_info { initial_release_date } "
         "pdbx_audit_revision_history { ordinal revision_date } "
         "pdbx_audit_revision_group { revision_ordinal group } "
         "polymer_entities { uniprots { rcsb_id rcsb_uniprot_keyword { id } } } } }")
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        data = _post_json(GRAPHQL, {"query": q, "variables": {"ids": chunk}})
        found = {}
        for e in (data.get("data") or {}).get("entries") or []:
            if not e:
                continue
            rel = ((e.get("rcsb_accession_info") or {}).get("initial_release_date") or "")[:10]
            dates = {h["ordinal"]: (h.get("revision_date") or "")[:10] for h in e.get("pdbx_audit_revision_history") or []}
            refs = sorted({dates.get(g["revision_ordinal"], "") for g in e.get("pdbx_audit_revision_group") or []
                           if g.get("group") == "Database references"} - {""})
            kw = {}
            for pe in e.get("polymer_entities") or []:
                for u in pe.get("uniprots") or []:
                    kw[u["rcsb_id"]] = sorted({k["id"] for k in u.get("rcsb_uniprot_keyword") or []})
            found[e["rcsb_id"]] = {"released": rel, "db_ref_updates": [d for d in refs if d > rel], "kw": kw}
        for pid in chunk:
            cache[pid] = found.get(pid)
        if (i // batch) % 10 == 0 or i + batch >= len(todo):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(cache))
    return {p: cache.get(p.upper()) for p in pdb_ids}


def entry_families(pdb_ids: list[str], batch: int = 150, max_age_s: float = 30 * 86400) -> dict[str, dict | None]:
    """Depositing authors and UniProt's InterPro families per accession.

    Both exist on release day (unlike the PDB's own Pfam/InterPro labels, which
    arrive later), so new and old structures can be compared the same way.
    {"authors": [...], "ipr": {uniprot: [IPR...]}}
    """
    path = CACHE_DIR / "entry_families.json"
    cache: dict[str, dict | None] = {}
    if path.exists() and time.time() - path.stat().st_mtime < max_age_s:
        cache = json.loads(path.read_text())
    todo = sorted({p.upper() for p in pdb_ids} - cache.keys())
    q = ("query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id audit_author { name } "
         "polymer_entities { uniprots { rcsb_id rcsb_uniprot_annotation { type annotation_id } } } } }")
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        data = _post_json(GRAPHQL, {"query": q, "variables": {"ids": chunk}})
        found = {}
        for e in (data.get("data") or {}).get("entries") or []:
            if not e:
                continue
            ipr = {}
            for pe in e.get("polymer_entities") or []:
                for u in pe.get("uniprots") or []:
                    ipr[u["rcsb_id"]] = sorted({a["annotation_id"] for a in u.get("rcsb_uniprot_annotation") or []
                                                if a.get("type") == "InterPro"})
            found[e["rcsb_id"]] = {"authors": [a["name"] for a in e.get("audit_author") or [] if a.get("name")], "ipr": ipr}
        for pid in chunk:
            cache[pid] = found.get(pid)
        if (i // batch) % 10 == 0 or i + batch >= len(todo):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(cache))
    return {p: cache.get(p.upper()) for p in pdb_ids}


def entry_details(pdb_ids: list[str], batch: int = 100, max_age_s: float = 7 * 86400) -> dict[str, dict | None]:
    """What an mpstruc-style listing needs: entity names, organisms with lineage,
    expression hosts, chain lengths, bound ligands and the full primary citation."""
    path = CACHE_DIR / "entry_details_v2.json"
    cache: dict[str, dict | None] = {}
    if path.exists() and time.time() - path.stat().st_mtime < max_age_s:
        cache = json.loads(path.read_text())
    todo = sorted({p.upper() for p in pdb_ids} - cache.keys())
    q = ("query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id struct { title } exptl { method } "
         "rcsb_entry_info { resolution_combined } "
         "rcsb_primary_citation { rcsb_authors title journal_abbrev journal_volume journal_issue page_first page_last "
         "year pdbx_database_id_DOI pdbx_database_id_PubMed } "
         "polymer_entities { rcsb_id rcsb_polymer_entity { pdbx_description } "
         "entity_poly { rcsb_entity_polymer_type rcsb_sample_sequence_length } "
         "rcsb_polymer_entity_container_identifiers { uniprot_ids } "
         "rcsb_entity_source_organism { ncbi_scientific_name taxonomy_lineage { name } } "
         "rcsb_entity_host_organism { ncbi_scientific_name } } "
         "nonpolymer_entities { nonpolymer_comp { chem_comp { id name } } } } }")
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        data = _post_json(GRAPHQL, {"query": q, "variables": {"ids": chunk}})
        found = {e["rcsb_id"]: e for e in (data.get("data") or {}).get("entries") or [] if e}
        for pid in chunk:
            cache[pid] = found.get(pid)
        if (i // batch) % 10 == 0 or i + batch >= len(todo):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(cache))
    want = {p.upper() for p in pdb_ids}
    if _add_entity_ids({k: v for k, v in cache.items() if k in want}, batch):
        path.write_text(json.dumps(cache))
    return {p: _sorted_entities(cache.get(p.upper())) for p in pdb_ids}


def _entity_no(e: dict) -> int:
    m = str(e.get("rcsb_id") or "").rsplit("_", 1)
    return int(m[1]) if len(m) == 2 and m[1].isdigit() else 10 ** 6


def _entity_key(e: dict) -> tuple:
    return (((e.get("rcsb_polymer_entity") or {}).get("pdbx_description") or ""),
            (e.get("entity_poly") or {}).get("rcsb_sample_sequence_length"),
            tuple(sorted((e.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or [])))


def _sorted_entities(det: dict | None) -> dict | None:
    """The entry with its polymer entities in entity-ID order ('9ABC_1', '9ABC_2', ...). The PDB's
    GraphQL API returns them in no fixed order (the same entry came back 1..n in one fetch and n..1
    in a later one), and the species, host and names follow the first entities."""
    if not det or not det.get("polymer_entities"):
        return det
    ents = det["polymer_entities"]
    if all(_entity_no(a) <= _entity_no(b) for a, b in zip(ents, ents[1:])):
        return det
    return {**det, "polymer_entities": sorted(ents, key=lambda e: (_entity_no(e), _entity_key(e)))}


def _add_entity_ids(cache: dict[str, dict | None], batch: int = 100) -> bool:
    """Entity IDs for entries cached before they were fetched (matched by description, length
    and UniProt IDs). Quietly skipped when the PDB cannot be reached: the order then stays as cached."""
    todo = sorted(k for k, d in cache.items()
                  if d and len(d.get("polymer_entities") or []) > 1 and any("rcsb_id" not in e for e in d["polymer_entities"]))
    if not todo:
        return False
    q = ("query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id polymer_entities { rcsb_id "
         "rcsb_polymer_entity { pdbx_description } entity_poly { rcsb_sample_sequence_length } "
         "rcsb_polymer_entity_container_identifiers { uniprot_ids } } } }")
    changed = False
    try:
        for i in range(0, len(todo), batch):
            chunk = todo[i:i + batch]
            data = _post_json(GRAPHQL, {"query": q, "variables": {"ids": chunk}})
            for e in (data.get("data") or {}).get("entries") or []:
                if not e or not cache.get(e["rcsb_id"]):
                    continue
                pool = {}
                for x in e.get("polymer_entities") or []:
                    pool.setdefault(_entity_key(x), []).append(x["rcsb_id"])
                for k in pool:
                    pool[k].sort(key=lambda r: _entity_no({"rcsb_id": r}))
                for x in cache[e["rcsb_id"]].get("polymer_entities") or []:
                    ids = pool.get(_entity_key(x))
                    if ids and "rcsb_id" not in x:
                        x["rcsb_id"] = ids.pop(0)
                        changed = True
            for k in chunk:   # tried: an entity with no match is not asked about again
                for x in (cache.get(k) or {}).get("polymer_entities") or []:
                    if "rcsb_id" not in x:
                        x["rcsb_id"], changed = None, True
    except Exception as err:  # the drafts still work in the cached order
        print(f"rcsb: could not fetch entity IDs ({err})")
    return changed




def entry_coverage(pdb_ids: list[str], batch: int = 100, max_age_s: float = 30 * 86400) -> dict[str, list | None]:
    """Which UniProt residues each protein chain covers, and which it leaves unmodelled.

    Per entry: [{"align": {accession: [[entity_start, uniprot_start, length], ...]},
                 "unobs": [[first, last], ...]}, ...] -- one item per polymer entity,
    unobserved residues taken from its first instance (chain).
    """
    path = CACHE_DIR / "entry_coverage.json"
    cache: dict[str, list | None] = {}
    if path.exists() and time.time() - path.stat().st_mtime < max_age_s:
        cache = json.loads(path.read_text())
    todo = sorted({p.upper() for p in pdb_ids} - cache.keys())
    q = ("query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id polymer_entities { "
         "rcsb_polymer_entity_align { reference_database_name reference_database_accession "
         "aligned_regions { entity_beg_seq_id ref_beg_seq_id length } } "
         "polymer_entity_instances { rcsb_polymer_instance_feature { type feature_positions { beg_seq_id end_seq_id } } } } } }")
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        data = _post_json(GRAPHQL, {"query": q, "variables": {"ids": chunk}})
        found = {}
        for e in (data.get("data") or {}).get("entries") or []:
            if not e:
                continue
            ents = []
            for pe in e.get("polymer_entities") or []:
                align = {}
                for a in pe.get("rcsb_polymer_entity_align") or []:
                    if a.get("reference_database_name") == "UniProt":
                        align.setdefault(a["reference_database_accession"], []).extend(
                            [r["entity_beg_seq_id"], r["ref_beg_seq_id"], r["length"]] for r in a.get("aligned_regions") or [])
                inst = (pe.get("polymer_entity_instances") or [{}])[0]
                unobs = [[p["beg_seq_id"], p["end_seq_id"]] for f in inst.get("rcsb_polymer_instance_feature") or []
                         if f.get("type") == "UNOBSERVED_RESIDUE_XYZ" for p in f.get("feature_positions") or []
                         if p.get("beg_seq_id") is not None]
                ents.append({"align": align, "unobs": unobs})
            found[e["rcsb_id"]] = ents
        for pid in chunk:
            cache[pid] = found.get(pid)
        if (i // batch) % 10 == 0 or i + batch >= len(todo):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(cache))
    return {p: cache.get(p.upper()) for p in pdb_ids}


def entry_chains(pdb_ids: list[str], batch: int = 40, max_age_s: float = 30 * 86400) -> dict[str, list | None]:
    """entry_coverage with what is needed to check it: every chain, and the sequences.

    Per entry, one item per polymer entity:
    {"align": {accession: [[entity_start, uniprot_start, length], ...]} (the PDB's own
              UniProt alignment; an accession the entity links but the PDB gives no
              regions for has []),
     "unobs": [[first, last], ...] unobserved residues of its first instance (chain),
     "chains": [unobs of each instance] (copies of a chain are often modelled differently),
     "seq": the entity's sequence in one-letter code}.
    membrane.checked_coverage turns an item into the entry_coverage form, with the
    alignment checked against the sequences and the best-modelled chain chosen.
    """
    path = CACHE_DIR / "entry_chains.json"
    cache: dict[str, list | None] = {}
    if path.exists() and time.time() - path.stat().st_mtime < max_age_s:
        cache = json.loads(path.read_text())
    todo = sorted({p.upper() for p in pdb_ids} - cache.keys())
    q = ("query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id polymer_entities { "
         "entity_poly { pdbx_seq_one_letter_code_can } "
         "rcsb_polymer_entity_container_identifiers { uniprot_ids } "
         "rcsb_polymer_entity_align { reference_database_name reference_database_accession "
         "aligned_regions { entity_beg_seq_id ref_beg_seq_id length } } "
         "polymer_entity_instances { rcsb_polymer_instance_feature { type feature_positions { beg_seq_id end_seq_id } } } } } }")
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        data = _post_json(GRAPHQL, {"query": q, "variables": {"ids": chunk}})
        found = {}
        for e in (data.get("data") or {}).get("entries") or []:
            if not e:
                continue
            ents = []
            for pe in e.get("polymer_entities") or []:
                align = {u: [] for u in (pe.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or []}
                for a in pe.get("rcsb_polymer_entity_align") or []:
                    if a.get("reference_database_name") == "UniProt":
                        align.setdefault(a["reference_database_accession"], []).extend(
                            [r["entity_beg_seq_id"], r["ref_beg_seq_id"], r["length"]] for r in a.get("aligned_regions") or [])
                chains = [[[p["beg_seq_id"], p["end_seq_id"]] for f in inst.get("rcsb_polymer_instance_feature") or []
                           if f.get("type") == "UNOBSERVED_RESIDUE_XYZ" for p in f.get("feature_positions") or []
                           if p.get("beg_seq_id") is not None]
                          for inst in pe.get("polymer_entity_instances") or [{}]]
                seq = "".join(((pe.get("entity_poly") or {}).get("pdbx_seq_one_letter_code_can") or "").split())
                ents.append({"align": align, "unobs": chains[0] if chains else [], "chains": chains, "seq": seq})
            found[e["rcsb_id"]] = ents
        for pid in chunk:
            cache[pid] = found.get(pid)
        if (i // batch) % 10 == 0 or i + batch >= len(todo):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(json.dumps(cache))
    return {p: cache.get(p.upper()) for p in pdb_ids}


EMDB_ID_RE = re.compile(r"^EMD-\d{4,6}$")


def emdb_ids(pdb_ids: list[str], batch: int = 200, max_age_s: float = 30 * 86400,
             post=None) -> dict[str, list[str]]:
    """The EMDB map IDs ("EMD-12345") each entry was built from, in the PDB's order.

    {PDB ID: ["EMD-...", ...]}; an entry with no map (X-ray, NMR) or one the PDB
    does not know maps to []. Cached in its own file, refetched as a whole once
    it is older than max_age_s (maps are added to entries rarely, but they are).
    post: stand-in for the GraphQL call, for tests.
    """
    post = post or _post_json
    path = CACHE_DIR / "emdb_ids.json"
    cache: dict[str, list[str]] = {}
    started = time.time()
    if path.exists():
        try:
            doc = json.loads(path.read_text())
            if isinstance(doc, dict) and time.time() - float(doc.get("at", 0)) < max_age_s:
                cache, started = dict(doc.get("ids") or {}), float(doc["at"])
        except (ValueError, TypeError, KeyError):
            cache = {}
    todo = sorted({str(p).upper() for p in pdb_ids if p} - cache.keys())
    q = "query($ids: [String!]!) { entries(entry_ids: $ids) { rcsb_id rcsb_entry_container_identifiers { emdb_ids } } }"
    for i in range(0, len(todo), batch):
        chunk = todo[i:i + batch]
        data = post(GRAPHQL, {"query": q, "variables": {"ids": chunk}})
        found: dict[str, list[str]] = {}
        for e in (data.get("data") or {}).get("entries") or []:
            if not e or not e.get("rcsb_id"):
                continue
            raw = (e.get("rcsb_entry_container_identifiers") or {}).get("emdb_ids") or []
            ids = [x.strip().upper() for x in raw if isinstance(x, str)]
            found[e["rcsb_id"].upper()] = list(dict.fromkeys(x for x in ids if EMDB_ID_RE.match(x)))
        for pid in chunk:
            cache[pid] = found.get(pid, [])
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps({"at": started, "ids": cache}))
    return {p: list(cache.get(str(p).upper(), [])) for p in pdb_ids if p}
