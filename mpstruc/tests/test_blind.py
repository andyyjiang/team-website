"""Blind curation harness (mpstruc/blind.py): splits, the blinded KB, scoring. Invented data, no network."""
import json

import pytest

from mpstruc import blind

# A tiny mpstruc in the site's JSON shape (data/mpstruc.json), invented.
SITE = {
    "meta": {"timestamp": "Wed Nov 25 2026", "sha256": "x"},
    "groups": [
        {"k": "G01", "name": "TRANSMEMBRANE PROTEINS: ALPHA-HELICAL", "topology": "Alpha-helical transmembrane",
         "subgroups": [
             {"k": "G01-S001", "name": "Widget Transporters", "parents": [
                 {"k": "G01-S001-P0001", "pdb": "1AAA", "kind": "p", "name": "WidT widget transporter",
                  "species": "<em>Escherichia coli</em>", "domain": "Bacteria", "res": "3.10",
                  "desc": "X-ray structure", "x": {"released": "2010-01-06"},
                  "bib": [{"doi": "10.1/aaa", "year": "2010"}],
                  "d": [{"k": "G01-S001-P0001-D001", "pdb": "9BBB", "kind": "d", "name": "WidT in complex with gizmo",
                         "species": "Escherichia coli", "domain": "Bacteria", "host": "Escherichia coli", "res": "2.80",
                         "desc": "cryo-EM structure<br>apo, 3.00 Å: <a class=\"pdb-link\" href=\"#/pdb/9BBC\">9BBC</a>"
                                 " inward-open, 3.20 Å: <a class=\"pdb-link\" href=\"#/pdb/9BBD\">9BBD</a>",
                         "rel": ["9BBC", "9BBD"], "x": {"released": "2026-02-04"},
                         "bib": [{"doi": "10.1/bbb", "year": "2026"}]}]},
                 {"k": "G01-S001-P0002", "pdb": "2CCC", "kind": "p", "name": "GizA gizmo channel",
                  "species": "Homo sapiens", "domain": "Eukaryota", "host": "HEK293 cells", "res": "3.50",
                  "desc": "cryo-EM structure", "x": {"released": "2020-05-06"}, "bib": [{"pmid": "123"}]},
             ]}]},
        {"k": "G02", "name": "MONOTOPIC MEMBRANE PROTEINS", "topology": "Monotopic",
         "subgroups": [{"k": "G02-S001", "name": "Cyclooxygenases", "parents": [
             {"k": "G02-S001-P0001", "pdb": "3DDD", "kind": "p", "name": "COX-1", "species": "Ovis aries",
              "domain": "Eukaryota", "res": "3.5", "x": {"released": "1995-03-31"}}]}]},
    ],
    "relPdb": {"9BBC": {"released": "2026-02-04"}, "9BBD": {"released": "2026-02-11"}},
}


# ---------------------------------------------------------------- weeks and splits

def test_blocks_are_consecutive_weeks_spread_over_the_splits_by_a_stable_hash():
    ws = blind.weeks("2026-01-07", 24)
    assert ws[0] == "2026-01-07" and ws[-1] == "2026-06-17" and len(set(ws)) == 24
    a = blind.assign_blocks(ws)
    assert a == blind.assign_blocks(list(ws))  # stable
    assert sorted(w for v in a.values() for w in v) == ws
    for s, v in a.items():
        assert len(v) == 6 and v == ws[ws.index(v[0]):ws.index(v[0]) + 6]
    sw = blind.screen_weeks(a["r1"])
    assert len(sw) == 2 and set(sw) <= set(a["r1"]) and sw == blind.screen_weeks(list(reversed(a["r1"])))


def test_a_paper_never_crosses_splits():
    week_ids = {"2026-01-07": ["9A01", "9A02"], "2026-02-18": ["9A03", "9A04"], "2026-03-04": ["9A05"]}
    week_split = {"2026-01-07": "r1", "2026-02-18": "r2", "2026-03-04": "r2"}
    paper = {"9A01": "doi:x", "9A02": "pdb:9A02", "9A03": "doi:x", "9A04": "doi:y", "9A05": "doi:y"}
    ps = blind.assign_papers(week_ids, week_split, paper)
    assert ps == {"doi:x": "r1", "pdb:9A02": "r1", "doi:y": "r2"}  # 9A03 goes with its paper's earlier release


def test_paper_of_prefers_the_pdb_citation_then_mpstruc_then_the_structure_itself():
    assert blind.paper_of("9abc", {"pdbx_database_id_DOI": "10.1/ABC"}) == "doi:10.1/abc"
    assert blind.paper_of("9abc", {"pdbx_database_id_PubMed": 42}) == "pmid:42"
    assert blind.paper_of("9abc", None, ("10.1/x", None)) == "doi:10.1/x"
    assert blind.paper_of("9abc", None) == "pdb:9ABC"


def test_slices_keep_papers_together_and_respect_the_cap():
    screen = {"p1": ["9A01", "9A02", "9A03"], "p2": ["9B01", "9B02"], "p3": ["9C01"], "p4": ["9D01", "9D02", "9D03"]}
    extra = {"p2": ["8X01"], "p9": ["7Y01", "7Y02"]}
    sl = blind.pack_slices(screen, extra, cap=4)
    flat = [p for s in sl for p in s]
    assert sorted(flat) == sorted({p for v in list(screen.values()) + list(extra.values()) for p in v})
    for v in list(screen.values()) + list(extra.values()):
        assert len({i for i, s in enumerate(sl) for p in v if p in s}) == 1  # one slice per paper
    assert all(sum(1 for p in s if any(p in v for v in screen.values())) <= 4 for s in sl)
    assert next(s for s in sl if "9B01" in s) == next(s for s in sl if "8X01" in s)


# ---------------------------------------------------------------- mpstruc truth

def test_description_lines_give_the_method_and_one_line_per_related_item():
    method, rel, other = blind.desc_lines("cryo-EM structure<br />apo, 3.00 &Aring;: 9BBC inward-open, 3.20 &Aring;: 9BBD"
                                          "<br />with ligand <em>X</em>, 2.9 &Aring;: 9BBE, 9BBF<br />A note.")
    assert method == "cryo-EM structure"
    assert rel == [{"pdb": "9BBC", "what": "apo", "res": "3.00"}, {"pdb": "9BBD", "what": "inward-open", "res": "3.20"},
                   {"pdb": "9BBE", "what": "with ligand X", "res": "2.9"}, {"pdb": "9BBF", "what": "with ligand X", "res": "2.9"}]
    assert other == ["A note."]


def test_listed_index_reads_kind_master_lines_and_text_from_the_site_json():
    db, rel = blind.site_db(json.loads(json.dumps(SITE)))
    assert rel["9BBC"] == "2026-02-04" and rel["1AAA"] == "2010-01-06"
    idx = blind.listed_index(db, rel)
    d = idx["9BBB"][0]
    assert d["kind"] == "daughter" and d["master_pdb"] == "1AAA" and d["family"] == "Alpha-helical transmembrane"
    assert d["subfamily"] == "Widget Transporters" and d["method"] == "cryo-EM structure" and d["domain"] == "B"
    assert d["related"] == [{"pdb": "9BBC", "what": "apo", "res": "3.00"}, {"pdb": "9BBD", "what": "inward-open", "res": "3.20"}]
    r = idx["9BBD"][0]
    assert r["kind"] == "related" and r["master_pdb"] == "9BBB" and r["line"]["what"] == "inward-open"
    assert idx["1AAA"][0]["kind"] == "parent" and idx["1AAA"][0]["master_pdb"] is None
    assert idx["3DDD"][0]["family"] == "Monotopic"


def test_blinded_db_drops_the_papers_and_everything_released_from_the_cutoff():
    db, rel = blind.site_db(json.loads(json.dumps(SITE)))
    dbx, dropped = blind.blind_db(db, {"2CCC"}, "2026-01-01", rel)
    assert dropped == {"2CCC", "9BBB", "9BBC", "9BBD"}
    left = {e.pdbCode for e in dbx.entries()} | {r.pdb for e in dbx.entries() for r in e.related}
    assert left == {"1AAA", "3DDD"}
    # A parent taken out hands its place to its daughter.
    dby, _ = blind.blind_db(db, {"1AAA"}, None, rel)
    p = dby.groups[0].subgroups[0].parents[0]
    assert p.pdbCode == "9BBB" and p.kind == "parent"


def test_kb_search_by_words_pdb_uniprot_and_subfamily():
    db, rel = blind.site_db(json.loads(json.dumps(SITE)))
    kb = blind.kb_tree(db, rel, {"9BBB": ["P11111"], "2CCC": ["Q22222"]})
    res = blind.kb_search(kb, "WidT gizmo")
    assert [r["parent"]["pdb"] for r in res] == ["1AAA"] and res[0]["hits"] == ["9BBB"]
    assert blind.kb_search(kb, "nothing-like-this") == []
    assert [r["parent"]["pdb"] for r in blind.kb_search(kb, pdb="9bbd")] == ["1AAA"]
    assert [r["parent"]["pdb"] for r in blind.kb_search(kb, uniprot=["Q22222"])] == ["2CCC"]
    assert [r["parent"]["pdb"] for r in blind.kb_search(kb, subfamily="widget transporter")] == ["1AAA", "2CCC"]
    text = blind.format_results(blind.kb_search(kb, "gizmo channel"))
    assert "== Alpha-helical transmembrane > Widget Transporters" in text and "2CCC [parent] GizA gizmo channel" in text
    assert "host: HEK293 cells" in text


# ---------------------------------------------------------------- scoring

def _truth():
    db, rel = blind.site_db(json.loads(json.dumps(SITE)))
    idx = blind.listed_index(db, rel)
    t = {}
    for p in ("9BBB", "9BBC", "9BBD"):
        t[p] = blind.truth_record(p, ["listing"] + (["screen"] if p != "9BBD" else []), idx[p], "membrane", [], "", "", "doi:10.1/bbb")
    t["9ZZ1"] = blind.truth_record("9ZZ1", ["screen"], [], "not", [], "a kinase", "", "pdb:9ZZ1")
    t["9ZZ2"] = blind.truth_record("9ZZ2", ["screen"], [], "uncertain", ["membrane model 0.80"], "", "", "pdb:9ZZ2")
    t["9ZZ3"] = blind.truth_record("9ZZ3", ["screen"], [], "not", [], "", "", "pdb:9ZZ3")
    return t, {sg.key: blind.plain(sg.name) for g in db.groups for sg in g.subgroups}


def test_score_counts_inclusion_and_every_listing_field():
    truth, sg = _truth()
    decisions = [
        {"pdb": "9BBB", "include": True, "include_confidence": 0.9, "family": "alpha-helical",
         "subfamily": "Widget transporters", "kind": "daughter", "master_pdb": "1aaa",
         "name": "WidT in complex with gizmo", "species": "<i>Escherichia coli</i>", "domain": "Bacteria",
         "host": "E. coli", "resolution": "2.8", "method": "Cryo-EM structure",
         "related": [{"pdb": "9BBC", "what": "apo", "res": "3.00"}, {"pdb": "9BBD", "what": "inward open", "res": "3.2"},
                     {"pdb": "9BBE", "what": "extra", "res": "3.0"}]},
        {"pdb": "9BBC", "include": True, "include_confidence": 0.8, "family": "Alpha-helical transmembrane",
         "subfamily": "Widget Transporters", "kind": "related", "master_pdb": "9BBB"},
        {"pdb": "9BBD", "include": False, "include_confidence": 0.3},
        {"pdb": "9ZZ1", "include": True, "include_confidence": 0.6},
        {"pdb": "9ZZ2", "include": True, "include_confidence": 0.7},
    ]
    m, errors = blind.score(truth, decisions, sg)
    s = m["screen"]
    assert (s["tp"], s["fp"], s["fn"]) == (2, 1, 0) and s["uncertain"] == {"n": 1, "included": 1}
    assert s["precision"] == pytest.approx(0.667, abs=1e-3) and s["recall"] == 1.0
    at7 = next(c for c in s["by_confidence"] if c["at"] == 0.7)
    assert at7["recall"] == 1.0 and at7["precision"] == 1.0
    f = m["listing"]["fields"]
    assert f["included"] == {"n": 3, "ok": 2, "pct": 66.7}
    assert f["family"]["ok"] == 2 and f["subfamily"]["ok"] == 2 and f["kind"]["ok"] == 2 and f["master"]["ok"] == 2
    assert f["name"]["ok"] == 1 and f["name"]["f1"] == 1.0
    assert f["species"]["ok"] == 1  # markup is normalised away
    assert f["domain"]["ok"] == 1 and f["host"]["ok"] == 0 and f["host_same_organism"]["ok"] == 1
    assert f["resolution"]["ok"] == 0 and f["resolution_value"]["ok"] == 1  # '2.8' is not how mpstruc wrote '2.80'
    assert f["method"]["ok"] == 1  # case is ignored for the method line
    assert f["related_line_under_entry"] == {"n": 2, "ok": 2, "pct": 100.0}
    assert f["related_line_exact"]["ok"] == 1 and f["related_line_extra"] == {"n": 1}
    assert m["listing"]["kind_confusion"] == {"daughter->daughter": 1, "related->none": 1, "related->related": 1}
    by = {(e["pdb"], e["field"]): e for e in errors}
    assert by[("9ZZ1", "include")]["decided"] is True and by[("9BBD", "listing")]["missing"]
    assert by[("9BBB", "listing")]["errors"]["host"] == {"truth": "Escherichia coli", "decided": "E. coli"}
    assert ("9ZZ2", "include") not in by  # uncertain: never an error


def test_a_structure_without_a_decision_is_not_included():
    truth, sg = _truth()
    m, errors = blind.score(truth, [], sg)
    assert m["screen"]["tp"] == 0 and m["screen"]["fn"] == 2 and m["screen"]["fp"] == 0
    assert m["listing"]["fields"]["included"]["ok"] == 0


def test_merge_joins_the_slices(tmp_path, monkeypatch):
    monkeypatch.setattr(blind, "BLIND_DIR", tmp_path)
    d = tmp_path / "r1"
    d.mkdir()
    (d / "me-slice-2.json").write_text(json.dumps([{"pdb": "9b01", "include": False}]))
    (d / "me-slice-1.json").write_text(json.dumps([{"pdb": "9A01", "include": True}, {"pdb": "9B01", "include": True}]))
    (d / "me-slice-10.json").write_text(json.dumps([{"pdb": "9C01", "include": True}]))
    out = blind.merge("r1", "me")
    got = json.loads(out.read_text())
    assert [x["pdb"].upper() for x in got] == ["9A01", "9B01", "9C01"] and got[1]["include"] is False


def test_automation_suggestions_become_decisions():
    props = [{"pdb": "9BBB", "placement": "daughter", "subgroup": "G01-S001", "subgroupName": "Widget Transporters",
              "ownerPdb": "1AAA", "rule": "same-protein",
              "mp": {"name": "WidT", "species": "Escherichia coli", "taxonomicDomain": "Bacteria", "resolution": "2.80",
                     "expressedInSpecies": None, "description": "cryo-EM structure<br />apo, 3.00 &Aring;: 9BBC"}},
             {"pdb": "9BBD", "placement": "related", "subgroup": "G01-S001", "subgroupName": "Widget Transporters",
              "ownerPdb": "9BBB", "mp": {"relatedLine": "inward-open, 3.20 &Aring;: 9BBD"}},
             {"pdb": "9QQQ", "placement": "review", "subgroup": None, "ownerPdb": None, "mp": {}}]
    mem = {"9BBB": {"p": 0.97}, "9BBD": {"p": 0.4}, "9QQQ": {"p": 0.6}, "9ZZZ": {"p": 0.02}}
    dec = {d["pdb"]: d for d in blind.automation_decisions(props, ["9BBB", "9BBD", "9QQQ", "9ZZZ"], mem,
                                                            {"9QQQ": True}, {"G01-S001": "Alpha-helical transmembrane"})}
    b = dec["9BBB"]
    assert b["include"] and b["kind"] == "daughter" and b["master_pdb"] == "1AAA" and b["domain"] == "B"
    assert b["method"] == "cryo-EM structure" and b["related"] == [{"pdb": "9BBC", "what": "apo", "res": "3.00"}]
    assert b["family"] == "Alpha-helical transmembrane"
    assert not dec["9BBD"]["include"] and dec["9BBD"]["related"] == [{"pdb": "9BBD", "what": "inward-open", "res": "3.20"}]
    assert not dec["9QQQ"]["include"] and dec["9QQQ"]["kind"] == "parent" and "not published" in dec["9QQQ"]["reason"]
    assert dec["9ZZZ"] == {"pdb": "9ZZZ", "include": False, "include_confidence": 0.02,
                           "reason": "membrane likelihood 0.02"}


def test_paper_groups_join_doi_pubmed_and_mpstruc_entries():
    keys = {"9A01": ["doi:10.1/paper", "pmid:7"], "9A02": ["pmid:7"], "9A03": ["doi:10.1101/preprint"],
            "9A04": [], "9A05": ["doi:10.1/other"]}
    root = blind.paper_groups(keys, links=[["9A01", "9A03"]])  # mpstruc lists 9A03 under 9A01
    r = {p: blind.paper_root(p, keys[p], root) for p in keys}
    assert r["9A01"] == r["9A02"] == r["9A03"] == "doi:10.1/paper"
    assert r["9A04"] == "pdb:9A04" and r["9A05"] == "doi:10.1/other"
    assert blind.citation_keys({"pdbx_database_id_DOI": "10.1/X", "pdbx_database_id_PubMed": 5}) == ["doi:10.1/x", "pmid:5"]
    assert blind.citation_keys(None, [("10.1/y", None)]) == ["doi:10.1/y"]


def test_the_held_out_split_is_never_relabelled():
    with pytest.raises(SystemExit):
        blind.relabel_no_uniprot("test")


def test_merge_lint_flags_unsure_inclusions_and_placement_only_reasons():
    decs = [{"pdb": "9AA1", "include": True, "include_confidence": 0.45, "reason": "lesson 1.3: TM resolved"},
            {"pdb": "9AA2", "include": True, "include_confidence": 0.9, "reason": "orthologue, lesson 2.7"},
            {"pdb": "9AA3", "include": True, "include_confidence": 0.9, "reason": "lessons 1.1 and 2.7"},
            {"pdb": "9AA4", "include": False, "include_confidence": 0.3, "reason": "1.3a"}]
    flags = {f["pdb"]: f["why"] for f in blind.lint_decisions(decs)}
    assert set(flags) == {"9AA1", "9AA2"}


def test_merge_adds_mpstruc_markup_to_names_and_lines():
    decs = [{"pdb": "9AA1", "name": "Widget receptor - Gq complex", "related": [{"pdb": "9AA2", "what": "with bound Ca2+"}]}]
    blind.add_markup(decs)
    assert "G<sub>q</sub>" in decs[0]["name"] and "Ca<sup>2+</sup>" in decs[0]["related"][0]["what"]
