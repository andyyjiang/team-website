"""Rules applied after blind round 3 (invented PDB IDs and proteins)."""
from mpstruc import automation, blind, listing, membrane
from mpstruc.markup import format_text

from test_listing import entity, entry, ligand


# ---------------------------------------------------------------- inclusion

def _mem(**p):
    return {k: {"p": v, "why": []} for k, v in p.items()}


def test_study_part_rescue_lifts_maps_of_a_published_study():
    mem = _mem(A001=0.9, A002=0.1, A003=0.2, A004=0.05, A005=0.15, B001=0.3)
    cands = [{"pdb": p, "doi": "10.1/x", "pmid": None, "awaiting": False} for p in ("A001", "A002", "A003", "A004", "A005")]
    cands.append({"pdb": "B001", "doi": "10.1/y", "pmid": None, "awaiting": False})  # another paper
    classes = {"A001": "RESOLVED", "A002": "NO_TM_PROTEIN", "A003": "UNMODELLED", "A004": "NO_TM_IN_CONSTRUCT",
               "A005": "NO_TM_PROTEIN", "B001": "UNMODELLED"}
    proteins = {"A001": {"RCPT", "GA", "GB"}, "A002": {"GA", "GB"}, "A003": {"OTHER"}, "A004": {"RCPT"},
                "A005": {"GA", "V1"}, "B001": {"RCPT"}}
    parts = automation.study_part_rescue(mem, cands, 0.41, classes, proteins)
    # G-protein-only map (subset of the mate) and an unmodelled-TM map are lifted ...
    assert parts == {"A002": "A001", "A003": "A001"}
    assert mem["A002"]["p"] == automation.STUDY_PART_CONFIDENCE and mem["A002"]["studyPart"] == "A001"
    # ... a construct without its TM, a map with a protein not in the mate, and other papers are not.
    assert mem["A004"]["p"] == 0.05 and mem["A005"]["p"] == 0.15 and mem["B001"]["p"] == 0.3


def test_study_part_rescue_needs_a_published_tm_resolved_mate():
    mem = _mem(C001=0.9, C002=0.1)
    cands = [{"pdb": "C001", "doi": "10.1/z", "awaiting": True}, {"pdb": "C002", "doi": "10.1/z", "awaiting": True}]
    assert automation.study_part_rescue(mem, cands, 0.41, {"C001": "RESOLVED", "C002": "UNMODELLED"},
                                        {"C001": {"X"}, "C002": {"X"}}) == {}
    cands = [{"pdb": "C001", "doi": "10.1/z"}, {"pdb": "C002", "doi": "10.1/z"}]
    assert automation.study_part_rescue(mem, cands, 0.41, {"C001": "UNMODELLED", "C002": "UNMODELLED"},
                                        {"C001": {"X"}, "C002": {"X"}}) == {}


def test_study_part_rescue_uses_the_paper_of_a_publishing_mate():
    mem = _mem(D001=0.8, D002=0.1)
    cands = [{"pdb": "D001", "doi": "10.1/w"}, {"pdb": "D002", "doi": None, "publishedVia": "D001"}]
    assert automation.study_part_rescue(mem, cands, 0.41, {"D001": "RESOLVED", "D002": "NO_TM_PROTEIN"},
                                        {"D001": {"R", "G"}, "D002": {"G"}}) == {"D002": "D001"}


def _prop(pdb, placement, owner=None, rule="x", sg="SG1", **kw):
    return {"pdb": pdb, "placement": placement, "ownerPdb": owner, "ownerKey": kw.get("ownerKey"), "rule": rule,
            "subgroup": sg, "subgroupName": "Sub", "group": "Grp", "confidence": 0.9, "evidence": [],
            "title": kw.get("title", ""), "res": kw.get("res")}


def test_attach_study_parts_hangs_maps_under_the_study_head():
    props = [_prop("E001", "daughter", "P000", "same-protein"), _prop("E002", "related", "E001", "same-paper-batch"),
             _prop("E003", "parent", None, "new-protein", sg="SG9"),
             _prop("E004", "related", "E003", "same-paper-batch", sg=None)]
    automation.attach_study_parts(props, {"E003": "E002", "E004": "E002"})
    by = {p["pdb"]: p for p in props}
    assert by["E003"]["placement"] == "related" and by["E003"]["ownerPdb"] == "E001"
    assert by["E003"]["subgroup"] == "SG1" and by["E003"]["rule"] == "study-part"
    assert by["E004"]["ownerPdb"] == "E001"  # what hung under the map moves with it


def test_viral_envelope_only():
    extras = {"V001": {"kw": {"P1": ["KW-0812", "KW-0261"], "P2": ["KW-0812", "KW-0261", "KW-0407"]}},
              "V002": {"kw": {"P1": ["KW-0812", "KW-0261"], "H1": ["KW-0812"]}},  # a host receptor too
              "V003": {"kw": {"M2": ["KW-0812", "KW-0407"]}},  # a viroporin without KW-0261
              "V004": {"kw": {"P1": ["KW-0261"]}}}  # no TM protein at all
    assert membrane.viral_envelope_only(["V001", "V002", "V003", "V004"], extras) == ["V001"]


# ---------------------------------------------------------------- placement

def _cand(pdb, cit=(), authors="auth:a|b", core=("U1",), released="2026-01-07", title=""):
    return {"citation": set(cit), "authors_key": authors, "core": set(core), "released": released, "title": title}


def test_batch_paper_keys_joins_an_uncited_mate_to_its_cited_study():
    cands = {"F001": _cand("F001", {"doi:x"}), "F002": _cand("F002"),
             "F003": _cand("F003", released="2026-03-01"),           # released weeks later
             "F004": _cand("F004", core=("U9",)),                    # another protein
             "F005": _cand("F005", {"doi:y"})}                       # a different citation stays apart
    keys = automation.batch_paper_keys(cands)
    assert keys["F002"] == {"doi:x", "doi:y"} or keys["F002"] >= {"doi:x"}
    assert keys["F003"] == {"auth:a|b"} and keys["F004"] == {"auth:a|b"}
    assert keys["F001"] == {"doi:x"} and keys["F005"] == {"doi:y"}


def test_merge_same_parent_keeps_one_daughter_per_paper():
    props = [_prop("G001", "daughter", "P100", "same-protein", ownerKey="K1"),
             _prop("G002", "daughter", "P100", "same-protein", ownerKey="K1"),
             _prop("G003", "related", "G002", "same-paper-batch"),
             _prop("G004", "daughter", "P200", "same-protein", ownerKey="K2")]
    keys = {p: {"doi:z"} for p in ("G001", "G002", "G003", "G004")}
    automation.merge_same_parent(props, keys, {p: {} for p in keys})
    by = {p["pdb"]: p for p in props}
    assert by["G001"]["placement"] == "daughter"
    assert by["G002"]["placement"] == "related" and by["G002"]["ownerPdb"] == "G001"
    assert by["G003"]["ownerPdb"] == "G001"
    assert by["G004"]["placement"] == "daughter"  # another parent


def test_join_unmapped_joins_a_single_study_by_title_word():
    p = automation.Proposal("H003", "review", None, [], None, None, 0.0, "no-evidence", [])
    leads = {"doi:q": [("H001", {"U1"}), ("H002", {"U1"}), ("H003", set())]}
    cands = {"H001": {"title": "Structure of Widgetin channel in apo state"}}
    got = automation.join_unmapped("H003", {"title": "Pentameric Widgetin with drug"}, p, leads, {"doi:q"}, cands, {})
    assert got.placement == "related" and got.owner_pdb == "H001"
    got = automation.join_unmapped("H003", {"title": "Designed pore DP9"}, p, leads, {"doi:q"}, cands, {})
    assert got.rule == "no-evidence"
    leads2 = {"doi:q": [("H001", {"U1"}), ("H004", {"U7"}), ("H003", set())]}  # two studies: unclear
    got = automation.join_unmapped("H003", {"title": "Pentameric Widgetin"}, p, leads2, {"doi:q"}, cands, {})
    assert got.rule == "no-evidence"


# ---------------------------------------------------------------- names and lines

def test_systematic_entity_names_take_the_titles_short_name():
    rec = entity("Potassium channel subfamily K member 99", ["Q00099"], gene="KCNK99")
    e = entry("9ZZA", "Cryo-EM structure of human TWEAK-7 at pH 7.5", [rec])
    assert listing.build(e, {"Q00099"})["name"].startswith("TWEAK-7 channel (KCNK99)")
    # A ligand code or a compound's '-bound' part is not the protein's name.
    assert listing._title_short_name("XYZ-123 bound EFPQ transporter") is None
    assert listing._title_short_name("ABC1234-bound receptor") is None


def test_class_number_and_qualified_nanodisc_stay_in_the_name():
    rec = entity("Widget channel", ["Q00011"])
    e = entry("9ZZB", "Widget channel in MSP2N2 lipid nanodisc, class 2", [rec])
    assert listing.build(e, {"Q00011"})["name"] == "Widget channel in MSP2N2 lipid nanodisc, class 2"


def test_nucleotide_adjective_is_not_also_a_bound_ligand():
    rec = entity("Widget receptor", ["Q00012"])
    e = entry("9ZZC", "Widget receptor-Gi complex, GTP-bound", [rec], [ligand("GTP", "GUANOSINE-5'-TRIPHOSPHATE")])
    name = listing.build(e, {"Q00012"})["name"]
    assert "GTP-bound" in name and "with bound GTP" not in name


def test_vanadate_and_all_caps_ligands():
    rec = entity("Widget phosphatase", ["Q00013"])
    e = entry("9ZZD", "Widget phosphatase with VO4", [rec], [ligand("VO4", "VANADATE ION")])
    assert listing.build(e, {"Q00013"})["name"].endswith("with bound vanadate")


def test_title_spelling_of_a_near_ligand_name():
    assert listing._near_in_title(["widgetamine pseudoindoxyl"], "Receptor with Widgetamine Pseudoindoxil") == \
        "Widgetamine Pseudoindoxil"
    assert listing._near_in_title(["QZ01-b"], "Pump with bound QZ01") == "QZ01"
    assert listing._near_in_title(["cholesterol"], "Pump with cholesterols") is None


def test_line_drops_entry_words_helpers_and_depositor_codes():
    t = ["Native bovine widgetin, Mb7, dark state", "Photoactivated widgetin, megabody"]
    assert listing._distinct_title(t, 0, "", {"widgetin"}) == "dark state"
    assert listing._distinct_title(t, 1, "", {"widgetin"}).lower() == "photoactivated"
    t = ["WID/Gi/Drugol complex, G-ACT-1", "WID/Gi/Drugol complex, G-ACT-2"]
    assert listing._distinct_title(t, 1, "") == "G-ACT-2"


def test_species_skips_a_soluble_carrier_with_a_chemical_locant(monkeypatch):
    rec = entity("Endo-1,4-beta-xylanase,Widget receptor 9", ["P00X01", "Q00R09"])
    rec["rcsb_entity_source_organism"] = [{"ncbi_scientific_name": "Niallia circulans"},
                                          {"ncbi_scientific_name": "Homo sapiens"}]
    monkeypatch.setattr(listing.uniprot, "membrane_features",
                        lambda us: {"P00X01": {"tm": []}, "Q00R09": {"tm": [[1, 20]]}})
    monkeypatch.setattr(listing.uniprot, "entries",
                        lambda us: {"P00X01": {"name": "Endo-1,4-beta-xylanase"}, "Q00R09": {"name": "Widget receptor 9"}})
    assert listing._species([rec]) == "Homo sapiens"


def test_k2p_markup():
    assert format_text("K2P6.1 channel") == "K<sub>2P</sub>6.1 channel"
    assert format_text("K2P13.1") == "K<sub>2P</sub>13.1"


def test_llm_merge_joins_two_ligands_with_and():
    assert blind.ligand_and("with bound A1, B2") == "with bound A1 and B2"
    assert blind.ligand_and("with bound A1, B2, C3") == "with bound A1, B2 and C3"
    assert blind.ligand_and("with bound A1, open state") == "with bound A1, open state"


def test_line_lint():
    x = {"name": "Widgetin channel", "related": [{"pdb": "9ZZE", "what": "pentameric widgetin"},
                                                  {"pdb": "9ZZF", "what": "at 37 degrees Celsius"},
                                                  {"pdb": "9ZZG", "what": "EGTA"}, {"pdb": "9ZZH", "what": "tetramer"}]}
    why = blind.line_lint(x)
    assert len(why) == 3 and not any("9ZZH" in w for w in why)
