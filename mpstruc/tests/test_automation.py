from mpstruc.automation import (KB, Known, batch_leads, classify, fit_model, in_pool, score,
                                signals, title_tokens)


def _s(core=(), citation=(), pfam=(), sources=(), keywords=(), method="ELECTRON MICROSCOPY", title=""):
    core = set(core)
    return {"uniprot": core, "core": core, "all_uniprot": core, "taxa": {9606}, "pfam": set(pfam),
            "interpro": set(), "opm": set(), "citation": set(citation), "sources": set(sources),
            "keywords": set(keywords), "method": method, "title": title, "n_protein_entities": 1,
            "released": "2020-01-01"}


def _kb():
    kb = KB(entries=[])
    rows = [
        # parent A (P1) with a daughter (same protein, other paper) and a related entry (same paper as A)
        Known("1AAA", "G01-S001-P0001", "parent", "G01-S001", "G01-S001-P0001", "G01-S001-P0001", "2001",
              _s(["P1"], ["doi-a"], ["PF1"])),
        Known("2AAA", "G01-S001-P0001-D001", "daughter", "G01-S001", "G01-S001-P0001", "G01-S001-P0001-D001", "2005",
              _s(["P1"], ["doi-b"], ["PF1"])),
        Known("3AAA", "G01-S001-P0001-D001-R001", "related", "G01-S001", "G01-S001-P0001", "G01-S001-P0001-D001",
              "2005", _s(["P1"], ["doi-b"], ["PF1"])),
        # parent B in another subgroup: a complex of P2 + P3
        Known("1BBB", "G03-S010-P0001", "parent", "G03-S010", "G03-S010-P0001", "G03-S010-P0001", "2010",
              _s(["P2", "P3"], ["doi-c"], ["PF2"])),
    ]
    for k in rows:
        kb.entries.append(k)
        kb.by_pdb.setdefault(k.pdb, []).append(k)
        kb.by_key[k.key] = k
        for u in k.s["core"]:
            kb.by_uniprot.setdefault(u, []).append(k)
        for c in k.s["citation"]:
            kb.by_citation.setdefault(c, []).append(k)
        for f in [f"pfam:{x}" for x in k.s["pfam"]] + [f"up:{u}" for u in k.s["core"]]:
            kb.feat_sg.setdefault(f, __import__("collections").Counter())[k.sg] += 1
        kb.sg_count[k.sg] += 1
    kb.sg_names = {"G01-S001": "Cyclooxygenases", "G03-S010": "Complexes"}
    kb.sg_group = {"G01-S001": "Monotopic", "G03-S010": "Alpha-helical transmembrane"}
    return kb


def test_same_paper_becomes_related_to_where_that_paper_is_listed():
    p = classify(_kb(), "9NEW", _s(["P1"], ["doi-b"]), {}, {})
    assert (p.placement, p.owner_key) == ("related", "G01-S001-P0001-D001")


def test_same_protein_new_paper_becomes_daughter_of_its_parent():
    p = classify(_kb(), "9NEW", _s(["P1"], ["doi-new"]), {}, {})
    assert (p.placement, p.owner_pdb, p.subgroup) == ("daughter", "1AAA", "G01-S001")


def test_fusion_partner_does_not_change_the_protein():
    from mpstruc.automation import summarise
    entry = {"rcsb_primary_citation": {"pdbx_database_id_DOI": "doi-new"}, "polymer_entities": [{
        "entity_poly": {"rcsb_entity_polymer_type": "Protein"},
        "rcsb_polymer_entity_container_identifiers": {"uniprot_ids": ["P1", "P00720"]},  # T4 lysozyme fusion
        "rcsb_entity_source_organism": [{"ncbi_taxonomy_id": 9606}],
        "rcsb_polymer_entity_annotation": [{"type": "OPM", "annotation_id": "Transmembrane.Alpha.x.y"}],
    }]}
    s = summarise(entry)
    assert s["core"] == {"P1"} and s["uniprot"] == {"P1", "P00720"}
    p = classify(_kb(), "9NEW", s, {}, {})
    assert (p.placement, p.owner_pdb) == ("daughter", "1AAA")


def test_partial_protein_overlap_goes_to_review():
    from mpstruc import placement_rules
    table = {"decision": {"subset": {"placement": "daughter", "confidence": 0.8, "rule": "subcomplex", "why": "x"},
                          "overlap": {"placement": "review"}}}
    with placement_rules.using(table):
        # P2 + P4 shares P2 with the P2 + P3 complex, and neither contains the other: curators decide.
        p = classify(_kb(), "9NEW", _s(["P2", "P4"], ["doi-new"]), {}, {})
        assert p.placement == "review" and p.owner_pdb == "1BBB" and p.rule == "partial-protein"
        # P2 alone is a subcomplex of it: a daughter of its parent (placement_rules.json).
        p = classify(_kb(), "9NEW", _s(["P2"], ["doi-new"]), {}, {})
        assert (p.placement, p.owner_pdb, p.rule, p.confidence) == ("daughter", "1BBB", "subcomplex", 0.8)
    with placement_rules.using({}):  # no table: everything partial stays with the curators
        assert classify(_kb(), "9NEW", _s(["P2"], ["doi-new"]), {}, {}).placement == "review"


def test_new_protein_becomes_parent_in_best_family():
    p = classify(_kb(), "9NEW", _s(["P9"], ["doi-new"], ["PF2"]), {}, {})
    assert (p.placement, p.subgroup) == ("parent", "G03-S010")


def test_no_evidence_goes_to_review():
    p = classify(_kb(), "9NEW", _s(["P9"], ["doi-new"]), {}, {})
    assert p.placement == "review" and p.subgroup is None


def test_same_paper_batch_lists_under_lowest_id_sharing_a_protein():
    cands = {"9ZZB": _s(["P9"], ["doi-x"]), "9ZZA": _s(["P9", "P8"], ["doi-x"]), "9ZZC": _s(["P7"], ["doi-x"])}
    leads = batch_leads(cands)
    p = classify(_kb(), "9ZZB", cands["9ZZB"], leads, {})
    assert (p.placement, p.owner_pdb) == ("related", "9ZZA")
    # A different protein from the same paper is not lumped in.
    assert classify(_kb(), "9ZZC", cands["9ZZC"], leads, {}).placement != "related"
    # The lead itself is not related to anything.
    assert classify(_kb(), "9ZZA", cands["9ZZA"], leads, {}).placement != "related"


def test_signals_and_pool():
    kb = _kb()
    sig = signals(kb, _s(["P1"], ["doi-new"], keywords=["KW-0812"], title="Structure of a sodium channel"))
    assert sig["kw_tm"] == 1 and sig["same_protein"] == 1 and sig["m:em"] == 1 and sig["t:sodium"] == 1
    assert in_pool(sig)
    assert not in_pool(signals(kb, _s(["P9"], ["doi-new"], method="X-RAY DIFFRACTION")))
    assert "t:of" not in title_tokens("Structure of the thing")


def test_model_learns_direction():
    X = [{"a": 1.0}] * 20 + [{"b": 1.0}] * 20
    y = [1] * 18 + [0] * 2 + [0] * 18 + [1] * 2
    m = fit_model(X, y, min_count=1)
    assert score({"a": 1.0}, m) > 0.5 > score({"b": 1.0}, m)


def test_unlinked_paper_uses_depositing_authors():
    kb = _kb()
    lead = kb.by_key["G01-S001-P0001-D001"]
    lead.s["authors_key"] = "auth:smith|jones"
    lead.released = "2025-01-10"
    kb.by_authors = {"auth:smith|jones": [lead]}
    s = _s(["P1"], [])
    s.update(authors_key="auth:smith|jones", released="2025-03-01")
    p = classify(kb, "9NEW", s, {}, {})
    assert (p.placement, p.owner_key) == ("related", "G01-S001-P0001-D001")
    # Same lab, same protein, but years later: a new study, so a daughter.
    s["released"] = "2027-01-01"
    assert classify(kb, "9NEW", s, {}, {}).placement == "daughter"


def test_unlinked_batch_groups_by_authors():
    a = _s(["P9"], []); a["authors_key"] = "auth:lee|kim"
    b = _s(["P9"], []); b["authors_key"] = "auth:lee|kim"
    leads = batch_leads({"9AAB": a, "9AAA": b})
    assert classify(_kb(), "9AAB", a, leads, {}).owner_pdb == "9AAA"


def test_listing_in_mpstruc_style():
    from mpstruc.listing import _authors, _clean_name, build
    assert _authors(["Ahmed, S.", "Lee, C.H.", "Nguyen, L.N."]) == "Ahmed S, Lee CH, & Nguyen LN"
    assert _clean_name("ATP-binding cassette sub-family D member 3,Green fluorescent protein") == \
        "ATP-binding cassette sub-family D member 3"
    assert _clean_name("Isoform 2 of Sodium channel protein") == "Sodium channel protein"
    det = {
        "struct": {"title": "Cryo-EM structure of X bound to calcium"},
        "exptl": [{"method": "ELECTRON MICROSCOPY"}],
        "rcsb_entry_info": {"resolution_combined": [3.10]},
        "rcsb_primary_citation": {"rcsb_authors": ["Wang, L.", "Zhou, M."], "title": "A <b>title</b> & more",
                                  "journal_abbrev": "Nature", "year": 2026, "pdbx_database_id_PubMed": -1},
        "polymer_entities": [
            {"entity_poly": {"rcsb_entity_polymer_type": "Protein"}, "rcsb_polymer_entity": {"pdbx_description": "channel X"},
             "rcsb_polymer_entity_container_identifiers": {"uniprot_ids": ["P1"]},
             "rcsb_entity_source_organism": [{"ncbi_scientific_name": "Homo sapiens",
                                              "taxonomy_lineage": [{"name": "Eukaryota"}]}],
             "rcsb_entity_host_organism": [{"ncbi_scientific_name": "Spodoptera frugiperda"}]},
            {"entity_poly": {"rcsb_entity_polymer_type": "Protein"}, "rcsb_polymer_entity": {"pdbx_description": "Fab heavy chain"},
             "rcsb_polymer_entity_container_identifiers": {"uniprot_ids": []}}],
        "nonpolymer_entities": [{"nonpolymer_comp": {"chem_comp": {"id": "CA", "name": "CALCIUM ION"}}},
                                {"nonpolymer_comp": {"chem_comp": {"id": "LMT", "name": "DODECYL-BETA-D-MALTOSIDE"}}}],
    }
    m = build(det, {"P1"}, [("9ABC", det)])
    # mpstruc puts the structure's own condition in its name (the title names the
    # calcium; the Fab and the detergent are left out), keeps the first description
    # line for the method, and lists a related structure by what differs from the
    # lead - here nothing does.
    assert m["name"] == "Channel X with bound Ca<sup>2+</sup>"
    assert m["species"] == "Homo sapiens" and m["taxonomicDomain"] == "Eukaryota"
    assert m["expressedInSpecies"] == "S. frugiperda" and m["resolution"] == "3.10"
    # Nothing but the dataset differs: mpstruc gives just the resolution (never 'additional structure').
    assert m["description"] == "cryo-EM structure<br /> 3.10 &Aring;: 9ABC"
    b = m["bibliography"]
    assert b["authors"] == "Wang L, &amp; Zhou M" and b["title"] == "A &lt;b&gt;title&lt;/b&gt; &amp; more"
    assert b["pubMedId"] is None and b["year"] == "2026"


def test_codes_named_only_in_mpstruc_descriptions_count_as_in_mpstruc():
    from types import SimpleNamespace
    from mpstruc.automation import in_mpstruc, mentioned_in_descriptions
    e = SimpleNamespace(pdbCode="9T7P", key="G03-S001-P0001",
                        description="cryo-EM structure<br /> alternative conformation, 2.90 &Aring;: 32FD "
                                    "in 2015, E123A mutant, 1.5 mM, 9T7P")
    db = SimpleNamespace(entries=lambda: [e])
    m = mentioned_in_descriptions(db)
    assert m == {"32FD": "G03-S001-P0001"}  # not the year, the mutation or the entry itself
    kb = _kb()
    rows = {r["pdb"]: r for r in in_mpstruc(kb, m, ["32FD", "3AAA", "1AAA", "9ZZZ"])}
    assert rows["32FD"]["as"] == "description"
    assert rows["3AAA"]["as"] == "related" and rows["3AAA"]["ownerPdb"] == "2AAA"
    assert rows["1AAA"]["as"] == "parent" and "9ZZZ" not in rows


def test_a_papers_structures_linked_through_shared_subunits_form_one_study():
    from mpstruc.automation import study_component
    # 9ZA1 (A+B) leads; 9ZA2 (A+C) shares A with it; 9ZA3 (C only) shares only C with 9ZA2.
    entries = [("9ZA1", {"A", "B"}), ("9ZA2", {"A", "C"}), ("9ZA3", {"C"}), ("9ZA4", {"D"})]
    assert study_component(entries, "9ZA3", {"C"}) == ["9ZA1", "9ZA2", "9ZA3"]
    assert study_component(entries, "9ZA4", {"D"}) == ["9ZA4"]


def test_photosystem_with_lhc_antenna_ranks_the_supercomplex_subfamily_first():
    from collections import Counter
    from types import SimpleNamespace
    from mpstruc import automation
    kb = SimpleNamespace(feat_sg={"ipr:IPR001280": Counter({"S1": 9, "S2": 2}), "ipr:IPR001344": Counter({"S3": 5})},
                         sg_names={"S1": "Photosystems", "S2": "Photosystem+Light-Harvesting Complex Supercomplex",
                                   "S3": "Light-Harvesting Complexes"})
    s = {"pfam": set(), "core": set(), "interpro": {"IPR001280", "IPR001344"}}
    assert automation.subgroup_scores(kb, s)[0][0] == "S2"
    s = {"pfam": set(), "core": set(), "interpro": {"IPR001280"}}
    assert automation.subgroup_scores(kb, s)[0][0] == "S1"


def _transporter_kb():
    from collections import Counter
    from types import SimpleNamespace
    return SimpleNamespace(feat_sg={"pfam:PFX": Counter({"FAM": 5})},
                           sg_names={"FAM": "Widget:Cation Antiporter (CaCA) Family",
                                     "SLC": "Solute Carrier (SLC) Transporter Superfamily",
                                     "POR": "Beta-Barrel Membrane Proteins: Porins and Relatives",
                                     "MITO": "Mitochondrial Outer Membrane Beta Barrel Proteins",
                                     "MONO": "Beta-Barrel Membrane Proteins: Monomeric/Dimeric"},
                           by_citation={}, by_authors={}, by_uniprot={}, by_key={}, sg_count=Counter())


def test_a_new_mammalian_solute_carrier_ranks_the_slc_superfamily_first(monkeypatch):
    from mpstruc import automation
    kb = _transporter_kb()
    s = _s(["Q9"], ["doi-new"], ["PFX"])
    monkeypatch.setattr(automation, "_lineage", lambda pdb, s: {"Eukaryota", "Mammalia"})
    p = classify(kb, "9NEW", s, {}, {"parent": 0.9})
    assert (p.placement, p.subgroup) == ("parent", "SLC")
    assert p.alternatives[1]["subgroup"] == "FAM" and p.confidence <= automation.SLC_CONFIDENCE
    monkeypatch.setattr(automation, "_lineage", lambda pdb, s: {"Bacteria"})
    assert classify(kb, "9NEW", s, {}, {"parent": 0.9}).subgroup == "FAM"


def test_a_barrel_no_family_links_goes_to_the_barrel_group_by_its_keywords(monkeypatch):
    from mpstruc import automation
    kb = _transporter_kb()
    monkeypatch.setattr(automation, "_lineage", lambda pdb, s: {"Bacteria"})
    p = classify(kb, "9NEW", _s(["Q8"], ["doi-new"], keywords=["KW-0626", "KW-1134"]), {}, {})
    assert (p.placement, p.subgroup, p.rule) == ("parent", "POR", "keyword-barrel")
    assert classify(kb, "9NEW", _s(["Q8"], ["doi-new"], keywords=["KW-1134"]), {}, {}).subgroup == "MONO"
    monkeypatch.setattr(automation, "_lineage", lambda pdb, s: {"Eukaryota"})
    assert classify(kb, "9NEW", _s(["Q8"], ["doi-new"], keywords=["KW-0626"]), {}, {}).subgroup == "MITO"
    # Without barrel keywords it stays for review.
    assert classify(kb, "9NEW", _s(["Q8"], ["doi-new"], keywords=["KW-0812"]), {}, {}).placement == "review"


def test_a_study_head_without_an_apo_title_is_capped_and_offers_other_heads():
    from mpstruc.automation import calibrate_heads, head_accuracy
    props = [{"pdb": "9HA1", "rule": "new-protein", "confidence": 0.8, "title": "Widget bound to X", "res": 3.2},
             {"pdb": "9HA2", "rule": "same-paper-batch", "ownerPdb": "9HA1", "confidence": 0.85, "title": "Widget", "res": 2.5},
             {"pdb": "9HA3", "rule": "same-paper-batch", "ownerPdb": "9HA1", "confidence": 0.85, "title": "Widget", "res": 2.9}]
    calibrate_heads(props)
    assert all(p["confidence"] == head_accuracy(3) == 0.69 for p in props)
    assert props[0]["altHeads"][0] == {"alt_head": "9HA2", "why": "best resolution"}
    assert props[0]["altHeads"][1]["alt_head"] == "9HA3"
    # An apo head is a real signal: left as it was.
    props = [{"pdb": "9HB1", "rule": "new-protein", "confidence": 0.8, "title": "Widget in the apo state", "res": 3.0},
             {"pdb": "9HB2", "rule": "same-paper-batch", "ownerPdb": "9HB1", "confidence": 0.85, "title": "Widget", "res": 2.5}]
    calibrate_heads(props)
    assert props[0]["confidence"] == 0.8 and "altHeads" not in props[0]
    assert head_accuracy(2) == 0.78 and head_accuracy(12) == 0.59
