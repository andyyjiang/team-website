"""Drafted mpstruc listings: names, related lines that name only what differs,
and mpstruc's sub/superscripts (mpstruc/listing.py)."""
from mpstruc.listing import (base_name, build, complex_name, differences, facets, family_base, ligands, pdb_name,
                             title_facets, title_names, _clean_name, _distinct_title, _esc, _merge, _said)


def entity(desc, uniprot=(), length=400, mutation=None, gene=None):
    return {"entity_poly": {"rcsb_entity_polymer_type": "Protein", "rcsb_sample_sequence_length": length},
            "rcsb_polymer_entity": {"pdbx_description": desc, "pdbx_mutation": mutation},
            "rcsb_polymer_entity_container_identifiers": {"uniprot_ids": list(uniprot)},
            "rcsb_entity_source_organism": [{"ncbi_scientific_name": "Homo sapiens",
                                             "taxonomy_lineage": [{"name": "Eukaryota"}],
                                             "rcsb_gene_name": [{"value": gene}] if gene else None}]}


def ligand(cid, name, synonyms=()):
    return {"nonpolymer_comp": {"chem_comp": {"id": cid, "name": name},
                                "rcsb_chem_comp_synonyms": [{"name": s, "provenance_source": "PDB Reference Data"}
                                                            for s in synonyms]}}


def entry(pdb, title, entities, ligands_=(), res=3.1, method="ELECTRON MICROSCOPY"):
    return {"rcsb_id": pdb, "struct": {"title": title}, "exptl": [{"method": method}],
            "rcsb_entry_info": {"resolution_combined": [res]}, "polymer_entities": list(entities),
            "nonpolymer_entities": list(ligands_), "rcsb_primary_citation": {}}


def complex_i(pdb, title, res=3.1):
    # Two subunits standing in for complex I, with the same cofactor-free ligand set in every map.
    return entry(pdb, title, [entity("NADH-ubiquinone oxidoreductase chain 1", ["P03887"]),
                              entity("NADH dehydrogenase flavoprotein 1", ["P25708"])],
                 [ligand("ADP", "ADENOSINE-5'-DIPHOSPHATE")], res)


CORE_CI = {"P03887", "P25708"}


def test_related_lines_name_only_what_differs_complex_i():
    lead = complex_i("9R12", "Bovine complex I at pH 6.0 in the active state")
    rel = [("9R13", complex_i("9R13", "Bovine complex I at pH 6.0 in the deactive state (consensus)", 3.1)),
           ("9R14", complex_i("9R14", "Bovine complex I at pH 9.2 in the active state", 2.9)),
           ("9R15", complex_i("9R15", "Bovine complex I at pH 9.2 in the deactive state (consensus)", 3.3))]
    m = build(lead, CORE_CI, rel)
    lines = m["description"].split("<br /> ")
    assert lines[0] == "cryo-EM structure"
    # ADP is bound in every map, so no line mentions it; pH and state differ, so every line gives them.
    assert lines[1] == "pH 6.0, deactive state, consensus, 3.10 &Aring;: 9R13"
    assert lines[2] == "pH 9.2, active state, 2.90 &Aring;: 9R14"
    assert lines[3] == "pH 9.2, deactive state, consensus, 3.30 &Aring;: 9R15"
    assert "ADP" not in m["description"]


RECEPTOR = entity("5-hydroxytryptamine receptor 2A", ["P28223"], gene="HTR2A")
G_ALPHA = entity("Guanine nucleotide-binding protein G(s) subunit alpha isoforms short", [], 380)
G_BETA = entity("Guanine nucleotide-binding protein G(I)/G(S)/G(T) subunit beta-1", ["P62873"], 340)
NB35 = entity("Nanobody 35", [], 130)


def gpcr(pdb, title, lig):
    return entry(pdb, title, [RECEPTOR, G_ALPHA, G_BETA, NB35], [lig])


def test_shared_partners_left_out_only_the_ligand_differs():
    lead = gpcr("9AAA", "5-HT2AR bound to LSD in complex with Gs", ligand("7LD", "(8alpha)-N,N-diethyl-6-methyl"))
    rel = [("9AAB", gpcr("9AAB", "5-HT2AR bound to IHCH-1904 in complex with Gs", ligand("A1EYI", "(2S)-2-[(4,5)-x]"))),
           ("9AAC", gpcr("9AAC", "5-HT2AR bound to psilocin in complex with Gs", ligand("PSI", "PSILOCIN")))]
    d = differences([("9AAA", lead)] + rel, {"P28223"})
    # The G protein and the nanobody are in every structure: just 'with bound X'.
    assert d["9AAB"] == "with bound IHCH-1904"  # a new compound takes the name the title gives it
    assert d["9AAC"] == "with bound psilocin"


def test_lead_condition_goes_in_the_name_with_the_family_name_and_markup():
    lead = gpcr("9AAA", "5-HT2AR bound to LSD in complex with mini-Gq and scFv16",
                ligand("7LD", "(8alpha)-N,N-diethyl-6-methyl", ["Lysergic acid diethylamide"]))
    fam = [("5-HT<sub>2A</sub> serotonin receptor with bound risperidone", "2018"),
           ("5-HT<sub>2A</sub> serotonin receptor - G<sub>i</sub> complex", "2025")]
    m = build(lead, {"P28223"}, (), {"family_names": fam})
    assert m["name"] == "5-HT<sub>2A</sub> serotonin receptor - miniG<sub>q</sub> complex with bound LSD"
    assert m["description"] == "cryo-EM structure"


def test_pdb_name_gets_mpstruc_markup_and_gene_symbol():
    e = entry("9AAD", "Structure of apo MgtE", [entity("Mg2+ transporter MgtE", ["Q1"], gene="mgtE")])
    m = build(e, {"Q1"})
    assert m["name"] == "Mg<sup>2+</sup> transporter MgtE, apo form"
    e = entry("9AAE", "Structure of MCT2", [entity("Monocarboxylate transporter 2", ["Q2"], gene="SLC16A7")])
    assert pdb_name(e["polymer_entities"]) == "SLC16A7 Monocarboxylate transporter 2"


def test_bibliography_title_stays_as_published():
    e = entry("9AAF", "x", [entity("Channel", ["Q1"])])
    e["rcsb_primary_citation"] = {"title": "Gating of the K+ channel by Ca2+", "rcsb_authors": ["Li, X."]}
    # mpstruc adds no markup to paper titles (none of 803 titles for 2024-2026 papers has any).
    assert build(e, {"Q1"})["bibliography"]["title"] == "Gating of the K+ channel by Ca2+"


def test_nothing_differs_falls_back_to_title_words_then_additional_structure():
    a = entry("9BBA", "Structure of transporter X", [entity("Transporter X", ["Q1"])])
    b = entry("9BBB", "Structure of transporter X, alternative conformation", [entity("Transporter X", ["Q1"])])
    c = entry("9BBC", "Structure of transporter X", [entity("Transporter X", ["Q1"])])
    d = differences([("9BBA", a), ("9BBB", b), ("9BBC", c)], {"Q1"})
    assert d["9BBB"] == "alternative conformation"
    assert d["9BBC"] == "additional structure"


def test_mutants_partners_and_peptides():
    wt = entry("9CCA", "Human PIEZO1-MDFIC", [entity("Piezo-type mechanosensitive ion channel component 1", ["Q92508"],
                                                   gene="PIEZO1"),
                                            entity("MyoD family inhibitor domain-containing protein", ["Q9P1T7"],
                                                   gene="MDFIC")])
    mut = entry("9CCB", "Human PIEZO1-A1988V", [entity("Piezo-type mechanosensitive ion channel component 1",
                                                      ["Q92508"], mutation="A1988V", gene="PIEZO1")])
    d = differences([("9CCA", wt), ("9CCB", mut)], {"Q92508"})
    assert d["9CCB"] == "A1988V mutant"
    tox = entry("9CCC", "Human Slo1-Charybdotoxin complex", [
        entity("Calcium-activated potassium channel subunit alpha-1", ["Q12791"], gene="SLO"),
        entity("Potassium channel toxin alpha-KTx 1.1", ["P13487"], 37)], [ligand("K", "POTASSIUM ION")])
    f = facets(tox, {"Q12791"})
    # The toxin is a short chain: 'with bound', named as the title names it (in mpstruc's lower case);
    # 'potassium channel' names the protein, so K+ is not listed as a bound ion.
    assert f["bound"] == ["charybdotoxin"]


def test_title_names_skip_the_protein_itself():
    # (Not one of the 19 entries curators added 2-15 Oct 2026, which are kept for checking the drafts.)
    assert title_names("Cryo-EM structure of mGlu2 bound to agonist LY354740 and PAM JNJ-46281222",
                       {"mGlu2"}) == ["LY354740", "JNJ-46281222"]
    assert title_names("Human Slo1-Charybdotoxin complex", {"SLO"}) == ["Charybdotoxin"]
    assert title_names("structure of MCT2-embigin-AR-C155858 complex", {"MCT2"}) == ["embigin", "AR-C155858"]


def test_ligand_filters_and_spellings():
    e = entry("9DDA", "Cdr1 with AMPPNP", [entity("Cdr1", ["Q1"])],
              [ligand("ANP", "PHOSPHOAMINOPHOSPHONIC ACID-ADENYLATE ESTER"), ligand("MG", "MAGNESIUM ION"),
               ligand("LMT", "DODECYL-BETA-D-MALTOSIDE"), ligand("CLA", "CHLOROPHYLL A"),
               ligand("PAX", "Paxilline")])
    labels = [lab for _, lab, _ in ligands(e)]
    # The title's spelling of AMP-PNP; ions, detergents and cofactors the title does not name are left out;
    # drug names in mpstruc's lower case.
    assert labels == ["AMPPNP", "paxilline"]


def test_base_name_and_family_base():
    assert base_name("C5a anaphylatoxin chemotactic receptor 1 (C5aR) - G<sub>i</sub> complex, with bound C5a") == \
        "C5a anaphylatoxin chemotactic receptor 1 (C5aR)"
    assert base_name("Monocarboxylate transporter 2 (MCT2, SLC16 family)") == "Monocarboxylate transporter 2 (MCT2, SLC16 family)"
    assert base_name("InsP<sub>3</sub>R3 Inositol-1,4,5-trisphosphate receptor, apo state") == \
        "InsP<sub>3</sub>R3 Inositol-1,4,5-trisphosphate receptor"
    assert base_name("Metabotropic Glutamate Receptor 8 (mGlu8), apo form") == "Metabotropic Glutamate Receptor 8 (mGlu8)"
    assert base_name("Electron Transport Chain (ETC) Super Complex III<sub>2</sub>IV") == \
        "Electron Transport Chain (ETC) Super Complex III<sub>2</sub>IV"
    fam = [("glucagon receptor (GCGR)", "2013"), ("glucagon receptor (GCGR)- G<sub>s</sub> complex, apo form", "2024"),
           ("Glucagon receptor (GCGR)-G<sub>s</sub> complex with bound Peptide 15", "2025"),
           ("Glucagon receptor (GCGR), apo form", "2026")]
    # half the family's names in lower case: capitalised (naming lesson 3.9; a family written
    # mostly in lower case keeps it, see test_naming.py)
    assert family_base(fam) == "Glucagon receptor (GCGR)"


def test_related_line_against_the_entry_it_goes_under():
    owner = entry("8AAA", "Transporter T, apo state", [entity("Transporter T", ["Q1"])])
    known = entry("8AAB", "Transporter T bound to substrate S1", [entity("Transporter T", ["Q1"])],
                  [ligand("SB1", "Substrate S1")], 2.8)
    new = entry("9EEA", "Transporter T bound to inhibitor ZX-123", [entity("Transporter T", ["Q1"])],
                [ligand("A1ZX", "(2R)-2-[4-(1,2)-y]")], 2.95)
    m = build(new, {"Q1"}, (), {"group": [("8AAA", owner), ("8AAB", known)]})
    assert m["relatedLine"] == "with bound ZX-123, 2.95 &Aring;: 9EEA"


def test_enrich_merges_extra_fields_by_entity_name():
    det = entry("9FFA", "t", [entity("Channel", ["Q1"])], [ligand("PAX", "PAXILLINE")])
    det["polymer_entities"][0]["rcsb_polymer_entity"]["pdbx_mutation"] = None
    extra = {"polymer_entities": [{"rcsb_polymer_entity": {"pdbx_description": "Channel", "pdbx_mutation": "E71A"},
                                   "entity_poly": {"rcsb_sample_sequence_length": 99},
                                   "rcsb_entity_source_organism": [{"rcsb_gene_name": [{"value": "KCSA"}]}]}],
             "nonpolymer_entities": [{"rcsb_nonpolymer_entity": {"pdbx_description": "Paxilline"},
                                      "nonpolymer_comp": {"chem_comp": {"id": "PAX"},
                                                          "rcsb_chem_comp_synonyms": [{"name": "Pax", "provenance_source": "Author"}]}}]}
    _merge(det, extra)
    e = det["polymer_entities"][0]
    assert e["rcsb_polymer_entity"]["pdbx_mutation"] == "E71A" and e["entity_poly"]["rcsb_sample_sequence_length"] == 99
    assert e["rcsb_entity_source_organism"][0]["rcsb_gene_name"] == [{"value": "KCSA"}]
    assert det["nonpolymer_entities"][0]["rcsb_nonpolymer_entity"]["pdbx_description"] == "Paxilline"


def test_structure_that_only_lacks_a_ligand_says_what_it_has():
    both = entry("9GGA", "MOR bound with DAMGO and BMS986187", [entity("Mu-type opioid receptor", ["P35372"])],
                 [ligand("DAM", "DAMGO"), ligand("A1BM", "(3R)-x-[1,2]-y")])
    one = entry("9GGB", "MOR bound with DAMGO", [entity("Mu-type opioid receptor", ["P35372"])], [ligand("DAM", "DAMGO")])
    assert differences([("9GGA", both), ("9GGB", one)], {"P35372"})["9GGB"] == "with bound DAMGO"


def test_fewer_ligands_and_receptor_alone_under_a_g_protein_complex():
    # Curator feedback on 9PU5: with three titles the leftover title words ('MOR', 'MOR-Gi1
    # complex protein') used to win over what the PDB data says differs.
    mor = entity("Mu-type opioid receptor", ["P35372"])
    g = [entity("Guanine nucleotide-binding protein G(i) subunit alpha-1", ["P63096"], 354),
         entity("Guanine nucleotide-binding protein G(I)/G(S)/G(T) subunit beta-1", ["P62873"], 340)]
    damgo = entity("DAMGO", length=5)
    bms = ligand("A1D6B", "3,3,6,6-tetramethyl-9-[4-[(2-methylphenyl)methoxy]phenyl]-xanthene-1,8-dione")
    lead = entry("9GGA", "Cryo-EM structure of human MOR-Gi1 complex protein bound with DAMGO and BMS986187",
                 [mor, damgo] + g, [bms])
    alone = entry("9GGB", "Cryo-EM structure of MOR bound with DAMGO", [mor, damgo])
    fewer = entry("9GGC", "Cryo-EM structure of MOR-Gi1 complex protein bound with DAMGO", [mor, damgo] + g)
    d = differences([("9GGA", lead), ("9GGB", alone), ("9GGC", fewer)], {"P35372"})
    assert d["9GGC"] == "with bound DAMGO"
    assert d["9GGB"] == "with bound DAMGO, receptor-only"
    # When every related structure is the receptor alone, the lines do not repeat it.
    alone2 = entry("9GGF", "Cryo-EM structure of MOR bound with DAMGO, state 2", [mor, damgo])
    d = differences([("9GGA", lead), ("9GGB", alone), ("9GGF", alone2)], {"P35372"})
    assert "receptor-only" not in d["9GGB"] + d["9GGF"]
    # A transporter without the lead's partner is not called 'receptor-only'.
    t = entity("Sodium/glucose cotransporter 2", ["P31639"])
    lead = entry("9GGD", "SGLT2 in complex with Gi and drug A", [t] + g, [ligand("AAA", "drug A")])
    rel = entry("9GGE", "SGLT2 with drug B", [t], [ligand("BBB", "drug B")])
    assert "receptor-only" not in differences([("9GGD", lead), ("9GGE", rel)], {"P31639"})["9GGE"]



# ---------------------------------------------------------------- review fixes

def channel(pdb, title, mutation=None, res=3.0, ligands_=()):
    return entry(pdb, title, [entity("Transient receptor potential cation channel subfamily V member 3", ["Q8NET8"],
                                     mutation=mutation, gene="TRPV3")], ligands_, res)


def test_siblings_never_share_a_line_when_their_titles_differ():
    lead = channel("9PJ6", "Inactivated-state structure of wild-type human TRPV3 purified in GDN detergent")
    rel = [("13LQ", channel("13LQ", "Structure of human TRPV3-G568D mutant in the 4-fold symmetrical open state", "G568D")),
           ("13LT", channel("13LT", "Structure of human TRPV3-G568D mutant in the 2-fold symmetrical open state", "G568D")),
           ("13LN", channel("13LN", "Structure of human TRPV3-Q580P mutant in the inactivated state", "Q580P")),
           ("13LX", channel("13LX", "Structure of human TRPV3-G568D mutant, open state, dataset alpha", "G568D")),
           ("13LY", channel("13LY", "Structure of human TRPV3-G568D mutant, open state, dataset beta", "G568D"))]
    d = differences([("9PJ6", lead)] + rel, {"Q8NET8"})
    assert d["13LQ"] == "G568D mutant, 4-fold symmetrical open state"
    assert d["13LT"] == "G568D mutant, 2-fold symmetrical open state"
    assert d["13LN"] == "Q580P mutant, inactivated state"  # curators' word, no longer lost
    # Same mutation and state: the title words that differ are added.
    assert d["13LX"].endswith("alpha") and d["13LY"].endswith("beta")
    titles = {p: det["struct"]["title"] for p, det in rel}
    lines = [d[p] for p in titles]
    assert len(set(lines)) == len(lines)


def test_state_words_numbered_conformations_and_time_points():
    # The title's noun is kept: 'conformation' stays 'conformation' (240 vs 19), 'form' stays 'form'.
    assert title_facets("hOCT1 in inward facing partially open 2 conformation")["state"] == \
        ["inward facing partially open conformation 2"]
    assert title_facets("Transporter Y in the inward-open form")["state"] == ["inward-open form"]
    assert title_facets("Channel Z in Closed Conformation")["state"] == ["closed conformation"]
    # A nucleotide state given as an adjective is copied as written, never 'with bound GTP'.
    assert title_facets("Receptor-Gi Complex, Nucleotide Free")["state"] == ["nucleotide free"]
    assert title_facets("Receptor-Gi complex, GTP-Bound, G-ACT-2")["state"] == ["GTP-bound"]
    assert title_facets("Primed-state naloxone-mu opioid receptor-Gi complex")["state"] == ["primed state"]
    for word in ("latent", "unlatched", "engaged", "inactivated"):
        assert title_facets(f"Receptor X in the {word} state")["state"] == [f"{word} state"]
    assert title_facets("Tetrameric 5-HT3A receptor in Salipro (apo, asymmetric)")["state"][-1] == "asymmetric"
    assert title_facets("Na+-PPase 300-seconds post reaction initiation")["delay"] == ["300 seconds"]
    assert title_facets("Na+-PPase 0-60-seconds post reaction initiation")["delay"] == ["0-60 seconds"]
    assert "state" not in title_facets("FepE closed 9 subunit complex C9 symmetry") or \
        title_facets("FepE closed 9 subunit complex")["state"] == ["closed state"]


def test_title_word_fallback_drops_measurements_and_filler():
    t = ["Photosystem II dark-stable (0F, S1 rich) at 1.97 Angstrom obtained from conventional data at 9.5 keV",
         "Photosystem II one-flash (1F, S2 rich) at 2.10 Angstrom obtained from anomalous data at 9.5 keV",
         "Photosystem II dark-stable (0F, S1 rich) at 2.16 Angstrom obtained from anomalous data at 7.1 keV"]
    assert _distinct_title(t, 0, "") == "dark-stable 0F S1, conventional"
    assert _distinct_title(t, 1, "") == "one-flash 1F S2, anomalous"
    assert _distinct_title(["Flagellar motor in situ, inner ring", "Flagellar motor in situ, outer ring"], 0, "") == "inner"
    assert _distinct_title(["KCNQ2/3 with 2:2 stoichiometry", "KCNQ2/3 with 3:1 stoichiometry"], 0, "") == "with 2:2"
    assert _distinct_title(["ABCB4 in presence of elacridar", "ABCB4 in presence of zosuquidar"], 0, "") == "elacridar"
    assert _distinct_title(["BR light dataset at 2493 GW/cm2", "BR light dataset at 342 GW/cm2"], 0, "") == "2493 GW/cm2"


def test_partner_labels_are_never_plain_words():
    pep = {"rcsb_polymer_entity": {"pdbx_description": "N-terminal fragment of the engineered fractalkine CX3CL1.44"}}
    assert _said(pep, "Structure of the X-Y complex in the E-state") is None
    nup = {"rcsb_polymer_entity": {"pdbx_description": "Nuclear pore complex protein Nup155"}}
    assert _said(nup, "Integrative structure of the human nuclear pore complex nuclear basket") is None
    assert _said(nup, "Structure of the Nup155 complex") == "Nup155"
    # A 9XH2-like lead: the G protein named from the title (Gq) and from the chains (Gi) of a chimera is one
    # partner, and the peptide keeps a real name, so related lines give only what differs.
    rec = entity("US28 GPCR", ["P69332"], 350)
    g_a = entity("Guanine nucleotide-binding protein G(i) subunit alpha-1", [], 354)
    lig = entity("N-terminal fragment of the engineered fractalkine CX3CL1.44", ["P78423"], 80)
    lead = entry("9XH2", "Structure of US28 bound to CX3CL1 in complex with Gq", [rec, g_a, lig])
    rel = [("9XIX", entry("9XIX", "US28-CX3CL1 complex in the C-state", [rec, g_a, lig])),
           ("9XIY", entry("9XIY", "US28-CX3CL1 complex in the T2C-state with GDP", [rec, g_a, lig],
                          [ligand("GDP", "GUANOSINE-5'-DIPHOSPHATE")]))]
    m = build(lead, {"P69332"}, rel)
    assert "the" not in m["name"].split() and "G<sub>i</sub>" not in m["description"]
    assert "CX3CL1" in m["name"]


def test_names_from_pdb_entities_are_clean():
    assert _clean_name("2-oxoglutarate receptor 1,2-oxoglutarate receptor 1,2-oxoglutarate receptor 1,Fusion protein,"
                       "Maltose/maltodextrin-binding periplasmic protein") == "2-oxoglutarate receptor 1"
    assert _clean_name("Beta-2 adrenergic receptor,D(1A) dopamine receptor,Engineered oplophorus-luciferin "
                       "2-monooxygenase catalytic subunit") == "Beta-2 adrenergic receptor, D(1A) dopamine receptor"
    assert _clean_name("Inositol 1,4,5-trisphosphate receptor type 1") == "Inositol 1,4,5-trisphosphate receptor type 1"
    # PDB charges become superscripts; no gene symbol before a list of fused parts.
    e = entry("9AAG", "Structure of apo CLCN3", [entity("H(+)/Cl(-) exchange transporter 3", ["Q1"], gene="CLCN3")])
    assert build(e, {"Q1"})["name"] == "CLCN3 H<sup>+</sup>/Cl<sup>-</sup> exchange transporter 3, apo form"
    # The gene goes first as the title spells it (also after a species prefix), else the symbol the
    # title gives in brackets (not a mutation), else the gene itself.
    e = entry("9AAK", "Structure of apo CLC-3", [entity("H(+)/Cl(-) exchange transporter 3", ["Q1"], gene="CLCN3")])
    assert build(e, {"Q1"})["name"] == "CLCN3 H<sup>+</sup>/Cl<sup>-</sup> exchange transporter 3, apo form"
    e = entry("9AAL", "Widget channel 7.1 (Wdg7.1) in nanodiscs", [entity("Widget channel 13", ["Q1"], gene="WDGJ13")])
    assert pdb_name(e["polymer_entities"], e["struct"]["title"]) == "Wdg7.1 Widget channel 13"
    e = entry("9AAM", "Plant widget transporter AtWiT2.1", [entity("Widget transporter 2.1", ["Q1"], gene="WIT2-1")])
    assert pdb_name(e["polymer_entities"], e["struct"]["title"]) == "WiT2.1 Widget transporter 2.1"
    e = entry("9AAN", "Widget transporter (R477S)", [entity("Widget transporter 5", ["Q1"], gene="WDT5")])
    assert pdb_name(e["polymer_entities"], e["struct"]["title"]) == "WDT5 Widget transporter 5"
    e = entry("9AAH", "x", [entity("Beta-2 adrenergic receptor,D(1A) dopamine receptor", ["Q1"], gene="ADRB2")])
    assert pdb_name(e["polymer_entities"]) == "Beta-2 adrenergic receptor, D(1A) dopamine receptor"
    # Two state words become one 'X, Y state'; the same position is never mutated twice.
    e = entry("9AAI", "GlyT2 in the inward-open, substrate-free state", [entity("Glycine transporter 2", ["Q1"])])
    assert build(e, {"Q1"})["name"] == "Glycine transporter 2, inward-open, substrate-free state"
    e = entry("9AAJ", "RyR1 I4657M/G4819E mutant", [entity("Ryanodine receptor 1", ["Q1"], mutation="C4657M,G4819E")])
    assert facets(e, {"Q1"})["mut"] == ["I4657M", "G4819E"]


def test_ligand_names_as_curators_write_them(monkeypatch):
    # How names are written, whatever the learned usage says about naming them: here
    # small molecules are always named and cofactors never.
    always = {"n": 100, "named": 100, "n_title": 50, "named_title": 50}
    never = {"n": 100, "named": 0, "n_title": 50, "named_title": 0}
    usage = {"rule": {"threshold": 0.5, "prior": 2.0}, "overall": always, "comps": {},
             "classes": {"drug": {"all": always, "rare": always}, "additive": {"all": always, "rare": always},
                         "cofactor": {"all": never, "rare": never}, "lipid": {"all": never, "rare": never}}}
    monkeypatch.setattr("mpstruc.ligands.load_usage", lambda path=None: usage)
    e = entry("9DDB", "TIR1 dimer with auxin", [entity("TIR1", ["Q1"])],
              [ligand("IAC", "1H-INDOL-3-YLACETIC ACID", ["INDOLE ACETIC ACID"])])
    # The title's own word wins over the chemical name.
    assert facets(e, {"Q1"})["bound"] == ["auxin"]
    e = entry("9DDC", "Pump in complex with imidodiphosphate", [entity("Pump", ["Q1"])],
              [ligand("2PN", "IMIDODIPHOSPHORIC ACID")])
    assert [lab for _, lab, _ in ligands(e)] == ["imidodiphosphate"]
    e = entry("9DDD", "Receptor X structure", [entity("Receptor X", ["Q1"])],
              [ligand("NCT", "(S)-(-)-NICOTINE"), ligand("6BA", "N-BENZYL-9H-PURIN-6-AMINE"),
               ligand("FES", "FE2/S2 (INORGANIC) CLUSTER")])
    labels = [lab for _, lab, _ in ligands(e)]
    assert "nicotine" in labels and "N-benzyl-9H-purin-6-amine" in labels  # locants keep their capitals
    e = entry("9DDE", "Photosystem II", [entity("Photosystem II protein D1", ["Q1"])],
              [ligand("LNL", "alpha-linolenic acid"), ligand("ZZM", "(2S)-x-propyl octadecanoate",
                                                          ["monogalactosyl-diacylglycerol"])])
    assert ligands(e) == []  # lipids and fatty acids, by any of their names


def test_peptides_by_sequence_and_large_complex_subunits():
    pep = entity("LYS-LYS-PRO-TYR-ILE-LEU", [], 6)
    rec = entity("Neurotensin receptor type 1", ["P30989"], gene="NTSR1")
    e = entry("9VAA", "NTSR1-Gi complex", [rec, pep])
    assert facets(e, {"P30989"})["bound"] == ["peptide"]
    e = entry("9VAB", "NTSR1 bound to neurotensin", [rec, pep])
    assert facets(e, {"P30989"})["bound"] == ["neurotensin"]  # the title's name for it
    psii = [entity(f"Photosystem II reaction center protein {x}", [f"P{i}"], 300) for i, x in enumerate("ABCD")]
    e = entry("9XK3", "Photosystem II supercomplex", psii + [entity("Os02g0581100 protein", ["Q9"], 90)])
    f = facets(e, {"P0", "P1", "P2", "P3"})
    assert f["bound"] == [] and f["cplx"] == []
    # Another subunit of the same ABC transporter is not 'in complex with'.
    abc = entry("9Q2N", "PmtCD in nanodisc", [entity("Phenol-soluble modulin export ABC transporter permease subunit PmtD",
                                                     ["Q2FWX0"]), entity("ABC transporter ATP-binding protein", ["Q2FWW9"])])
    assert facets(abc, {"Q2FWX0"})["cplx"] == []


def test_g_protein_subtype_spelling_is_not_a_difference():
    def mor(pdb, title, g_desc):
        return entry(pdb, title, [entity("Mu-type opioid receptor", ["P35372"]), entity(g_desc, [], 354)])
    lead = mor("9PXV", "Nucleotide-free naloxone-mu opioid receptor Gi1 complex",
               "Guanine nucleotide-binding protein G(i) subunit alpha-1")
    rel = [(p, mor(p, f"{s}-state naloxone-mu opioid receptor-Gi complex",
                   "Guanine nucleotide-binding protein G(i) subunit alpha-1"))
           for p, s in (("9PXW", "Latent"), ("9PXX", "Unlatched"), ("9PXY", "Primed"))]
    d = differences([("9PXV", lead)] + rel, {"P35372"})
    assert d == {"9PXV": "nucleotide-free", "9PXW": "latent state", "9PXX": "unlatched state",
                 "9PXY": "primed state"}


def test_markup_from_pdb_text_is_balanced_and_escaped():
    assert _esc("Ca<sup>2+</sup> and x<sub>2</sub>") == "Ca<sup>2+</sup> and x<sub>2</sub>"
    assert _esc("foo<sub>bar") == "foobar"  # an unclosed tag is dropped, never restored
    assert _esc("a < b > c & d") == "a &lt; b &gt; c &amp; d"
    bad = "<img src=x onerror=alert(1)>"
    lead = entry("9AAA", f"Channel X <sub>bound to foo", [entity(f"Channel X {bad}", ["P1"])],
                 [ligand("ZZZ", "foo<sub>bar"), ligand("ZZY", "a<b & c>d")])
    rel = entry("9AAB", f"Channel X with </sup>{bad} & Ca2+", [entity("Channel X", ["P1"])],
                [ligand("QQQ", "x</sub><img src=y onerror=alert(2)>")])
    m = build(lead, {"P1"}, [("9AAB", rel)], {"group": [("9AAB", rel)]})
    for text in (m["name"], m["description"], m["relatedLine"]):
        assert "<img" not in text and "<script" not in text
        assert text.count("<sub>") == text.count("</sub>") and text.count("<sup>") == text.count("</sup>")


# ---------------------------------------------------------------- ideas ported from PR #4

def test_base_name_keeps_entities_capitals_and_cuts_at_the_setting():
    # An entity's ';' does not end the name, and a capital 'A' is part of it, not 'a'.
    assert base_name("Lanosterol 14&alpha;-demethylase with bound lanosterol") == "Lanosterol 14&alpha;-demethylase"
    assert base_name("&alpha;-hemolysin, M113F mutant") == "&alpha;-hemolysin"
    assert base_name("Monoamine Oxidase A with bound Harmine") == "Monoamine Oxidase A"
    # 'in a nanodisc', 'in DMPC ...' describe the sample, not the protein (PR #4's stem()).
    assert base_name("TolC outer membrane protein in a nanodisc with colicin E1 fragment") == \
        "TolC outer membrane protein"
    assert base_name("AlkL passive importer of hydrophobic molecules in DMPC lipid bilayer") == \
        "AlkL passive importer of hydrophobic molecules"


def test_family_name_uses_the_most_common_spelling():
    fam = [("Dopamine D<sub>3</sub> receptor with bound eticlopride", "2010"),
           ("Dopamine D<sub>3</sub> receptor - G<sub>i</sub> complex", "2020"),
           ("Dopamine D3 receptor - mini G<sub>o</sub> complex", "2025")]
    assert family_base(fam) == "Dopamine D<sub>3</sub> receptor"


def test_systematic_ligand_name_gives_way_to_the_title_name():
    ch = entity("Transient receptor potential cation channel subfamily V member 3", ["Q8NET8"])
    e = entry("8V6N", "TRPV3 in complex with 2-APB in the open state", [ch],
              [ligand("2AB", "2-aminoethyl diphenylborinate")])
    assert facets(e, {"Q8NET8"})["bound"] == ["2-APB"]
    # A ligand known only by its ID claims the title's name before a systematic one does.
    enz = entity("Dihydroorotate dehydrogenase (quinone), mitochondrial", ["Q08210"])
    e = entry("9DLY", "Plasmodium falciparum dihydroorotate dehydrogenase bound with Inhibitor DSM1211 "
              "((R)-3-(amino(6-(trifluoromethyl)pyridin-3-yl)methyl)-4-cyclopropyl-2,6-dihydro-7H-pyrazolo[3,4-c]"
              "pyridin-7-one)", [enz],
              [ligand("OG6", "6-Formyl-uracil hydrate"),
               ligand("A1A6E", "(3R)-3-[amino-[6-(trifluoromethyl)pyridin-3-yl]methyl]-4-cyclopropyl-6-ethyl-2-"
                               "methyl-2,6-dihydro-7H-pyrazolo[3,4-c]pyridin-7-one")])
    assert "DSM1211" in facets(e, {"Q08210"})["bound"]


def test_bril_and_its_antibodies_are_never_partners():
    rec = entity("G-protein coupled receptor 84", ["Q9NQS5"], gene="GPR84")
    bril = entity("Soluble cytochrome b562", ["P0ABE7"], 116)
    fab_h = entity("BAG2 anti-BRIL Fab Heavy chain", [], 230)
    fab_l = entity("BAG2 anti-BRIL Fab Light chain", [], 215)
    anti_fab = entity("anti-Fab nanobody", [], 130)
    e = entry("9V6T", "GLPG1205-bound GPR84 receptor with BRIL and BAG2", [rec, bril, fab_h, fab_l, anti_fab],
              [ligand("A1D2X", "GLPG1205")])
    f = facets(e, {"Q9NQS5"})
    assert f["cplx"] == [] and f["ab"] == [] and f["g"] == []
    # A systematic entity name is rewritten from the title's short name (SYSTEMATIC).
    assert build(e, {"Q9NQS5"})["name"] == "GPR84 receptor with bound GLPG1205"
    # BRIL fused into the protein's own chain is dropped from its name.
    assert _clean_name("Adenosine receptor A2a/Soluble cytochrome b562/Adenosine receptor A2a chimera") == \
        "Adenosine receptor A2a"
    assert _clean_name("Type-1 angiotensin II receptor Soluble cytochrome b562 complex") == \
        "Type-1 angiotensin II receptor"
    assert _clean_name("Soluble cytochrome b562 and Glucagon receptor chimera") == "Glucagon receptor"
    assert _clean_name("OaVMAT2-BRIL") == "OaVMAT2"
    assert _clean_name("NorA-BRIL(3A) fusion") == "NorA"
    assert _clean_name("anti-BRIL Fab Heavy chain") == "anti-BRIL Fab Heavy chain"
    # The fusion tag's gene (GFP, cybC) never goes before the protein's name; when the PDB
    # lists it first, no gene is added (curators do not put the gene before a spelled-out name).
    fused = entity("Green fluorescent protein,G-protein coupled receptor 55,Soluble cytochrome b562",
                   ["P42212", "Q9Y2T6", "P0ABE7"], 741)
    fused["rcsb_entity_source_organism"][0]["rcsb_gene_name"] = [{"value": "GFP"}, {"value": "GPR55"}]
    assert pdb_name([fused]) == "G-protein coupled receptor 55"


def test_g_protein_coupled_receptor_is_not_a_g_protein():
    rec = entity("G-protein coupled receptor 3", ["P46089"], gene="GPR3")
    e = entry("9XXX", "Orphan G protein-coupled receptor GPR3 in the apo state", [rec])
    assert build(e, {"P46089"})["name"] == "GPR3 receptor, apo state"  # the title's short name and noun
    partner = entity("G-protein coupled receptor 55", [], 400)  # a non-core GPCR chain
    e = entry("9XXY", "GPR55 with partner", [rec, partner])
    assert facets(e, {"P46089"})["g"] == []


def test_detergents_are_not_ligands():
    for cid, name in [("1N7", "CHAPSO"), ("CPS", "3-[(3-CHOLAMIDOPROPYL)DIMETHYLAMMONIO]-1-PROPANESULFONATE"),
                      ("A1H8K", "fluorinated fos-choline-8"), ("TRT", "FRAGMENT OF TRITON X-100"),
                      ("ZZZ", "CHAPSO")]:
        e = entry("24JS", "Voltage-gated sodium channel NavAb N49K mutant", [entity("NavAb", ["A8EVM5"])],
                  [ligand(cid, name)], method="X-RAY DIFFRACTION")
        assert ligands(e) == [], name


def test_add_listings_reuses_the_name_of_entries_with_the_same_proteins(monkeypatch):
    from mpstruc import automation, listing, rcsb
    from mpstruc.model import load
    db = load(str(automation.ROOT / "fixtures" / "mpstruc_2026-10-02.xml"))
    mao = [e for e in db.entries() if e.pdbCode.upper() in ("1O5W", "2BXR", "2Z5X")]
    assert len(mao) == 3
    summaries = {e.pdbCode.upper(): {"core": {"P21397"}} for e in mao}
    new = entry("9MAO", "Human monoamine oxidase A (MAOA) in complex with harmine",
                [entity("Amine oxidase [flavin-containing] A", ["P21397"], 527, gene="MAOA")],
                [ligand("HRM", "7-METHOXY-1-METHYL-9H-BETA-CARBOLINE", ["harmine"])], 2.2, "X-RAY DIFFRACTION")
    monkeypatch.setattr(rcsb, "entry_details", lambda ids: {i: (new if i == "9MAO" else None) for i in ids})
    monkeypatch.setattr(listing, "enrich", lambda d: d)
    props = [{"pdb": "9MAO", "placement": "new", "uniprot": ["P21397"]}]
    automation.add_listings(props, db, summaries)
    assert props[0]["mp"]["name"] == "Monoamine Oxidase A with bound harmine"
    # No mpstruc entry has exactly these proteins: the PDB's own name is used.
    props = [{"pdb": "9MAO", "placement": "new", "uniprot": ["P21397", "Q99999"]}]
    automation.add_listings(props, db, summaries)
    assert props[0]["mp"]["name"].startswith("MAOA Amine oxidase")


def test_title_names_for_a_systematic_ligand_must_fit_it():
    # Regressions from review: a title word went to a ligand known only by a systematic name.
    # 9VMN: 'KG-OXGR1' is part of the receptor's own name, not the ligand.
    rec = entity("2-oxoglutarate receptor 1", ["Q96P68"], gene="OXGR1")
    gq = entity("Guanine nucleotide-binding protein G(q) subunit alpha isoforms short", [], 380)
    e = entry("9VMN", "Cryo-EM structure of the a-KG-OXGR1-Gq complex", [gq, rec],
              [ligand("AKG", "2-OXOGLUTARIC ACID")])
    assert facets(e, {"Q96P68"})["bound"] == ["2-oxoglutaric acid"]
    # 9M8V: 'dimer' describes the sample.
    gpr3 = entity("Soluble cytochrome b562,G-protein coupled receptor 3", ["P0ABE7", "P46089"], gene="GPR3")
    e = entry("9M8V", "dimer-GPR3-Gs complex", [gpr3],
              [ligand("1DO", "1-DODECANOL"), ligand("A1EM2", "N-[(4-chloranyl-2-propan-2-yloxy-phenyl)methyl]-5-"
                                                            "phenyl-[1,2,4]triazolo[1,5-a]pyrimidin-7-amine")])
    assert "dimer" not in facets(e, {"P46089"})["bound"]
    # 7X05: the title names a different molecule (the product), not the bound UDP.
    chs = entity("Chitin synthase", ["G4Z2L3"], 900)
    for title in ("CryoEM structure of chitin synthase 1 from Phytophthora sojae complexed with the nascent "
                  "chitooligosaccharide", "Chitin synthase 1 complexed with chitooligosaccharide"):
        e = entry("7X05", title, [chs], [ligand("MN", "MANGANESE (II) ION"), ligand("UDP", "URIDINE-5'-DIPHOSPHATE")])
        assert facets(e, {"G4Z2L3"})["bound"] == ["uridine-5'-diphosphate"], title
    # 27RF: 'with bound PHQ' gives 'PHQ', not 'bound PHQ'.
    serca = entity("Sarcoplasmic/endoplasmic reticulum calcium ATPase 1", ["P04191"], 994)
    e = entry("27RF", "Crystal structure of SR Ca2+-ATPase in E2(TG) with bound PHQ", [serca],
              [ligand("NA", "SODIUM ION"), ligand("A1MHS", "2-phenyl-hydroquinone")], 2.5, "X-RAY DIFFRACTION")
    assert facets(e, {"P04191"})["bound"] == ["PHQ"]
    assert "bound PHQ" not in title_names("SR Ca2+-ATPase in E2(TG) with bound PHQ")
    # A common name sharing a stem with the PDB's name still wins ('propylamine' for '3-aminopropane').
    elic = entity("Erwinia chrysanthemi ligand-gated ion channel", ["P0C7B7"])
    e = entry("9NH4", "ELIC with propylamine in spNW25 nanodiscs", [elic], [ligand("A1X", "3-aminopropane")])
    assert facets(e, {"P0C7B7"})["bound"] == ["propylamine"]


def test_base_name_cuts_before_beta_arrestin_and_setting_words():
    assert base_name("M2 muscarinic acetylcholine receptor-&beta;-arrestin complex in a nanodisc") == \
        "M2 muscarinic acetylcholine receptor"
    assert base_name("Neurotensin receptor 1 - &beta;-arrestin 1 complex") == "Neurotensin receptor 1"
    assert base_name("RyR1 ryanodine receptor embedded in a lipid bilayer, primed model") == "RyR1 ryanodine receptor"
    assert base_name("MsbA Lipid &quot;flippase&quot; with bound AMPPNP") == "MsbA Lipid &quot;flippase&quot;"
    assert base_name("SecYE&beta; translocon") == "SecYE&beta; translocon"


def test_bril_chimera_with_several_parts_cleans_to_one_name():
    assert _clean_name("Adenosine receptor A2a/Soluble cytochrome b562/Adenosine receptor A2a chimera,"
                       "Soluble cytochrome b562,Adenosine receptor A2a") == "Adenosine receptor A2a"
    assert _clean_name("Inositol 1,4,5-trisphosphate receptor,Soluble cytochrome b562") == \
        "Inositol 1,4,5-trisphosphate receptor"


def test_maltose_binding_protein_is_a_real_partner_of_malfgk2():
    core = {"P02916", "P68183", "P68187"}
    ents = [entity("Maltose transport system permease protein MalF", ["P02916"], 514),
            entity("Maltose transport system permease protein MalG", ["P68183"], 296),
            entity("Maltose/maltodextrin import ATP-binding protein MalK", ["P68187"], 371)]
    mbp = entity("Maltose-binding periplasmic protein", ["P0AEX9"], 370)
    atp = [ligand("ATP", "ADENOSINE-5'-TRIPHOSPHATE")]
    free = entry("9ZZY", "Crystal structure of the maltose transporter MalFGK2 in the inward-facing state",
                 ents, atp, 2.8, "X-RAY DIFFRACTION")
    bound = entry("9ZZZ", "Crystal structure of the maltose transporter MalFGK2 in complex with MBP in the "
                  "outward-facing state", ents + [mbp], atp, 2.8, "X-RAY DIFFRACTION")
    assert facets(bound, core)["cplx"] != []
    line = build(free, core, [("9ZZZ", bound)])["description"]
    assert "in complex with" in line and "9ZZZ" in line
    # A separate BRIL chain is still never a partner.
    bril = entity("Soluble cytochrome b562", ["P0ABE7"], 116)
    assert facets(entry("9ZZX", "MalFGK2 with BRIL", ents + [bril], atp), core)["cplx"] == []


def test_between_is_not_a_detergent():
    from mpstruc.ligands import classify
    assert classify({"name": "linker between domains"}) != "detergent"
    assert classify({"name": "tween 20"}) == "detergent" and classify({"name": "triton x-100"}) == "detergent"


def test_a_complex_is_named_from_its_title():
    # 9I4Y: a Toxoplasma cytochrome c oxidase whose chains have obscure names.
    chains = [entity(d, [f"A0A{i}"]) for i, d in enumerate([
        "Putative cytochrome C oxidase subunit IIa", "Cytochrome c oxidase polypeptide II",
        "Cytochrome C family oxidase subunit II, transmembrane domain protein", "Cytochrome c oxidase subunit 3",
        "Cg8 family protein", "Putative cytochrome c oxidase subunit", "Transmembrane protein",
        "Cytochrome c oxidase subunit 6B"])]
    e = entry("9I4Y", "Toxoplasma gondii cytochrome c oxidase from the respiratory supercomplex III2-IV", chains,
              [ligand("PER", "PEROXIDE ION")])
    core = {f"A0A{i}" for i in range(8)}
    assert build(e, core)["name"] == "Cytochrome c oxidase"
    # The subfamily's own spelling wins, and the active-site peroxide is not a bound ligand.
    known = ["Cytochrome C Oxidase, aa<sub>3</sub>", "Cytochrome bd-type oxidase"]
    assert build(e, core, context={"subgroup_names": known})["name"] == "Cytochrome C Oxidase"
    # One shared word is not a name: 'Flagellar' stays the chains' own names.
    fl = [entity("Flagellar biosynthetic protein FliQ", ["Q1"]), entity("Flagellar biosynthetic protein FliR", ["Q2"]),
          entity("Flagellar biosynthesis protein FlhA", ["Q3"])]
    assert complex_name("Flagellar export apparatus FliPQR-FlhA", fl) is None


def test_title_fallback_drops_a_final_full_stop_and_the_ph_and_keeps_with():
    t = ["CryoEM structure of native quinol dependent Nitric Oxide Reductase at pH 6.5",
         "CryoEM structure of native quinol dependent Nitric Oxide Reductase with HQE at pH 6.5",
         "CryoEM structure of native quinol dependent Nitric Oxide Reductase at pH 8.0 on gold grid."]
    assert _distinct_title(t, 1, "") == "with HQE"
    assert _distinct_title(t, 2, "") == "gold grid"


def test_three_letter_substitutions_are_mutations_in_one_letter_code():
    from mpstruc.listing import title_facets
    f = title_facets("Nitric Oxide Reductase Trp718Ala variant with quino at pH 6.5 on gold grid.")
    assert f["mut"] == ["W718A"]


def _with_host(e, host, source=None):
    for x in e["polymer_entities"]:
        if source:
            x["rcsb_entity_source_organism"][0]["ncbi_scientific_name"] = source
        x["rcsb_entity_host_organism"] = [{"ncbi_scientific_name": host}]
    return e


def test_host_is_blank_for_expression_in_the_source_organism():
    from mpstruc import listing
    # A bacterial protein made in its own species (any strain): mpstruc leaves the host blank.
    e = _with_host(entry("9HSA", "Widget porter", [entity("Widget porter", ["Q1"])]),
                   "Widgetella exemplaris BL21", "Widgetella exemplaris K-12")
    assert listing.build(e, {"Q1"})["expressedInSpecies"] is None
    # Made in another organism: the host is written.
    e = _with_host(entry("9HSB", "Widget porter", [entity("Widget porter", ["Q1"])]),
                   "Spodoptera frugiperda", "Widgetella exemplaris")
    assert listing.build(e, {"Q1"})["expressedInSpecies"]
    # Human proteins in human cells: a cell line, kept as mpstruc writes it (the site owner's choice).
    e = _with_host(entry("9HSC", "Widget porter", [entity("Widget porter", ["Q1"])]), "Homo sapiens")
    assert listing.build(e, {"Q1"})["expressedInSpecies"] == "HEK293 cells"
    # An abbreviated genus or a strain in the PDB's host name is still the source species.
    e = _with_host(entry("9HSD", "Widget porter", [entity("Widget porter", ["Q1"])]),
                   "E. coli BL21(DE3)", "Escherichia coli K-12")
    assert listing.build(e, {"Q1"})["expressedInSpecies"] is None
    # Another species of the same genus is a real host.
    e = _with_host(entry("9HSE", "Widget porter", [entity("Widget porter", ["Q1"])]),
                   "Escherichia albertii", "Escherichia coli K-12")
    assert listing.build(e, {"Q1"})["expressedInSpecies"]


def test_same_species_ignores_strains_abbreviations_and_cell_lines():
    from mpstruc.template_rules import same_species
    same = [("Escherichia coli K-12", "E. coli BL21(DE3)"), ("E.coli", "Escherichia coli"), ("E coli", "escherichia coli"),
            ("HEK293 cells", "Homo sapiens"), ("Homo sapiens (HEK293)", "Homo sapiens"), ("human", "Homo sapiens"),
            ("<i>Thermus thermophilus</i> HB8", "T. thermophilus"), ("Sf9 cells", "Spodoptera frugiperda"),
            ("Mycobacteroides abscessus subsp. abscessus", "Mycobacteroides abscessus"),
            ("Synechocystis sp. PCC 6803", "Synechocystis sp. PCC 6803"), ("<i>S. cerevisiae</i>", "Saccharomyces cerevisiae S288C"),
            ("Expi293F cells", "Homo sapiens"), ("HEK293S GnTI- cells", "Homo sapiens"), ("293 GnTI- cells", "Homo sapiens"),
            ("Expi 293 cells", "Homo sapiens"), ("293T cells", "Homo sapiens")]
    differ = [("Escherichia coli", "Escherichia albertii"), ("Synechocystis sp. PCC 6803", "Synechococcus sp. PCC 7002"),
              ("Spodoptera frugiperda", "Homo sapiens"), ("Human immunodeficiency virus 1", "Homo sapiens"),
              ("Bacillus subtilis", "Brevibacillus subtilis"), ("Mus musculus", "Homo sapiens"), ("", "Homo sapiens"), (None, None)]
    for a, b in same:
        assert same_species(a, b) and same_species(b, a), (a, b)
    for a, b in differ:
        assert not same_species(a, b) and not same_species(b, a), (a, b)


def test_host_for_drops_the_listing_species():
    from mpstruc.listing import host_for
    assert host_for("Escherichia coli", "E. coli") is None
    assert host_for("Homo sapiens", "HEK293 cells") == "HEK293 cells"
    assert host_for("Homo sapiens", "Expi293F cells") == "Expi293F cells"
    assert host_for("Homo sapiens", "Homo sapiens (HEK293)") == "Homo sapiens (HEK293)"
    assert host_for("Spodoptera frugiperda", "Sf9 cells") == "Sf9 cells"
    assert host_for("Homo sapiens", "Homo sapiens") is None
    assert host_for("Escherichia coli K-12", "E. coli BL21(DE3)") is None
    assert host_for("Synechocystis sp. PCC 6803", "Synechocystis sp. PCC 6803") is None
    assert host_for("Homo sapiens", "S. frugiperda") == "S. frugiperda"
    assert host_for(None, "E. coli") == "E. coli"
    assert host_for("Escherichia coli", None) is None


def test_is_cell_line():
    from mpstruc.template_rules import is_cell_line
    for h in ("HEK293 cells", "HEK293S GnTI- cells", "Expi293F cells", "293T cells", "Homo sapiens (HEK293)", "Sf9 cells"):
        assert is_cell_line(h), h
    for h in ("Homo sapiens", "E. coli", "Escherichia coli BL21(DE3)", "Synechocystis sp. PCC 6803", "Chocolate", "", None):
        assert not is_cell_line(h), h


def test_title_fallback_splits_glued_states_and_keeps_prepositions():
    t = ["Widget pump in liposomes, state1", "Widget pump in liposomes, state2",
         "Widget pump under ion gradient condition, State3A"]
    assert _distinct_title(t, 1, "") == "in liposomes, state 2"  # a setting keeps its connective
    assert _distinct_title(t, 2, "") == "under ion gradient condition, state 3A"
    # A lone letter or number, or data-collection words only, is no line.
    assert _distinct_title(["widget C complex with 3", "widget D complex with 4"], 0, "") is None
    assert _distinct_title(["Serial synchrotron crystallography structure of a widget using a chip-based platform",
                            "Crystal structure of a widget"], 0, "") is None


def test_related_line_with_nothing_but_the_dataset_is_the_resolution():
    from mpstruc.listing import _line
    assert _line("additional structure", 2.8, "9ABC") == "2.80 &Aring;: 9ABC"
    assert _line("with bound X", 2.8, "9ABC") == "with bound X, 2.80 &Aring;: 9ABC"


def test_a_ligand_the_title_names_by_its_code_keeps_the_code(monkeypatch):
    from mpstruc import ligands as ligand_rules
    monkeypatch.setattr(ligand_rules, "decide", lambda rec, mentioned: {"decision": "named", "why": "", "name": "x"})
    e = entry("9OAX", "Widget transporter bound with WXQ", [entity("Widget transporter", ["Q1"])],
              [ligand("WXQ", "WIDGETOACETATE ION")])
    assert facets(e, {"Q1"})["bound"] == ["WXQ"]
    e = entry("9OAY", "Widget transporter bound with widgetoacetate", [entity("Widget transporter", ["Q1"])],
              [ligand("WXQ", "WIDGETOACETATE ION")])
    assert facets(e, {"Q1"})["bound"] == ["widgetoacetate"]


def test_related_lines_do_not_repeat_the_leads_membrane_mimetic():
    group = [("9LP0", entry("9LP0", "Widget pump in liposomes, state1", [entity("Widget pump", ["Q1"])])),
             ("9LP1", entry("9LP1", "Widget pump in liposomes, state2", [entity("Widget pump", ["Q1"])])),
             ("9LP2", entry("9LP2", "Widget pump, state3", [entity("Widget pump", ["Q1"])]))]
    d = differences(group, {"Q1"})
    assert "liposome" not in d["9LP1"]


def test_glued_antibody_names_are_antibodies_and_helpers_are_left_out():
    from mpstruc.listing import _is_antibody, partners
    assert _is_antibody("Nanobody35") and _is_antibody("Fab30L heavy chain") and _is_antibody("Megabody25")
    assert not _is_antibody("NDUFAB1-alpha") and not _is_antibody("Fatty acid-binding protein FABP4")
    e = entry("9AB1", "Widget receptor-Gq complex", [entity("Widget receptor", ["Q1"]), entity("Nanobody35", length=130)])
    assert partners(e, {"Q1"})["antibodies"] == [] or all(not s for _, s in partners(e, {"Q1"})["antibodies"])
    assert facets(e, {"Q1"})["cplx"] == []


def test_an_antibody_is_said_by_its_clone_name_once_for_both_chains():
    e = entry("9AB2", "Widget porin bound to MAB-77X Fab", [entity("Widget porin", ["Q1"]),
                                                            entity("MAB-77X Fab light chain", length=214),
                                                            entity("MAB-77X Fab heavy chain", length=220)])
    assert facets(e, {"Q1"})["ab"] == ["MAB-77X Fab"]


def test_title_case_chemical_names_are_lower_case():
    from mpstruc.listing import _lower_name
    assert _lower_name("Succinic Acid") == "succinic acid"
    assert _lower_name("Paxilline") == "paxilline"
    assert _lower_name("ATP") == "ATP" and _lower_name("Widgetin B12") == "widgetin B12"


def test_related_lines_do_not_repeat_the_leads_g_protein(monkeypatch):
    from mpstruc import ligands as ligand_rules
    monkeypatch.setattr(ligand_rules, "decide", lambda rec, mentioned: {"decision": "named", "why": "", "name": "x"})
    gq = entity("Guanine nucleotide-binding protein G(q) subunit alpha", length=350)
    rec = lambda: entity("Widget receptor", ["Q1"])
    group = [("9GQ0", entry("9GQ0", "Widget receptor-Gq complex with widgetol", [rec(), gq], [ligand("WG1", "WIDGETOL")])),
             ("9GQ1", entry("9GQ1", "Widget receptor-Gq complex with widgetamine", [rec(), gq], [ligand("WG2", "WIDGETAMINE")])),
             ("9GQ2", entry("9GQ2", "Widget receptor with widgetol, local refinement", [rec()], [ligand("WG1", "WIDGETOL")]))]
    d = differences(group, {"Q1"})
    assert "G<sub>q</sub>" not in d["9GQ1"] and "complex" not in d["9GQ1"]


def test_construct_codes_become_words():
    from mpstruc.listing import construct_phrase
    assert construct_phrase("Cryo-EM structure of WidR(del2-25)-Gq") == "N-terminal (2-25) truncated"
    assert construct_phrase("Cryo-EM structure of WidR(FL)-Gq") == "full length"
    assert construct_phrase("Widget Δ30-45 mutant") == "Δ(30-45)"
    assert construct_phrase("Cryo-EM structure of a widget model 2-3") is None


def test_species_is_the_target_proteins_not_a_fusion_tags():
    from mpstruc.listing import _species
    e = entity("Soluble cytochrome b562,Widget receptor,LgBiT tag", ["Q1"])
    e["rcsb_entity_source_organism"] = [{"ncbi_scientific_name": n}
                                        for n in ("Escherichia coli", "Homo sapiens", "synthetic construct")]
    assert _species([e]) == "Homo sapiens"
    assert _species([entity("Widget receptor", ["Q1"])]) == "Homo sapiens"


def test_apo_noun_follows_the_title():
    e = lambda t: entry("9AP0", t, [entity("Widget transporter", ["Q1"])])
    assert facets(e("Widget transporter in the apo state"), {"Q1"})["apo_noun"] == "apo state"
    assert facets(e("Widget transporter, apo"), {"Q1"})["apo_noun"] == "apo form"


def test_a_systematic_ligand_takes_the_name_before_bound_in_the_title(monkeypatch):
    from mpstruc import ligands as ligand_rules
    monkeypatch.setattr(ligand_rules, "decide", lambda rec, mentioned: {"decision": "named", "why": "", "name": "x"})
    e = entry("9SY1", "Cryo-EM structure of Widgetonic acid bound WIDR1-Gq complex",
              [entity("Widget receptor 1", ["Q1"], gene="WIDR1")], [ligand("WZQ", "2-methylidenewidgetdioic acid")])
    assert facets(e, {"Q1"})["bound"] == ["widgetonic acid"]


def test_same_title_different_unnamed_compound_names_its_chemical_id(monkeypatch):
    from mpstruc import ligands as ligand_rules
    monkeypatch.setattr(ligand_rules, "decide", lambda rec, mentioned: {"decision": "named", "why": "", "name": "x"})
    group = [("9CI0", entry("9CI0", "Widget receptor complex", [entity("Widget receptor", ["Q1"])], [ligand("A1AA1", "WX")])),
             ("9CI1", entry("9CI1", "Widget receptor complex", [entity("Widget receptor", ["Q1"])], [ligand("A1AA2", "WY")]))]
    d = differences(group, {"Q1"})
    assert d["9CI1"] != "additional structure"


def test_method_only_line_and_word_salad():
    """Curator feedback on 33WJ / 32VC: a related line never says 'additional structure', and
    loose title words are not a description."""
    from mpstruc.listing import _line, _distinct_title_words
    # Only the method differs: 'x-ray structure, 2.70 &Aring;: 7ZL9' as mpstruc writes it.
    assert _line("x-ray: additional structure", 3.56, "33WJ") == "x-ray structure, 3.56 &Aring;: 33WJ"
    assert _line("cryo-EM: additional structure", None, "32VC") == "cryo-EM structure: 32VC"
    titles = ["Structural and functional evaluation of the classical RND efflux pumps inhibitor PAbN, a systematic study.",
              "Structure of the RND transporter MexB in complex with the reference inhibitor "
              "phenylalanine-arginine beta-naphthylamide."]
    assert _distinct_title_words(titles, 1, "", {"mexb"}) is None
    # Codes and states in several runs are still a description.
    titles = ["Respiratory complex CI:CIII2, type IA, Wild type mouse under cold temperature",
              "Respiratory complex CI:CIII2, type IB, Wild type mouse under thermoneutral temperature"]
    assert _distinct_title_words(titles, 0, "")
