"""The curators' 'Other structures reported in the same publication' line
(automation.same_paper_lists) and designed fusion partners in names
(listing.fusion_partner). All examples are invented."""
from mpstruc.automation import same_paper_lists, same_protein_test
from mpstruc.listing import base_name, build, fusion_insert, fusion_partner, fusion_phrase

DOI = "10.9999/invented.2026.1"


def cand(pdb, placement, owner=None, uniprot=("X00001",), doi=DOI, pmid=None):
    return {"pdb": pdb, "placement": placement, "ownerPdb": owner, "uniprot": list(uniprot), "doi": doi, "pmid": pmid}


# ---------------------------------------------------------------- same publication

def test_paper_on_several_proteins_lists_every_other_structure_on_each_entry():
    cands = [cand("9AA1", "daughter", "1ZZ1", ["X00001"]),
             cand("9AA2", "daughter", "2ZZ2", ["X00002"]),
             cand("9AA3", "parent", None, ["X00003"]),
             cand("9AA4", "related", "9AA3", ["X00003"]),   # another ligand of 9AA3's protein
             cand("9AA5", "related", "9AA3", ["X00003"])]
    out = same_paper_lists(cands)
    assert out["9AA1"] == ["9AA2", "9AA3", "9AA4", "9AA5"]
    # The entry with related structures lists them too, like the curators' own line.
    assert out["9AA3"] == ["9AA1", "9AA2", "9AA4", "9AA5"]
    # Related lines never get the line.
    assert "9AA4" not in out and "9AA5" not in out


def test_paper_on_one_protein_in_several_forms_gets_no_line():
    cands = [cand("9BB1", "daughter", "1ZZ1"), cand("9BB2", "related", "9BB1"), cand("9BB3", "related", "9BB1")]
    assert same_paper_lists(cands) == {}
    # Related to an mpstruc entry of the same paper: still one entry.
    cands = [cand("9BB4", "related", "1ZZ9"), cand("9BB5", "related", "1ZZ9")]
    assert same_paper_lists(cands, {"doi:" + DOI: [("1ZZ9", "G01-S001-P0001")]}) == {}


def test_two_entries_of_the_same_protein_are_one_protein():
    # Placed as two daughters (a placement question), but the same membrane protein.
    cands = [cand("9CC1", "daughter", "1ZZ1", ["X00001"]), cand("9CC2", "daughter", "1ZZ1", ["X00001"])]
    assert same_paper_lists(cands) == {}
    # A fusion carrier (T4 lysozyme) does not make another protein.
    cands = [cand("9CC1", "daughter", "1ZZ1", ["X00001"]), cand("9CC2", "daughter", "1ZZ1", ["X00001", "P00720"])]
    assert same_paper_lists(cands) == {}


def test_structures_mpstruc_lists_and_other_release_weeks_count():
    # 9DD2 was released weeks later (a sibling) and sits under another parent; 3ZZ3 (with its
    # related 3ZZ4) is already in mpstruc from the same paper, by PubMed ID only.
    cands = [cand("9DD1", "daughter", "1ZZ1", ["X00001"], pmid="40000001"),
             {**cand("9DD2", "daughter", "2ZZ2", ["X00002"], doi=None, pmid="40000001"), "sibling": {"when": "after"}}]
    index = {"pmid:40000001": [("3ZZ3", "G01-S001-P0003"), ("3ZZ4", "G01-S001-P0003")]}
    out = same_paper_lists(cands, index)
    assert out["9DD2"] == ["3ZZ3", "3ZZ4", "9DD1"]
    assert out["9DD1"] == ["3ZZ3", "3ZZ4", "9DD2"]


def test_mpstruc_entry_of_the_same_protein_merges_by_its_proteins():
    cands = [cand("9EE1", "daughter", "1ZZ1", ["X00001"])]
    index = {"doi:" + DOI: [("4ZZ4", "G01-S001-P0004")]}
    assert same_paper_lists(cands, index) == {"9EE1": ["4ZZ4"]}  # proteins unknown: another entry
    assert same_paper_lists(cands, index, {"4ZZ4": {"X00001"}}) == {}
    assert same_paper_lists(cands, index, {"4ZZ4": {"X00009"}}) == {"9EE1": ["4ZZ4"]}


SEQ = "MKTLLVAGLLSAVSLAQAEPTRWFNGHYSDKLMEPQRSTVWYACDEFGHIKLMNPQRSTVWY" * 6


def test_same_protein_under_two_accessions_is_one_protein():
    # One protein placed in two entries under two accessions (a strain duplicate, a Swiss-Prot
    # and a TrEMBL entry, the human and mouse ortholog): a placement question, no line.
    cands = [cand("9GG1", "parent", None, ["X00001"]), cand("9GG2", "daughter", "1ZZ1", ["X00002"])]
    assert same_paper_lists(cands) == {"9GG1": ["9GG2"], "9GG2": ["9GG1"]}  # unknown: two entries
    same_name = {"X00001": {"name": "Transient receptor potential cation channel subfamily M member 4", "seq": SEQ},
                 "X00002": {"name": "Transient receptor potential cation channel subfamily M member 4",
                            "seq": SEQ[:300] + "W" * 60}}
    assert same_paper_lists(cands, None, None, same_protein_test(same_name)) == {}
    twins = {"X00001": {"name": "Multidrug resistance protein CDR1", "seq": SEQ},
             "X00002": {"name": "Pleiotropic ABC efflux transporter of multiple drugs CDR1", "seq": SEQ[:-1] + "W"}}
    assert same_paper_lists(cands, None, None, same_protein_test(twins)) == {}


def test_paralogs_of_different_names_keep_the_line():
    # LW and MW opsin: 96% identical, but two proteins (UniProt names them apart).
    cands = [cand("9HH1", "parent", None, ["X00001"]), cand("9HH2", "daughter", "1ZZ1", ["X00002"])]
    alt = "".join("W" if i % 25 == 0 else a for i, a in enumerate(SEQ))
    opsins = {"X00001": {"name": "Long-wave-sensitive opsin 1", "seq": SEQ},
              "X00002": {"name": "Medium-wave-sensitive opsin 1", "seq": alt}}
    assert same_paper_lists(cands, None, None, same_protein_test(opsins)) == {"9HH1": ["9HH2"], "9HH2": ["9HH1"]}
    # A generic name says nothing.
    generic = {"X00001": {"name": "Uncharacterized protein", "seq": SEQ},
               "X00002": {"name": "Uncharacterized protein", "seq": SEQ[::-1]}}
    assert same_paper_lists(cands, None, None, same_protein_test(generic)) == {"9HH1": ["9HH2"], "9HH2": ["9HH1"]}


def test_papers_are_kept_apart():
    cands = [cand("9FF1", "parent", None, ["X00001"]), cand("9FF2", "parent", None, ["X00002"], doi="10.9999/other")]
    assert same_paper_lists(cands) == {}


# ---------------------------------------------------------------- designed fusion partners

# An invented 7-TM receptor: UniProt residues 1-350, membrane segments below.
TM7 = [[30, 55], [65, 90], [100, 125], [140, 165], [180, 205], [230, 255], [265, 290]]


def test_insertion_site_from_uniprot_alignment_and_topology():
    # entity 1-20 tag, 21-230 receptor 1-210, 231-430 partner, 431-570 receptor 211-350
    icl3 = {"X00001": [[21, 1, 210], [431, 211, 140]]}
    assert fusion_insert(icl3, 570, TM7, "X00001") == (200, "ICL3")
    nterm = {"X00001": [[201, 1, 350]]}
    assert fusion_insert(nterm, 550, TM7, "X00001") == (200, "N-terminal")
    cterm = {"X00001": [[1, 1, 350]]}
    assert fusion_insert(cterm, 450, TM7, "X00001") == (100, "C-terminal")
    icl2 = {"X00001": [[1, 1, 130], [231, 131, 220]]}
    assert fusion_insert(icl2, 450, TM7, "X00001") == (100, "ICL2")
    # No topology: the partner is still found, its site is not.
    assert fusion_insert(icl3, 570, [], "X00001") == (200, None)
    # A 12-TM transporter: only the ends are named.
    tm12 = [[i * 30 + 10, i * 30 + 30] for i in range(12)]
    assert fusion_insert({"X00001": [[1, 1, 100], [201, 101, 300]]}, 500, tm12, "X00001")[1] is None
    # A short tag is no partner; stretches matched by chance (under 15 residues) are ignored.
    assert fusion_insert({"X00001": [[31, 1, 350]]}, 390, TM7, "X00001") is None
    assert fusion_insert({"X00001": [[21, 1, 210], [300, 211, 3], [431, 214, 137]]}, 570, TM7, "X00001") == (200, "ICL3")
    # A partner with a UniProt entry of its own (BRIL) covers the insertion.
    bril = {"X00001": [[21, 1, 210], [431, 211, 140]], "P0ABE7": [[221, 1, 106], [327, 107, 104]]}
    assert fusion_insert(bril, 570, TM7, "X00001") is None


def receptor_entry(desc, title="XR1-DZN1 bound to compound Q7", paper="Designing rigid fiducials for small receptors",
                   uniprot=("X00001",), length=570):
    ent = {"entity_poly": {"rcsb_entity_polymer_type": "Protein", "rcsb_sample_sequence_length": length},
           "rcsb_polymer_entity": {"pdbx_description": desc, "pdbx_mutation": None},
           "rcsb_polymer_entity_container_identifiers": {"uniprot_ids": list(uniprot)},
           "rcsb_entity_source_organism": [{"ncbi_scientific_name": "Homo sapiens", "taxonomy_lineage": [{"name": "Eukaryota"}]}],
           "rcsb_entity_host_organism": [{"ncbi_scientific_name": "Spodoptera frugiperda"}]}
    return {"rcsb_id": "9GG1", "struct": {"title": title}, "exptl": [{"method": "ELECTRON MICROSCOPY"}],
            "rcsb_entry_info": {"resolution_combined": [3.1]}, "polymer_entities": [ent], "nonpolymer_entities": [],
            "rcsb_primary_citation": {"title": paper, "year": 2026}}


COV_ICL3 = [{"align": {"X00001": [[21, 1, 210], [431, 211, 140]]}}]
TM = {"X00001": TM7}


def test_designed_partner_is_named_with_its_site():
    det = receptor_entry("XR1-DZN1 Fusion")
    f = fusion_partner(det, {"X00001"}, COV_ICL3, TM)
    assert f == {"label": "DZN1", "about": "designed fiducial protein", "site": "ICL3"}
    assert fusion_phrase(f) == " - DZN1 (designed fiducial protein) ICL3 fusion"
    # 'fused to' in the chain's name, 'de novo' in it, no fiducial: a de novo-designed fusion protein.
    det = receptor_entry("Xenoreceptor 1,XR1 fused to de novo designed DZN1", paper="Small receptors seen whole")
    assert fusion_partner(det, {"X00001"}, COV_ICL3, TM)["about"] == "de novo-designed fusion protein"


def test_routine_or_unexplained_partners_are_not_named():
    cov_bril = [{"align": {"X00001": [[21, 1, 210], [431, 211, 140]], "P0ABE7": [[221, 1, 106], [327, 107, 104]]}}]
    det = receptor_entry("XR1-BRIL Fusion", uniprot=("X00001", "P0ABE7"))
    assert fusion_partner(det, {"X00001"}, cov_bril, TM) is None
    # Named routine partners without a UniProt entry in the chain: never named either.
    for desc in ("XR1-LgBiT fusion", "XR1-PGS2 fusion", "XR1 fused to T4L"):
        assert fusion_partner(receptor_entry(desc), {"X00001"}, COV_ICL3, TM) is None, desc
    # Nothing says the partner is designed: not named.
    det = receptor_entry("XR1-DZN1 Fusion", title="XR1 bound to Q7", paper="How XR1 binds Q7")
    assert fusion_partner(det, {"X00001"}, COV_ICL3, TM) is None
    # No inserted stretch in the chain (the name says fusion, the chain does not): not named.
    assert fusion_partner(receptor_entry("XR1-DZN1 Fusion", length=360), {"X00001"},
                          [{"align": {"X00001": [[11, 1, 350]]}}], TM) is None
    # Without coverage (the PDB could not be reached) nothing is named.
    assert fusion_partner(receptor_entry("XR1-DZN1 Fusion"), {"X00001"}, None, TM) is None


def test_name_carries_the_designed_partner_not_the_pdb_spelling():
    det = receptor_entry("XR1-DZN1 Fusion")
    ctx = {"family_names": [("Xenoreceptor 1 (XR1) - G<sub>s</sub> complex with bound Q1", "2024")],
           "coverage": COV_ICL3, "tm": TM}
    mp = build(det, {"X00001"}, [], ctx)
    assert mp["name"].startswith("Xenoreceptor 1 (XR1) - DZN1 (designed fiducial protein) ICL3 fusion")
    # Not in the mpstruc entry text beyond the name: the description is the method only.
    assert mp["description"] == "cryo-EM structure"
    # From the PDB's own name (no family): 'XR1-DZN1 Fusion' loses the partner.
    mp = build(det, {"X00001"}, [], {"coverage": COV_ICL3, "tm": TM})
    assert "DZN1 Fusion" not in mp["name"] and " - DZN1 (designed fiducial protein) ICL3 fusion" in mp["name"]
    # Without coverage the draft is as before.
    assert "DZN1" not in build(det, {"X00001"}, [], {"family_names": ctx["family_names"]})["name"]


# ---------------------------------------------------------------- 'complex' with no partner

def test_complex_with_partner_belongs_to_the_condition_after_a_lone_symbol():
    assert base_name("Xeno receptor (XENO) XR1 complex with PEP-9") == "Xeno receptor (XENO) XR1"
    assert base_name("Xeno receptor 2 (XR2) complex with bound acetic acid") == "Xeno receptor 2 (XR2)"
    # A complex's own name keeps its 'complex'.
    assert base_name("XrsA-XrsB complex with bound ATP") == "XrsA-XrsB complex"
    assert base_name("XR1-XR2 complex with bound ATP") == "XR1-XR2 complex"
    assert base_name("Cytochrome bc1 complex with bound stigmatellin") == "Cytochrome bc1 complex"
    assert base_name("Xeno channel XC1 complex") == "Xeno channel XC1 complex"


def test_no_stray_complex_in_a_daughter_name_without_partner():
    det = receptor_entry("Xeno receptor XR1", title="XR1 bound to Q7", paper="How XR1 binds Q7", length=350)
    ctx = {"family_names": [("Xeno receptor (XENO) XR1 complex with PEP-9", "2021")]}
    name = build(det, {"X00001"}, [], ctx)["name"]
    assert name.startswith("Xeno receptor (XENO) XR1") and "complex" not in name


def test_mark_same_paper_sets_and_clears_the_field(monkeypatch):
    from types import SimpleNamespace as NS
    from mpstruc import automation
    entry = NS(pdbCode="5ZZ5", key="G01-S001-P0005", related=[NS(pdb="5ZZ6")],
               bibliography=NS(doi="https://doi.org/" + DOI.upper(), pubMedId=None))
    db = NS(entries=lambda: [entry])
    monkeypatch.setattr(automation, "_cores", lambda ids: {"5ZZ5": {"X00009"}, "5ZZ6": {"X00009"}})
    cands = [cand("9HH1", "daughter", "1ZZ1", ["X00001"]), cand("9HH2", "related", "9HH1", ["X00001"]),
             {**cand("9HH3", "parent", None, ["X00003"], doi="10.9999/other"), "samePaper": ["9HH9"]}]
    assert automation.mark_same_paper(cands, db) == 1
    assert cands[0]["samePaper"] == ["5ZZ5", "5ZZ6", "9HH2"]
    assert "samePaper" not in cands[1] and "samePaper" not in cands[2]  # a stale list goes


def test_complex_symbols_keep_complex_before_a_partner():
    assert base_name("TIM22 complex with bound GGC1") == "TIM22 complex"
    assert base_name("Translocase of outer mitochondrial membrane (TOM) complex with bound Tom22") == \
        "Translocase of outer mitochondrial membrane (TOM) complex"
    assert base_name("LH2 complex with bound spheroidene") == "LH2 complex"
    assert base_name("Photosystem I (PSI) complex with bound Fd") == "Photosystem I (PSI) complex"
    # A lone receptor's symbol still drops it.
    assert base_name("Mas-related GPCR (MRGPR) MRGPRX2 complex with PAMP-12") == "Mas-related GPCR (MRGPR) MRGPRX2"
    assert base_name("GPR43 free fatty-acid receptor 2 (FFAR2) complex with bound acetic acid") == \
        "GPR43 free fatty-acid receptor 2 (FFAR2)"
