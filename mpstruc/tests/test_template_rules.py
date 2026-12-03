"""Conventions learned from approved entries (template_rules.py) and how drafts use them.
Every example is invented."""
from mpstruc import template_rules as tr
from mpstruc.listing import _g_label, family_wording, name_condition, pdb_name, title_complex_name

RULES = {"host": {
    "h sapiens": {"official": {"HEK293 cells": 90, "Homo sapiens": 2}, "checklist": {"HEK293 cells": 6}},
    "e coli": {"official": {"E. coli": 50, "Escherichia coli": 3}, "checklist": {}},
    "s frugiperda": {"official": {"Spodoptera frugiperda": 40, "S. frugiperda": 30},
                     "checklist": {"S. frugiperda": 5, "Spodoptera frugiperda": 1}},
    "k pastoris": {"official": {"Komagataella pastoris": 9}, "checklist": {"Kmoagataella pastoris": 4}},
}}


def test_binomial_drops_strains_but_keeps_sp_and_viruses():
    assert tr.binomial("Escherichia coli K-12") == "Escherichia coli"
    assert tr.binomial("Widgetia fictiva subsp. fictiva serovar Abc") == "Widgetia fictiva"
    assert tr.binomial("Widgetia sp. PCC 1234") == "Widgetia sp. PCC 1234"
    assert tr.binomial("Widget mosaic virus strain 7") == "Widget mosaic virus strain 7"
    assert tr.binomial("Homo sapiens") == "Homo sapiens"
    assert tr.species_written(None) is None


def test_host_is_written_the_curators_way():
    assert tr.host_written("Homo sapiens", RULES) == "HEK293 cells"
    assert tr.host_written("Escherichia coli BL21(DE3)", RULES) == "E. coli"
    # The checklist's own form wins once it has enough rows ...
    assert tr.host_written("Spodoptera frugiperda", RULES) == "S. frugiperda"
    # ... but a misspelling is never a valid way to write the host.
    assert tr.host_written("Komagataella pastoris", RULES) == "Komagataella pastoris"
    # No learned form: the binomial, without the strain.
    assert tr.host_written("Widgetia fictiva ATCC 999", RULES) == "Widgetia fictiva"
    assert tr.host_written(None, RULES) is None


def test_organism_key_reads_cell_lines_and_abbreviations():
    assert tr.organism_key("HEK293 cells") == tr.organism_key("Homo sapiens") == "h sapiens"
    assert tr.organism_key("E. coli") == tr.organism_key("Escherichia coli BL21") == "e coli"
    assert tr.organism_key("Sf9 cells") == "s frugiperda"


def test_lead_rank_prefers_apo_then_plain_structures():
    assert tr.lead_rank("Structure of apo widget transporter") == 0
    assert tr.lead_rank("Widget transporter in the ligand-free state") == 0
    assert tr.lead_rank("Widget transporter") == 1
    assert tr.lead_rank("Widget transporter bound to drug X") == 2
    assert tr.lead_rank("Widget transporter W123A mutant") == 2


def test_batch_lead_is_the_apo_structure_of_the_study():
    from mpstruc.automation import batch_leads
    def s(title):
        return {"core": {"P9"}, "uniprot": {"P9"}, "citation": ["doi-x"], "title": title}
    cands = {"9ZZA": s("Widget channel bound to toxin"), "9ZZB": s("Widget channel, apo state"),
             "9ZZC": s("Widget channel in complex with Y")}
    assert batch_leads(cands)["doi-x"][0][0] == "9ZZB"
    # Without an apo structure the first deposited still leads.
    del cands["9ZZB"]
    assert batch_leads(cands)["doi-x"][0][0] == "9ZZA"


def test_family_wording_follows_the_family():
    fam = [("Widget pump, apo state", "2025"), ("Widget pump with bound X, inward-open conformation", "2024")]
    assert family_wording(", apo form", fam) == ", apo state"
    assert family_wording(" with bound Y, inward-open state", fam) == " with bound Y, inward-open conformation"
    assert family_wording(", apo form", []) == ", apo form"
    assert family_wording(", apo form", [("Widget pump, apo form", "2025")]) == ", apo form"


def _ent(desc, genes=(), uniprot="P1"):
    return {"rcsb_polymer_entity": {"pdbx_description": desc}, "entity_poly": {"rcsb_entity_polymer_type": "Protein"},
            "rcsb_polymer_entity_container_identifiers": {"uniprot_ids": [uniprot]},
            "rcsb_entity_source_organism": [{"ncbi_scientific_name": "Widgetia fictiva",
                                             "rcsb_gene_name": [{"value": g} for g in genes]}]}


def test_title_names_a_complex_of_different_proteins():
    mine = [_ent("Widget transporter subunit A", ["wtpA"]), _ent("Widget escort protein B", ["wtpB"])]
    assert title_complex_name("Cryo-EM structure of cytosol-open WtpA-WtpB complex from Widgetia fictiva",
                              mine, "Widgetia fictiva") == "WtpA-WtpB complex"
    assert title_complex_name("Structure of Widgetia fictiva widget transporter in nanodiscs", mine,
                              "Widgetia fictiva") == "Widget transporter"
    # A title that does not name the proteins, or is a sentence, gives no name.
    assert title_complex_name("Structure of xyz", mine) is None
    assert title_complex_name("Structural basis of widget transport", mine) is None


def test_mouse_gene_symbols_are_written_in_capitals():
    e = _ent("Widget channel subfamily M member 9", ["Wdgt9"])
    assert pdb_name([e]) == "WDGT9 Widget channel subfamily M member 9"


def test_g_alpha_written_with_its_type_in_brackets():
    assert _g_label(["G subunit alpha (q)", "Guanine nucleotide-binding protein subunit beta-1"]) == "G<sub>q</sub>"


def test_setting_follows_the_protein_in_the_name():
    det = {"struct": {"title": "Widget channel in nanodiscs, apo state"},
           "polymer_entities": [_ent("Widget channel")], "nonpolymer_entities": []}
    cond = name_condition(det, {"P1"})
    assert cond.startswith(" in nanodiscs"), cond
    assert "apo" in cond


def test_official_entry_read_as_a_checklist_row():
    from types import SimpleNamespace as NS
    from mpstruc.listing_eval import official_row
    e = NS(pdbCode="9abc", kind="daughter", masterProteinPdbCode="8XYZ", name="Widget pump, apo state",
           species="Widgetia fictiva", taxonomicDomain="Bacteria", expressedInSpecies="E. coli", resolution="3.10",
           description="cryo-EM structure<br /> with bound X, 2.90 &Aring;: 9ABD<br/>see also 7ZZZ",
           related=[NS(pdb="9ABD")])
    r = official_row(1, NS(topology="Alpha-helical"), NS(name="Widget pumps"), NS(pdbCode="8XYZ"), e)
    assert r["mainPdb"] == "9ABC" and r["master"] == "8XYZ" and r["subfamily"] == "Widget pumps"
    assert r["entry"]["method"] == "cryo-EM structure" and r["entry"]["domain"] == "B"
    assert r["entry"]["related"] == [{"pdb": "9ABD", "what": "with bound X", "res": "2.90"}]


def test_title_complex_name_rejects_topics_and_keeps_partners():
    mine = [_ent("Widget transporter subunit A", ["wtpA"]), _ent("Widget escort protein WtpB", ["wtpB"])]
    sp = "Widgetia fictiva"
    # topics and sentence-like titles are no names
    assert title_complex_name("Widget export related protein structures", mine, sp) is None
    assert title_complex_name("Widget transporter biogenesis by the escort complex", mine, sp) is None
    # lead-ins, sample words, the organism (also abbreviated without a dot, or misspelt) go
    assert title_complex_name("The atomic coordinate of wtp9 complex at pH 6.8", mine, sp) == "wtp9 complex"
    assert title_complex_name("In situ widget transporter complex, protomer 1", mine, sp) == "Widget transporter complex"
    assert title_complex_name("Wild-type apo W fictiva widget transporter complex", mine, sp) == \
        "Widget transporter complex"
    assert title_complex_name("Structure of the Widgetia fictivva widget transporter", mine, sp) == "Widget transporter"
    assert title_complex_name("Widget transporter complex co-purified with its substrate", mine, sp) == \
        "Widget transporter complex"
    # a leading state goes, not just its adjective
    assert title_complex_name("Open conformation widget transporter complex in cells", mine, sp) == \
        "Widget transporter complex"
    # 'bcc:aa3' is one name
    assert title_complex_name("Cryo-EM structure of the widget bcc:aa3 supercomplex", mine, sp) == \
        "Widget bcc:aa3 supercomplex"
    # a partner the chains name would be lost: the chains' names stay
    assert title_complex_name("Widget transporter in complex with the escort protein WtpB", mine, sp) is None
    assert title_complex_name("WtpA complex with WtpB in detergent", mine, sp) is None
    # a run-together typo is no name
    assert title_complex_name("Structure of Widgetia fictivawidgettransporterglycosylphosphatidyl complex", mine,
                              sp) is None


def test_a_genus_only_spodoptera_host_is_frugiperda():
    from mpstruc.template_rules import host_written
    rules = {"host": {}}
    assert host_written("Spodoptera", rules) == host_written("Spodoptera frugiperda", rules)
