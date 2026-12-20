"""Naming conventions learned from official mpstruc (mpstruc/naming.py) and applied by listing.py,
on invented entries and invented official copies."""
import json

import pytest

from mpstruc import listing, naming
from mpstruc.listing import base_name, build, family_base, name_condition

from test_listing import entity, entry, ligand


@pytest.fixture
def rules(tmp_path, monkeypatch):
    """Point the naming table at a temporary file; `set(**{rule: on})` writes it."""
    path = tmp_path / "naming_rules.json"

    def set_(share=0.6, **flags):
        table = {"rules": {r: {"on": flags.get(r, True)} for r in naming.RULES}}
        table["rules"]["lowercase_family"]["share"] = share
        path.write_text(json.dumps(table))
        naming._load.cache_clear()
    monkeypatch.setenv("MPSTRUC_NAMING_RULES", str(path))
    set_()
    yield set_
    naming._load.cache_clear()


def test_family_case_follows_the_family(rules):
    low = [("porter X transporter with bound A", "2019"), ("porter X transporter, apo form", "2021"),
           ("Porter X transporter in nanodiscs", "2022")]
    assert family_base(low) == "porter X transporter"          # 2 of 3 names in lower case
    mixed = [("porter X transporter with bound A", "2019"), ("porter X transporter, apo", "2021"),
             ("Porter X transporter in nanodiscs", "2022"), ("Porter X transporter, open", "2023"),
             ("Porter X transporter, closed", "2024")]
    assert family_base(mixed) == "Porter X transporter"        # 2 of 5: capitalised
    rules(lowercase_family=False)
    assert family_base(low) == "Porter X transporter"
    assert family_base(low, cap=False) == "porter X transporter"


def test_plain_g_protein_ends_the_family_name():
    assert base_name("Acid receptor 1 (ACR1)-Gq complex with bound acid") == "Acid receptor 1 (ACR1)"
    assert base_name("Opioid receptor-Gi-scFv16 complex with bound X") == "Opioid receptor"
    assert base_name("Gsdx pore-forming protein") == "Gsdx pore-forming protein"   # not a G protein


def gpcr(pdb, title, *extra, ligands_=()):
    return entry(pdb, title, [entity("Widget receptor 1", ["P1"])] + list(extra), ligands_)


def test_local_refinement_stays_in_the_name(rules):
    e = gpcr("9ZZ1", "Locally refined widget receptor 1 bound to compound 7")
    assert name_condition(e, {"P1"}).endswith(", local refinement")
    e = gpcr("9ZZ2", "Widget receptor 1 heterotetramer (focused refinement)")
    assert name_condition(e, {"P1"}).endswith(", focused refinement")
    rules(refinement=False)
    assert "refinement" not in name_condition(e, {"P1"})


def test_nanodisc_keeps_the_titles_number(rules):
    e = gpcr("9ZZ3", "Widget receptor 1 in nanodisc, closed state")
    assert name_condition(e, {"P1"}).startswith(" in nanodisc,")
    e = gpcr("9ZZ4", "Widget receptor 1 in nanodiscs, closed state")
    assert name_condition(e, {"P1"}).startswith(" in nanodiscs,")
    rules(nanodisc_number=False)
    assert name_condition(gpcr("9ZZ5", "Widget receptor 1 in nanodisc"), {"P1"}).startswith(" in nanodiscs")


def test_calmodulin_named_by_the_titles_abbreviation(rules):
    cam = entity("Calmodulin-1", ["P62158"], length=149)
    e = entry("9ZZ6", "Human WCH1-CaM in complex with QX-1", [entity("Widget channel 1", ["P1"]), cam])
    assert "in complex with CaM" in name_condition(e, {"P1"})
    # a family name that already says calmodulin is not told it again
    assert "in complex with" not in name_condition(e, {"P1"}, ["WCH1 channel calmodulin complex"])
    rules(calmodulin=False)
    assert "CaM" not in name_condition(e, {"P1"})


def test_antibody_named_without_a_g_protein(rules):
    nb = entity("Nanobody Nb17", length=125)
    e = entry("9ZZ7", "Widget transporter in complex with Nb17", [entity("Widget transporter", ["P1"]), nb])
    assert "in complex with nanobody Nb17" in name_condition(e, {"P1"})
    helper = entity("Nanobody 35", length=125)
    e = entry("9ZZ8", "Widget transporter with Nb35", [entity("Widget transporter", ["P1"]), helper])
    assert "Nb35" not in name_condition(e, {"P1"}) and "nanobody" not in name_condition(e, {"P1"})
    rules(antibody=False)
    e = entry("9ZZ7", "Widget transporter in complex with Nb17", [entity("Widget transporter", ["P1"]), nb])
    assert "Nb17" not in name_condition(e, {"P1"})


def test_ligand_role_from_the_title(rules):
    lig = ligand("A1B2C", "ZQ-55", ["ZQ-55"])
    e = gpcr("9ZZ9", "Widget receptor 1 in complex with antagonist ZQ-55", ligands_=[lig])
    assert name_condition(e, {"P1"}).endswith("with bound antagonist ZQ-55")
    e2 = gpcr("9ZZA", "Widget receptor 1 with small molecule agonist ZQ-55", ligands_=[lig])
    assert name_condition(e2, {"P1"}).endswith("with bound agonist ZQ-55")
    rules(ligand_role=False)
    assert name_condition(e, {"P1"}).endswith("with bound ZQ-55")


def test_g_heterotrimer_is_not_a_ligand_name():
    assert listing.G_PARTNER_TERM.search("Go heterotrimer")
    assert listing.G_PARTNER_TERM.search("mini-Gs")
    assert not listing.G_PARTNER_TERM.search("GTP")
    assert not listing.G_PARTNER_TERM.search("Z7149")


def _doc(families, meta=None):
    return {"meta": meta or {"lastEdit": "2026-12-01 10:00:00.0", "sha256": "ab" * 32},
            "groups": [{"k": "G01", "name": "g", "subgroups": [{"k": "G01-S001", "name": "s", "parents": families}]}]}


def _e(pdb, name, title="", year=2024, d=()):
    return {"pdb": pdb, "name": name, "year": year, "x": {"title": title}, "d": list(d)}


def test_counts_and_decisions_on_an_invented_copy(tmp_path):
    fams = [_e("1AA1", "porter A transporter", d=[_e("1AA2", "porter A transporter, apo form"),
                                                   _e("1AA3", "porter A transporter with bound X")])]
    for i in range(10):
        title = f"Locally refined map of widget {i}"
        fams.append(_e(f"2B{i:02d}", f"Widget {i}, local refinement" if i < 8 else f"Widget {i}", title))
    fams.append(_e("3CC1", "Old thing, local refinement", "Locally refined old thing", year=2015))
    learn = tmp_path / "learning"
    learn.mkdir()
    (learn / "blind.jsonl").write_text(json.dumps({"pdb": "2B09", "split": "heldout"}) + "\n")
    (learn / "split.json").write_text(json.dumps({"cutoff": "2026-11-16"}))
    (learn / "pairs.jsonl").write_text(json.dumps({"type": "pair", "pdb": "2B08", "snapshot": "2026-11-20 10:00:00.0",
                                                   "official": {"name": "x"}}) + "\n")
    t = naming.build(_doc(fams), learn)
    r = t["rules"]["refinement"]
    # 2B08 (held-out week) and 2B09 (blind test) are not counted, nor the 2015 entry
    # 8 of 8 is too few cases to switch a convention on (MIN_N, Wilson lower bound)
    assert (r["n"], r["yes"], r["on"]) == (8, 8, False) and "low evidence" in r["note"]
    assert t["excluded"]["heldout"] == 1 and t["excluded"]["blindTest"] == 1
    lf = t["rules"]["lowercase_family"]
    assert lf["n"] == 2 and lf["yes"] == 2 and not lf["on"]   # right both times, but too few to switch on
    assert t["rules"]["antibody"]["n"] == 0 and not t["rules"]["antibody"]["on"]
    # deterministic
    assert naming.build(_doc(fams), learn) == t


def test_refresh_keeps_old_choices_without_a_guard(tmp_path, monkeypatch):
    path = tmp_path / "naming_rules.json"
    monkeypatch.setattr(naming, "RULES_PATH", path)
    monkeypatch.delenv("MPSTRUC_NAMING_RULES", raising=False)
    old = {"rules": {r: {"on": True} for r in naming.RULES}}
    path.write_text(json.dumps(old))
    new = {"rules": {r: {"on": r != "antibody", "n": 9} for r in naming.RULES}}
    monkeypatch.setattr(naming, "build", lambda *a, **k: json.loads(json.dumps(new)))
    res = naming.refresh(guard=False, log=lambda *_: None)
    assert res == {"applied": False, "changed": ["antibody"], "guard": None}
    saved = json.loads(path.read_text())
    assert saved["rules"]["antibody"]["on"] is True and saved["rules"]["antibody"]["pending"] is False
    # a guard that is not worse lets the change through
    monkeypatch.setattr(naming, "guard_names", lambda p: {"n": 150, "exact": 15, "ci": 17, "f1": 0.69})
    res = naming.refresh(guard=True, log=lambda *_: None)
    assert res["applied"] and json.loads(path.read_text())["rules"]["antibody"]["on"] is False
    naming._load.cache_clear()


def test_decide_needs_enough_cases_with_confidence():
    base = {r: {"n": 0, "yes": 0, "examples": []} for r in naming.RULES}
    d = naming.decide({**base, "consensus": {"n": 8, "yes": 6, "examples": []},
                       "refinement": {"n": 10, "yes": 9, "examples": []},
                       "calmodulin": {"n": 15, "yes": 15, "examples": []},
                       "antibody": {"n": 80, "yes": 53, "examples": []}})
    assert not d["consensus"]["on"] and not d["refinement"]["on"]
    assert d["calmodulin"]["on"] and d["antibody"]["on"]
    assert naming.wilson_lower(0, 0) == 0.0 and 0.55 < naming.wilson_lower(53, 80) < 0.56


def test_refresh_guards_a_new_lowercase_share(tmp_path, monkeypatch):
    path = tmp_path / "naming_rules.json"
    monkeypatch.setattr(naming, "RULES_PATH", path)
    monkeypatch.delenv("MPSTRUC_NAMING_RULES", raising=False)
    old = {"rules": {"lowercase_family": {"on": True, "share": 0.6}}}
    path.write_text(json.dumps(old))
    new = {"rules": {"lowercase_family": {"on": True, "share": 0.8, "n": 120}}}
    monkeypatch.setattr(naming, "build", lambda *a, **k: json.loads(json.dumps(new)))
    res = naming.refresh(guard=False, log=lambda *_: None)
    assert res["changed"] == ["lowercase_family"] and not res["applied"]
    saved = json.loads(path.read_text())["rules"]["lowercase_family"]
    assert saved["share"] == 0.6 and saved["pending"] == {"on": True, "share": 0.8}
    naming._load.cache_clear()


def test_not_worse():
    a = {"n": 150, "exact": 15, "f1": 0.688}
    assert naming.not_worse({"n": 150, "exact": 15, "f1": 0.688}, a)
    assert not naming.not_worse({"n": 150, "exact": 14, "f1": 0.7}, a)
    assert not naming.not_worse({"n": 150, "exact": 16, "f1": 0.687}, a)
    assert not naming.not_worse({"n": 149, "exact": 16, "f1": 0.7}, a)


def test_megabody_not_named(rules):
    mb = entity("Megabody Mb7", length=380)
    e = entry("9ZZB", "Widget opsin in complex with Mb7", [entity("Widget opsin", ["P1"]), mb])
    assert "Mb7" not in name_condition(e, {"P1"}) and "megabody" not in name_condition(e, {"P1"})


def test_a_state_the_title_names_with_an_unlisted_word_is_kept(rules):
    """'<qualifier> state' with a qualifier outside the fixed state list (invented titles)."""
    f = listing.title_facets
    assert f("Widget receptor 1 in the two-pulse state")["state"] == ["two-pulse state"]
    assert f("The warm-open state of widget receptor 1")["state"] == ["warm-open state"]
    assert f("Widget receptor 1 in nanodiscs, Stretched State")["state"] == ["stretched state"]
    assert f("Widget pump in the E2-AlF state")["state"] == ["E2-AlF state"]      # a code keeps its capitals
    assert f("Widget rotor, torsional state 2")["state"] == ["torsional state 2"]
    assert "cls" not in f("Widget rotor, torsional state 2")                       # 'state 2' is said once
    assert f("Widget receptor 1 in the dark state")["state"] == ["dark state"]
    # A word the fixed list already reads is not written twice.
    assert f("Widget receptor 1 in the inward-open state")["state"] == ["inward-open state"]
    # Not a state: a bound ligand, a protein or mutation code, a protein name, a study word, a noun.
    for title in ("Widget receptor 1 in the XYZ-bound state", "Widget receptor 1 D454N-EDTA state",
                  "Intact W-ATPase State 1 with partner", "A newly identified state of widget receptor 1",
                  "Widget synthase state", "Widget receptor 1 light state"):
        assert "state" not in f(title), title
    assert f("Intact W-ATPase State 1 with partner")["cls"] == ["state 1"]


def test_an_unlisted_title_state_goes_into_the_name_and_the_line(rules):
    lead = gpcr("9ZZ5", "Widget receptor 1 in the two-pulse state")
    assert name_condition(lead, {"P1"}) == ", two-pulse state"
    other = gpcr("9ZZ6", "Widget receptor 1 in the warm-open state")
    assert listing.differences([("9ZZ5", lead), ("9ZZ6", other)], {"P1"})["9ZZ6"] == "warm-open state"
