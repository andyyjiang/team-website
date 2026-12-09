"""field_rules.py: bibliography conventions learned from official mpstruc (invented examples)."""
from mpstruc import field_rules as fr


def rec(**kw):
    base = {"pmid": "123", "source": "Proc Natl Acad Sci U S A", "year": "2026",
            "authors": ["Doe J", "Roe AB", "Smith C"], "title": "Gating of a K(+) channel by PIP(2) in Na(V)1.5.",
            "volume": "123", "issue": "38", "pages": "e2606537123", "doi": "10.1/x"}
    base.update(kw)
    return base


TABLE = {"usePubmed": {f: True for f in fr.FIELDS},
         "titleMarks": {"charge": "drop", "number": "drop", "letters": "drop", "roman": "keep"},
         "issuePart": "number", "journals": {"Nat.Struct.Mol.Biol.": "Nat Struct Mol Biol"}}


def test_authors_are_joined_the_mpstruc_way():
    assert fr.authors_text(["Doe J"]) == "Doe J"
    assert fr.authors_text(["Doe J", "Roe AB", "Smith C"]) == "Doe J, Roe AB, & Smith C"
    assert fr.authors_text([]) is None


def test_title_marks_are_dropped_by_kind():
    t = "Fe(II) and Ca(2+) in K(Ca)3.1 with PIP(2)."
    assert fr.title_text(t, TABLE["titleMarks"]) == "Fe(II) and Ca2+ in KCa3.1 with PIP2."
    assert fr.title_text(t, {}) == t
    # a parenthesis that is not a mark stays ('(GLP-1R)', 'human (h)COX')
    assert fr.title_text("receptor (GLP-1R) bound", TABLE["titleMarks"]) == "receptor (GLP-1R) bound"


def test_issue_parts_become_numbers_only_when_learned():
    assert fr.issue_text("Pt 6", "number") == "6"
    assert fr.issue_text("Pt 6", None) == "Pt 6"
    assert fr.issue_text("12", "number") == "12"


def test_merge_takes_the_learned_fields_from_pubmed_and_keeps_the_rest():
    pdb = {"authors": "Doe J, Roe AB, &amp; Smith C", "title": "Gating of a K+ channel", "journal": "Proc.Natl.Acad.Sci.USA",
           "year": "2026", "volume": "123", "issue": None, "pages": "e2606537123", "doi": "10.1/x", "pubMedId": None}
    got = fr.merge(pdb, rec(pages=None), TABLE)
    assert got["journal"] == "Proc Natl Acad Sci U S A"
    assert got["issue"] == "38"
    assert got["title"] == "Gating of a K+ channel by PIP2 in NaV1.5."
    assert got["pages"] == "e2606537123"  # PubMed has none: the PDB's stays
    assert got["pubMedId"] == "123"
    # a field the table does not take from PubMed stays the PDB's
    off = {**TABLE, "usePubmed": {**TABLE["usePubmed"], "journal": False}}
    assert fr.merge(pdb, rec(), off)["journal"] == "Proc.Natl.Acad.Sci.USA"


def test_without_a_record_the_journal_map_is_used():
    pdb = {"journal": "Nat.Struct.Mol.Biol.", "authors": "A B"}
    assert fr.merge(pdb, None, TABLE)["journal"] == "Nat Struct Mol Biol"
    assert fr.merge({"journal": "Unknown J."}, None, TABLE)["journal"] == "Unknown J."


def test_authors_and_titles_are_escaped_like_the_rest_of_the_draft():
    got = fr.merge({}, rec(authors=["Müller R", "Lee C"], title="A & B"), TABLE)
    assert got["authors"] == "Müller R, &amp; Lee C"
    assert got["title"] == "A &amp; B"


def _item(off, pdb, r):
    return {"bib": off, "pdb": pdb, "rec": r}


def test_count_and_decide_follow_the_majority():
    items = []
    for i in range(40):
        r = rec(pmid=str(i), title=f"Study {i} of Ca(2+) in Na(V){i}.", issue="Pt 2" if i < 4 else str(i))
        off = {"authors": "Doe J, Roe AB, & Smith C", "title": f"Study {i} of Ca2+ in NaV{i}.",
               "journal": "Proc Natl Acad Sci U S A", "year": "2026", "volume": "123",
               "issue": "2" if i < 4 else str(i), "pages": "e2606537123"}
        pdb = {"authors": "Doe J, Roe AB, & Smith C", "title": f"Study {i} of Ca2+ in NaV{i}.",
               "journal": "Proc.Natl.Acad.Sci.USA", "year": "2026", "volume": "123", "issue": None,
               "pages": "e2606537123"}
        items.append(_item(off, pdb, r))
    c = fr.count(items)
    assert c["fields"]["journal"]["pubmed"] == 40 and c["fields"]["journal"]["pdb"] == 0
    assert c["titleMarks"]["charge"]["drop"] == 40 and c["titleMarks"]["letters"]["drop"] == 40
    d = fr.decide(c)
    assert d["usePubmed"]["journal"] and d["usePubmed"]["issue"]
    # the PDB was as right as PubMed: not taken from PubMed
    assert not d["usePubmed"]["authors"] and not d["usePubmed"]["volume"]
    assert d["titleMarks"]["charge"] == "drop" and d["titleMarks"]["roman"] == "keep"
    assert d["issuePart"] == "number"
    assert d["journals"] == {"Proc.Natl.Acad.Sci.USA": "Proc Natl Acad Sci U S A"}


def test_too_few_papers_change_nothing():
    items = [_item({"journal": "J X"}, {"journal": "J.X."}, rec(source="J X")) for _ in range(5)]
    d = fr.decide(fr.count(items))
    assert not d["usePubmed"]["journal"]
    assert d["journals"] == {"J.X.": "J X"}  # the journal map needs only two papers


def test_score_and_guard_rule():
    items = [_item({"journal": "J X", "issue": "4"}, {"journal": "J.X."}, rec(source="J X", issue="4"))]
    s = fr.score(items, TABLE)
    assert {k: s["journal"][k] for k in ("n", "pdb", "draft")} == {"n": 1, "pdb": 0, "draft": 1}
    assert s["volume"]["blankDraftFilled"] == 1  # mpstruc has no volume, PubMed gives one
    assert s["issue"]["draft"] == 1
    worse = {f: dict(v) for f, v in s.items()}
    worse["journal"]["draft"] = 0
    assert fr.not_worse(s, s) and not fr.not_worse(worse, s)


def test_apply_never_fails_and_uses_cached_records_only_when_told(monkeypatch):
    props = [{"pdb": "9ZZZ", "mp": {"bibliography": {"pubMedId": "123", "journal": "Proc.Natl.Acad.Sci.USA"}}},
             {"pdb": "9ZZY", "mp": None}]
    monkeypatch.setattr(fr, "records", lambda pmids, fetch=True: {"123": rec()})
    monkeypatch.setattr(fr, "pmids_for_dois", lambda dois, fetch=True: {})
    assert fr.apply(props, fetch=False, table=TABLE) == 1
    assert props[0]["mp"]["bibliography"]["journal"] == "Proc Natl Acad Sci U S A"

    def boom(*a, **k):
        raise RuntimeError("offline")
    monkeypatch.setattr(fr, "records", boom)
    props = [{"pdb": "9ZZZ", "mp": {"bibliography": {"pubMedId": "123", "journal": "J.X."}}}]
    assert fr.apply(props, fetch=False, table=TABLE) == 0
    assert props[0]["mp"]["bibliography"]["journal"] == "J.X."


def test_hosts_that_name_no_species_are_classed():
    assert fr.host_class("Mammalian expression vector Flag-MCS-pcDNA3.1") == "mammalian"
    assert fr.host_class("Mammalia") == "mammalian"
    assert fr.host_class("Baculovirus expression vector pFastBac1-HM") == "insect"
    assert fr.host_class("Insect cell expression vector pTIE1") == "insect"
    assert fr.host_class("Spodoptera aff. frugiperda 1 BOLD-2017") == "insect"
    assert fr.host_class("Spodoptera frugiperda") is None
    assert fr.host_class("Homo sapiens") is None and fr.host_class(None) is None
    t = {"hostClasses": {"mammalian": "Homo sapiens"}}
    assert fr.host_organism("Mammalia", t) == "Homo sapiens"
    assert fr.host_organism("Eukaryota", t) is None  # not learned: the host stays as it is


def test_host_classes_are_learned_from_enough_papers():
    items = [{"host": "Mammalian expression vector X", "official": "HEK293 cells"} for _ in range(6)]
    items += [{"host": "Mammalia", "official": "S. frugiperda"}]
    items += [{"host": "Baculovirus expression vector Y", "official": "Spodoptera frugiperda"} for _ in range(3)]
    items += [{"host": "Baculovirus expression vector Y", "official": "S. frugiperda"} for _ in range(3)]
    items += [{"host": "Eukaryota", "official": "HEK293 cells"} for _ in range(4)]
    items += [{"host": "Escherichia coli", "official": "E. coli"}]
    c = fr.count_hosts(items)
    assert c["mammalian"]["papers"] == 7 and c["mammalian"]["organisms"]["h sapiens"] == 6
    d = fr.decide_hosts(c)
    assert d == {"mammalian": "Homo sapiens", "insect": "Spodoptera frugiperda"}  # eukaryote: 4 < MIN_HOST


def test_host_written_uses_the_learned_class(monkeypatch):
    from mpstruc import template_rules
    monkeypatch.setattr(fr, "load", lambda path=None: {"hostClasses": {"mammalian": "Homo sapiens"}})
    rules = {"host": {"h sapiens": {"official": {"HEK293 cells": 40}, "checklist": {}}}}
    assert template_rules.host_written("Mammalian expression vector BsrGI-MCS-pcDNA3.1", rules) == "HEK293 cells"
    assert template_rules.host_written("Eukaryota", rules) == "Eukaryota"


def _table(journal_from_pubmed, hosts=None):
    return {"source": {"withRecord": 10}, "usePubmed": {**{f: True for f in fr.FIELDS}, "journal": journal_from_pubmed},
            "titleMarks": {}, "issuePart": None, "journals": {}, "hostClasses": hosts or {}}


def _refresh_setup(monkeypatch, tmp_path, old, new):
    import json
    path = tmp_path / "field_rules.json"
    path.write_text(json.dumps(old))
    site = tmp_path / "mpstruc.json"
    site.write_text("{}")
    monkeypatch.setattr(fr, "RULES_PATH", path)
    monkeypatch.setattr(fr, "SITE_JSON", site)
    monkeypatch.setattr(fr, "build", lambda doc=None: json.loads(json.dumps(new)))
    item = _item({"journal": "J X"}, {"journal": "J.X."}, rec(source="J X"))
    monkeypatch.setattr(fr, "guard_items", lambda doc=None: [item])
    return path


def test_refresh_applies_a_changed_decision_only_when_the_guard_is_not_worse(monkeypatch, tmp_path):
    import json
    # PubMed's journal is right on the guard paper: switching it on is applied
    path = _refresh_setup(monkeypatch, tmp_path, _table(False), _table(True))
    assert fr.refresh(log=lambda *_: None)["applied"]
    assert json.loads(path.read_text())["usePubmed"]["journal"] is True
    # switching it off would make the guard worse: the old decision stays, new counts are kept
    path = _refresh_setup(monkeypatch, tmp_path, _table(True), {**_table(False), "counts": {"x": 1}})
    assert not fr.refresh(log=lambda *_: None)["applied"]
    saved = json.loads(path.read_text())
    assert saved["usePubmed"]["journal"] is True and saved["counts"] == {"x": 1}


def test_refresh_keeps_host_kinds_without_the_listing_guard(monkeypatch, tmp_path):
    import json
    path = _refresh_setup(monkeypatch, tmp_path, _table(True), _table(True, {"mammalian": "Homo sapiens"}))
    assert not fr.refresh(log=lambda *_: None)["applied"]
    assert json.loads(path.read_text())["hostClasses"] == {}
    monkeypatch.setattr(fr, "guard_hosts", lambda p: {"n": 10, "exact": 8, "same": 9, "all_rows_exact": 9})
    assert fr.refresh(listing_guard=True, log=lambda *_: None)["applied"]
    assert json.loads(path.read_text())["hostClasses"] == {"mammalian": "Homo sapiens"}


def test_refresh_without_pubmed_keeps_the_table(monkeypatch, tmp_path):
    import json
    path = _refresh_setup(monkeypatch, tmp_path, _table(True), {**_table(False), "source": {"withRecord": 0}})
    assert not fr.refresh(log=lambda *_: None)["applied"]
    assert json.loads(path.read_text())["usePubmed"]["journal"] is True


def test_shortened_page_ranges_are_written_in_full_once_learned():
    assert fr.pages_text("1318-20", "full") == "1318-1320"
    assert fr.pages_text("1898-903", "full") == "1898-1903"
    assert fr.pages_text("1318-20", None) == "1318-20"
    assert fr.pages_text("e2606537123", "full") == "e2606537123"
    items = [_item({"pages": f"{100 + i}0-{100 + i}9"}, {}, rec(pmid=str(i), pages=f"{100 + i}0-9")) for i in range(3)]
    c = fr.count(items)
    assert c["pageRanges"] == {"n": 3, "full": 3, "asPubmed": 0}
    assert fr.decide(c)["pageRanges"] == "full"
    assert fr.decide(fr.count(items[:2]))["pageRanges"] is None  # fewer than 3 papers
