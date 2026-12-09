"""The daily data-issue recheck (mpstruc.issues) on invented exports, with the PDB and
PubMed replaced by stand-ins: a fixed issue disappears, an unfixed one stays, and a
failed lookup never clears anything."""
import json
import urllib.error

import pytest

from mpstruc import autoreject, issues, pubmed, rcsb, web
from mpstruc.model import load

BIB = ("<bibliography><pubMedId /><authors>A B</authors><year>2026</year><title>Porter structure</title>"
       "<journal>J</journal><volume /><issue /><pages /><doi /><notes /></bibliography>")


def _entry(pdb, res="3.0", master=None, daughters=(), related=()):
    rel = "".join(f"<pdbCode>{r}</pdbCode>" for r in related)
    rel = f"<relatedPdbEntries>{rel}</relatedPdbEntries>" if rel else "<relatedPdbEntries />"
    head = f"<pdbCode>{pdb}</pdbCode>" + (f"<masterProteinPdbCode>{master}</masterProteinPdbCode>" if master else "")
    body = (f"{head}<name>Porter</name><species>Escherichia coli</species><taxonomicDomain>Bacteria</taxonomicDomain>"
            f"<expressedInSpecies /><resolution>{res}</resolution><description /> {BIB}<secondaryBibliographies />{rel}")
    if master:
        return f"<memberProtein>{body}</memberProtein>"
    kids = "".join(daughters)
    return f"<protein>{body}" + (f"<memberProteins>{kids}</memberProteins>" if kids else "<memberProteins />") + "</protein>"


def _xml(proteins, edit="2026-12-01 10:00:00.0"):
    return (f"<?xml version='1.0' encoding='UTF-8' ?>\n<!DOCTYPE mpstruc [ <!ELEMENT mpstruc ANY> ]>\n"
            f"<mpstruc createdBy='x' maintainedBy='y' copyright='c' url='u' lastNewProteinDate='{edit}' "
            f"lastDatabaseEditDate='{edit}' timeStamp='Tue Dec 01 10:00:00 PST 2026'><caption>mpstruc</caption><groups><group>"
            f"<name>TRANSMEMBRANE PROTEINS: ALPHA-HELICAL</name><proteins /><subgroups><subgroup>"
            f"<name>Transporters</name><proteins>{''.join(proteins)}</proteins></subgroup></subgroups>"
            f"</group></groups></mpstruc>").encode()


# Snapshot A: 1AAA says 1.85 Å and 1AAD 2.0 Å, but the PDB reports 2.31 and 2.6 Å (two issues).
# Snapshot B: mpstruc corrected 1AAA to 2.31 Å; 1AAD is still wrong.
A = _xml([_entry("1AAA", res="1.85", daughters=[_entry("1AAD", res="2.0", master="1AAA")]), _entry("2BBB")])
B = _xml([_entry("1AAA", res="2.31", daughters=[_entry("1AAD", res="2.0", master="1AAA")]), _entry("2BBB")],
         edit="2026-12-02 09:00:00.0")


class FakePdb:
    """The PDB and PubMed as the checks see them; .down makes every lookup fail."""

    def __init__(self, monkeypatch):
        self.res = {"1AAA": 2.31, "1AAD": 2.6, "2BBB": 3.0}
        self.down = False
        monkeypatch.setattr(rcsb, "current_entry_ids", self._current)
        monkeypatch.setattr(rcsb, "unreleased_entry_ids", lambda *a, **k: set())
        monkeypatch.setattr(rcsb, "removed_entry", lambda *a, **k: None)
        monkeypatch.setattr(rcsb, "entry_summaries", self._summaries)
        monkeypatch.setattr(rcsb, "emdb_ids", lambda ids: {})
        monkeypatch.setattr(pubmed, "summaries", lambda pmids, **k: {})

    def _fail(self):
        if self.down:
            raise urllib.error.URLError("network is unreachable")

    def _current(self, *a, **k):
        self._fail()
        return set(self.res)

    def _summaries(self, ids, **k):
        self._fail()
        return {p: {"rcsb_id": p, "struct": {"title": "Porter structure"}, "exptl": [{"method": "X-RAY DIFFRACTION"}],
                    "rcsb_entry_info": {"resolution_combined": [self.res[p]]}} if p in self.res else None for p in ids}


def _site(tmp_path, xml):
    """The daily job's state after a full rebuild of xml: data/mpstruc.json and a started ledger."""
    db = load(xml)
    site, ledger = tmp_path / "mpstruc.json", tmp_path / "issues_resolved.json"
    site.write_text(web.json.dumps(web.build(db), ensure_ascii=False, separators=(",", ":")))
    return db, site, ledger


def _flags(site):
    doc = json.loads(site.read_text())
    return {e["pdb"]: [f[1] for f in e.get("flags") or []] for e in issues.site_entries(doc)}


def test_a_fixed_resolution_disappears_and_an_unfixed_one_stays(tmp_path, monkeypatch):
    FakePdb(monkeypatch)
    db_a, site, ledger = _site(tmp_path, A)
    assert _flags(site) == {"1AAA": ["resolution_differs_from_pdb"], "1AAD": ["resolution_differs_from_pdb"], "2BBB": []}
    first = issues.refresh(db_a, site, ledger, today="2026-12-01")
    assert first["fixed"] == [] and first["new"] == [] and first["wrote"] == ["issues_resolved.json"]

    # mpstruc corrects 1AAA: the daily job rebuilds (export changed), then rechecks.
    db_b = load(B)
    site.write_text(json.dumps(web.build(db_b), ensure_ascii=False, separators=(",", ":")))
    res = issues.refresh(db_b, site, ledger, today="2026-12-02")
    assert _flags(site) == {"1AAA": [], "1AAD": ["resolution_differs_from_pdb"], "2BBB": []}
    assert [(f["pdb"], f["check"], f["by"], f["first"], f["fixed"]) for f in res["fixed"]] == [
        ("1AAA", "resolution_differs_from_pdb", "mpstruc", "2026-12-01", "2026-12-02")]
    led = json.loads(ledger.read_text())
    assert led["resolved"][0]["msg"] == "mpstruc resolution 1.85 Å, PDB reports 2.31 Å"
    assert list(led["open"]) == ["1AAD|resolution_differs_from_pdb|"]
    assert led["open"]["1AAD|resolution_differs_from_pdb|"]["first"] == "2026-12-01"
    assert led["last"] == {"date": "2026-12-02", "fixed": 1, "new": 0, "kept": []}

    # The next day nothing changed: nothing is written (no commit).
    before = site.read_text(), ledger.read_text()
    again = issues.refresh(db_b, site, ledger, today="2026-12-03")
    assert again["wrote"] == [] and again["entriesChanged"] == 0
    assert (site.read_text(), ledger.read_text()) == before


def test_a_pdb_side_fix_clears_the_issue_without_an_mpstruc_change(tmp_path, monkeypatch):
    pdb = FakePdb(monkeypatch)
    db, site, ledger = _site(tmp_path, A)
    issues.refresh(db, site, ledger, today="2026-12-01")
    pdb.res["1AAD"] = 2.0  # the PDB corrected its record; mpstruc's export is the same
    res = issues.refresh(db, site, ledger, today="2026-12-02")
    assert _flags(site)["1AAD"] == [] and _flags(site)["1AAA"] == ["resolution_differs_from_pdb"]
    assert [(f["pdb"], f["by"]) for f in res["fixed"]] == [("1AAD", "pdb")]
    doc = json.loads(site.read_text())
    assert doc["meta"]["flagCounts"]["warning"] == 1
    # everything but the flags is as mpstruc.web wrote it
    assert doc["groups"][0]["subgroups"][0]["parents"][0]["res"] == "1.85"


def test_a_new_issue_is_added_and_recorded_as_new(tmp_path, monkeypatch):
    pdb = FakePdb(monkeypatch)
    db, site, ledger = _site(tmp_path, A)
    issues.refresh(db, site, ledger, today="2026-12-01")
    pdb.res["2BBB"] = 3.5
    res = issues.refresh(db, site, ledger, today="2026-12-02")
    assert res["new"] == ["2BBB|resolution_differs_from_pdb|"]
    assert _flags(site)["2BBB"] == ["resolution_differs_from_pdb"]


def test_a_network_failure_keeps_the_previous_online_issues(tmp_path, monkeypatch):
    pdb = FakePdb(monkeypatch)
    db_a, site, ledger = _site(tmp_path, A)
    issues.refresh(db_a, site, ledger, today="2026-12-01")
    before = site.read_text(), ledger.read_text()
    pdb.down = True
    res = issues.refresh(db_a, site, ledger, today="2026-12-02")
    assert set(res["failed"]) == {"check_obsolete", "check_against_pdb"}
    assert res["fixed"] == [] and res["wrote"] == []
    assert (site.read_text(), ledger.read_text()) == before

    # Even on a day mpstruc changed: its own fixes still count only through the PDB lookup,
    # so with the lookup down 1AAA's (fixed) issue stays until the next working run.
    db_b = load(B)
    site_b = json.loads(site.read_text())
    site_b["meta"]["contentSha256"] = db_b.content_sha256
    site.write_text(json.dumps(site_b, ensure_ascii=False, separators=(",", ":")))
    issues.refresh(db_b, site, ledger, today="2026-12-02")
    assert _flags(site)["1AAA"] == ["resolution_differs_from_pdb"]
    pdb.down = False
    res = issues.refresh(db_b, site, ledger, today="2026-12-03")
    assert _flags(site)["1AAA"] == [] and [f["pdb"] for f in res["fixed"]] == ["1AAA"]


def test_a_sudden_mass_drop_is_taken_as_a_failed_lookup(tmp_path, monkeypatch):
    pdb = FakePdb(monkeypatch)
    db, site, ledger = _site(tmp_path, A)
    issues.refresh(db, site, ledger, today="2026-12-01")
    monkeypatch.setattr(issues, "MASS_MIN", 2)
    monkeypatch.setattr(rcsb, "entry_summaries", lambda ids, **k: {p: None for p in ids})  # "the PDB knows nothing"
    res = issues.refresh(db, site, ledger, today="2026-12-02")
    assert "check_against_pdb" in res["failed"] and res["fixed"] == []
    assert _flags(site)["1AAA"] == ["resolution_differs_from_pdb"]
    res = issues.refresh(db, site, ledger, today="2026-12-02", accept_drop=True)
    assert len(res["fixed"]) == 2


def test_refresh_refuses_a_site_file_from_another_export(tmp_path, monkeypatch):
    FakePdb(monkeypatch)
    _, site, ledger = _site(tmp_path, A)
    before = site.read_text()
    res = issues.refresh(load(B), site, ledger, today="2026-12-02")
    assert "skipped" in res and site.read_text() == before and not ledger.exists()


def test_resolved_issues_are_kept_90_days_and_dropped_when_they_return(tmp_path, monkeypatch):
    pdb = FakePdb(monkeypatch)
    db, site, ledger = _site(tmp_path, A)
    issues.refresh(db, site, ledger, today="2026-09-01")
    pdb.res["1AAD"] = 2.0
    issues.refresh(db, site, ledger, today="2026-09-02")
    assert [r["pdb"] for r in json.loads(ledger.read_text())["resolved"]] == ["1AAD"]
    pdb.res["2BBB"] = 3.5
    issues.refresh(db, site, ledger, today="2026-12-05")  # 94 days later: the old record goes
    assert json.loads(ledger.read_text())["resolved"] == []
    pdb.res["2BBB"] = 3.0
    issues.refresh(db, site, ledger, today="2026-12-06")
    pdb.res["2BBB"] = 3.5  # back again: no longer listed as fixed
    issues.refresh(db, site, ledger, today="2026-12-07")
    assert json.loads(ledger.read_text())["resolved"] == []


def test_related_line_issues_have_their_own_id():
    assert issues.issue_id("1aaa", ["w", "pdb_obsolete", "Related 2XYZ: obsolete: 2XYZ"]) == "1AAA|pdb_obsolete|2XYZ"
    assert issues.issue_id("1AAA", ["w", "pdb_obsolete", "obsolete"]) == "1AAA|pdb_obsolete|"


def test_a_graphql_error_reply_is_a_failed_lookup_not_unknown_entries(tmp_path, monkeypatch):
    monkeypatch.setattr(rcsb, "CACHE_DIR", tmp_path)
    monkeypatch.setattr(rcsb, "_post_json", lambda url, payload: {"errors": [{"message": "timeout"}], "data": None})
    with pytest.raises(RuntimeError):
        rcsb.entry_summaries(["1AAA"])
    assert not (tmp_path / "entry_summaries.json").exists()


def test_daily_issue_commit_files_and_message(tmp_path):
    assert autoreject.CURATION not in autoreject.DAILY_ISSUE_FILES
    assert "data/issues_resolved.json" in autoreject.DAILY_FILES and "data/issues_resolved.json" in autoreject.DATA_FILES
    (tmp_path / "issues_resolved.json").write_text(json.dumps({"last": {"date": "2026-12-02", "fixed": 2, "new": 1, "kept": []}}))
    assert autoreject.issues_message("2026-12-02", tmp_path) == \
        "Daily mpstruc check (2026-12-02): data issues rechecked; 2 fixed, 1 new"
