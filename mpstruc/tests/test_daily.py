"""The daily mpstruc check (mpstruc.status) and the learning log (mpstruc.learnlog),
on invented exports, site files and git histories."""
import json
import shutil
import subprocess

import pytest

from mpstruc import autoreject, learnlog, status
from mpstruc.model import content_digest, load

BIB = ("<bibliography><pubMedId>{pmid}</pubMedId><authors>A B</authors><year>2026</year><title>T</title>"
       "<journal>J</journal><volume /><issue /><pages /><doi /><notes /></bibliography>")


def _entry(pdb, name="Porter", desc="", related=(), master=None, daughters=()):
    rel = "".join(f"<pdbCode>{r}</pdbCode>" for r in related)
    rel = f"<relatedPdbEntries>{rel}</relatedPdbEntries>" if rel else "<relatedPdbEntries />"
    head = f"<pdbCode>{pdb}</pdbCode>" + (f"<masterProteinPdbCode>{master}</masterProteinPdbCode>" if master else "")
    body = (f"{head}<name>{name}</name><species>Escherichia coli</species><taxonomicDomain>Bacteria</taxonomicDomain>"
            f"<expressedInSpecies /><resolution>3.0</resolution><description>{desc}</description>"
            + BIB.format(pmid="1") + "<secondaryBibliographies />" + rel)
    if master:
        return f"<memberProtein>{body}</memberProtein>"
    kids = "".join(daughters)
    return f"<protein>{body}" + (f"<memberProteins>{kids}</memberProteins>" if kids else "<memberProteins />") + "</protein>"


def _xml(proteins, edit="2026-12-01 10:00:00.0", stamp="Tue Dec 01 10:00:00 PST 2026"):
    return (f"<?xml version='1.0' encoding='UTF-8' ?>\n<!DOCTYPE mpstruc [ <!ELEMENT mpstruc ANY> ]>\n"
            f"<mpstruc createdBy='x' maintainedBy='y' copyright='c' url='u' lastNewProteinDate='{edit}' "
            f"lastDatabaseEditDate='{edit}' timeStamp='{stamp}'><caption>mpstruc</caption><groups><group>"
            f"<name>TRANSMEMBRANE PROTEINS: ALPHA-HELICAL</name><proteins /><subgroups><subgroup>"
            f"<name>Transporters</name><proteins>{''.join(proteins)}</proteins></subgroup></subgroups>"
            f"</group></groups></mpstruc>").encode()


BASE = [_entry("1AAA", related=["1AAB"], daughters=[_entry("1AAD", master="1AAA")])]
NEWER = [_entry("1AAA", related=["1AAB", "9NEW"], desc="cryo-EM structure&lt;br /&gt;apo, 3.10 &amp;Aring;: 9NEW",
                daughters=[_entry("1AAD", master="1AAA"), _entry("9DAU", master="1AAA")]),
         _entry("9PAR", name="New porter", desc="alternative conformation, 2.90 &amp;Aring;: 9MEN")]


# ---------------------------------------------------------------- change check

def test_content_digest_ignores_the_download_time_only():
    a = _xml(BASE, stamp="Tue Dec 01 10:00:00 PST 2026")
    b = _xml(BASE, stamp="Wed Dec 02 03:00:00 PST 2026")
    assert a != b and content_digest(a) == content_digest(b)
    assert content_digest(_xml(NEWER)) != content_digest(a)
    assert load(a).content_sha256 == content_digest(a)


def test_changed_compares_the_content_digest_and_never_goes_back():
    db = load(_xml(NEWER, edit="2026-12-02 09:00:00.0"))
    assert status.changed({"contentSha256": db.content_sha256, "lastEdit": "2026-12-02 09:00:00.0"}, db)[0] is False
    assert status.changed({"contentSha256": "0" * 64, "lastEdit": "2026-12-01 10:00:00.0"}, db)[0] is True
    # a stale fallback copy (older lastEdit) is never "changed", whatever its digest
    assert status.changed({"contentSha256": "0" * 64, "lastEdit": "2026-12-03 00:00:00.0"}, db)[0] is False
    # a saved file from before the digest existed: rebuilt once
    assert status.changed({"sha256": "abc", "lastEdit": "2026-12-01 10:00:00.0"}, db)[0] is True
    assert status.changed({"sha256": db.sha256}, db)[0] is False


def test_changed_cli_exit_codes(tmp_path):
    x = tmp_path / "latest.xml"
    x.write_bytes(_xml(NEWER))
    site = tmp_path / "mpstruc.json"
    site.write_text(json.dumps({"meta": {"contentSha256": load(x).content_sha256}}))
    assert status.main(["changed", "--xml", str(x), "--site", str(site)]) == status.UNCHANGED
    site.write_text(json.dumps({"meta": {"contentSha256": "f" * 64}}))
    assert status.main(["changed", "--xml", str(x), "--site", str(site)]) == 0


# ---------------------------------------------------------------- status refresh

def _cands():
    return {"generated": "g", "candidates": [{"pdb": "9DAU"}, {"pdb": "9NEW"}, {"pdb": "9MEN"}, {"pdb": "9OUT"}],
            "inMpstruc": [{"pdb": "1AAB", "as": "related"}]}


CURATION = {"entries": {
    "9PAR": {"status": "approved", "placement": "parent", "pushed": {"by": "c", "at": "2026-12-01T00:00:00Z"}},
    "9MEN": {"status": "approved", "placement": "related", "owner": "9PAR"},
    "9ZZZ": {"status": "editing"},
    "9REJ": {"status": "rejected", "reasonCode": "unpublished", "auto": True}}}


def test_refresh_marks_what_mpstruc_lists_now():
    db = load(_xml(NEWER, edit="2026-12-02 09:00:00.0"))
    cands, ch, st = status.refresh(db, _cands(), CURATION, None, "2026-12-03T11:30:00+00:00")
    assert ch
    got = {r["pdb"]: r["as"] for r in cands["inMpstruc"]}
    # earlier rows refreshed, suggestions now listed appended; a code only named in a description counts
    assert got == {"1AAB": "related", "9DAU": "daughter", "9MEN": "description", "9NEW": "related"}
    assert [r["pdb"] for r in cands["inMpstruc"]][:1] == ["1AAB"]
    c = st["counts"]
    assert c["suggestion"] == {"all": 4, "inMpstruc": 3}
    # curator views count entries and related codes, not a code only named in a description
    assert c["approved"] == {"all": 2, "inMpstruc": 1}
    assert c["pushed"] == {"all": 1, "inMpstruc": 1}
    assert c["editing"] == {"all": 1, "inMpstruc": 0}
    s = st["structures"]
    assert s["9PAR"] == {"tracks": ["approved", "pushed"], "in": {"as": "parent", "subgroupName": "Transporters"},
                         "since": "2026-12-02 09:00:00.0"}
    assert "in" not in s["9ZZZ"] and "9OUT" not in s and "9REJ" not in s
    assert st["snapshot"]["contentSha256"] == db.content_sha256


def test_refresh_keeps_first_seen_and_leaves_an_unchanged_list_alone():
    db = load(_xml(NEWER, edit="2026-12-02 09:00:00.0"))
    cands, _, st = status.refresh(db, _cands(), CURATION, None, "t1")
    db2 = load(_xml(NEWER, edit="2026-12-04 09:00:00.0"))
    cands2, ch, st2 = status.refresh(db2, cands, CURATION, st, "t2")
    assert not ch and cands2 is cands
    assert st2["structures"]["9PAR"]["since"] == "2026-12-02 09:00:00.0"


def test_refresh_never_writes_curation(tmp_path):
    data = tmp_path / "data"
    data.mkdir()
    cur = json.dumps(CURATION, indent=1)
    (data / "curation.json").write_text(cur)
    (data / "candidates.json").write_text(json.dumps(_cands()))
    x = tmp_path / "latest.xml"
    x.write_bytes(_xml(NEWER))
    assert status.main(["refresh", "--xml", str(x), "--data", str(data)]) == 0
    assert (data / "curation.json").read_text() == cur
    assert json.loads((data / "mpstruc_status.json").read_text())["counts"]["pushed"]["inMpstruc"] == 1
    assert len(json.loads((data / "candidates.json").read_text())["inMpstruc"]) == 4


# ---------------------------------------------------------------- learning log

def _site(entries, edit, sha):
    """A data/mpstruc.json document: entries = [(pdb, kind, fields)] in one subgroup."""
    parents = []
    for pdb, kind, f in entries:
        e = {"pdb": pdb, "kind": "p" if kind == "parent" else "d", "name": f.get("name", "Porter"),
             "species": f.get("species", "Escherichia coli"), "res": f.get("res", "3.00"),
             "desc": f.get("desc"), "host": f.get("host"), "rel": f.get("rel", []),
             "bib": [{"pmid": f.get("pmid", "1"), "doi": f.get("doi")}]}
        e = {k: v for k, v in e.items() if v is not None}
        if kind == "parent":
            parents.append({**e, "d": []})
        else:
            parents[-1]["d"].append(e)
    return {"meta": {"lastEdit": edit, "sha256": sha * 16, "timestamp": f"ts {edit}"},
            "groups": [{"k": "G01", "name": "TM", "subgroups": [{"k": "G01-S001", "name": "Transporters",
                                                                  "parents": parents}]}]}


OLD = _site([("1AAA", "parent", {"rel": ["1AAB"]}), ("1AAD", "daughter", {})], "2026-12-01", "aaaa")
NEW = _site([("1AAA", "parent", {"rel": ["1AAB", "9NEW"],
                                 "desc": 'cryo-EM<br>apo, 3.10 &Aring;: <a href="#/pdb/9NEW">9NEW</a>'}),
             ("1AAD", "daughter", {"name": "Porter, renamed"}),
             ("9DAU", "daughter", {"name": "Porter with bound Gln", "host": "HEK293 cells", "res": "3.20",
                                   "desc": "cryo-EM structure"}),
             ("9MIS", "parent", {"name": "Old porter"})], "2026-12-02", "bbbb")
DRAFTS = [("v2", {"generated": "g2", "snapshot": "s2", "candidates": [
              {"pdb": "9DAU", "placement": "daughter", "subgroup": "G01-S001", "subgroupName": "Transporters",
               "ownerPdb": "1AAA", "rule": "same-protein", "confidence": 0.7, "membrane": 0.9,
               "alternatives": [{"name": "Transporters"}, {"name": "Channels"}],
               "mp": {"name": "Porter", "species": "Escherichia coli", "taxonomicDomain": "Bacteria",
                      "expressedInSpecies": "Homo sapiens", "resolution": "3.2", "description": "cryo-EM structure",
                      "bibliography": {"pubMedId": "1", "doi": None}, "ligandNotes": [{"id": "GLN"}]}}]}),
          ("v1", {"candidates": [{"pdb": "9DAU", "placement": "parent"},
                                 {"pdb": "9NEW", "placement": "related", "subgroupName": "Transporters",
                                  "ownerPdb": "1AAD", "mp": {"relatedLine": "apo, 3.10 &Aring;: 9NEW"}}]})]


def test_flatten_reads_entries_related_codes_and_description_mentions():
    idx = learnlog.flatten(NEW)
    assert idx["9DAU"]["kind"] == "daughter" and idx["9DAU"]["owner"] == "1AAA"
    assert idx["9NEW"] == {"kind": "related", "subgroup": "G01-S001", "subgroupName": "Transporters", "owner": "1AAA",
                           "ownerKind": "parent", "line": "apo, 3.10 Å: 9NEW"}
    assert idx["1AAA"]["desc"] == "cryo-EM\napo, 3.10 Å: 9NEW"


def test_records_pair_miss_change_and_removed():
    gone = _site([("1AAA", "parent", {"rel": ["1AAB", "9NEW"]})], "2026-12-03", "cccc")
    recs, counts = learnlog.records(OLD, NEW, iter(DRAFTS), {"entries": {"9DAU": {
        "status": "approved", "placement": "daughter", "subgroup": "G01-S001", "owner": "1AAA", "by": "c",
        "mpEdited": {"name": "Porter with Gln", "bibliography": {"pubMedId": "1"}}}}})
    by = {(r["type"], r["pdb"]): r for r in recs}
    assert counts == {"pair": 2, "miss": 1, "change": 2, "versionsRead": 2}
    p = by[("pair", "9DAU")]
    # the newest version with a drafted listing, how many versions suggested it, and its run
    assert p["draft"]["version"] == "v2" and p["draft"]["versions"] == 2 and p["draft"]["generated"] == "g2"
    assert p["draft"]["alternatives"] == ["Transporters", "Channels"] and "ligandNotes" not in p["draft"]["mp"]
    assert p["match"] == {"placement": True, "subgroup": True, "owner": True, "name": False, "species": True,
                          "domain": False, "host": False, "res": True, "desc": True, "pmid": True, "doi": True}
    assert p["curator"]["mpEdited"] == {"name": "Porter with Gln", "pmid": "1"}
    assert p["curatorMatch"] == {"placement": True, "subgroup": True, "owner": True}
    assert p["snapshot"] == "2026-12-02" and p["snapshotSha"] == "bbbb" * 3
    n = by[("pair", "9NEW")]
    assert n["match"] == {"placement": True, "subgroup": True, "owner": False, "line": True}
    assert by[("miss", "9MIS")]["official"]["name"] == "Old porter"
    assert by[("change", "1AAD")]["before"] == {"name": "Porter"}
    assert by[("change", "1AAA")]["fields"] == ["desc", "related"]
    recs2, _ = learnlog.records(NEW, gone, iter(()), None)
    assert {(r["type"], r["pdb"]) for r in recs2} >= {("removed", "9DAU"), ("removed", "9MIS"), ("removed", "1AAD")}


def test_drafts_are_read_only_when_something_is_new():
    def boom():
        raise AssertionError("read")
        yield
    recs, counts = learnlog.records(OLD, OLD, boom(), None)
    assert recs == [] and counts["versionsRead"] == 0


def test_curation_draft_is_the_fallback():
    recs, _ = learnlog.records(OLD, NEW, iter(()), {"entries": {"9MIS": {
        "status": "rejected", "reasonCode": "unpublished", "auto": True, "suggested": "parent",
        "suggestedSubgroup": "G01-S001", "mp": {"name": "Old porter"}}}})
    r = next(r for r in recs if r["pdb"] == "9MIS")
    assert r["type"] == "pair" and r["draft"]["version"] == "curation" and r["match"]["name"]
    assert r["curator"]["auto"] is True and "curatorMatch" not in r


def test_record_appends_once_and_is_deterministic(tmp_path):
    pairs, snaps = tmp_path / "pairs.jsonl", tmp_path / "snapshots.jsonl"
    res = learnlog.record(OLD, NEW, iter(DRAFTS), None, pairs, snaps)
    assert res["added"] == 5
    first = pairs.read_text()
    again = learnlog.record(OLD, NEW, iter(DRAFTS), None, pairs, snaps)
    assert again["added"] == 0 and pairs.read_text() == first
    assert len(snaps.read_text().splitlines()) == 1
    # the same structure arriving again in a later snapshot is not recorded twice
    later = json.loads(json.dumps(NEW))
    later["meta"] = {"lastEdit": "2026-12-05", "sha256": "dddd" * 16}
    # ... nor are its edits: OLD is older than the logged NEW (a weekly run rolled data/mpstruc.json
    # back to a saved fixture), so the same edits logged against NEW are not recorded a second time
    assert learnlog.record(OLD, later, iter(DRAFTS), None, pairs, snaps)["added"] == 0
    # a further edit after the rollback still is
    edited = json.loads(json.dumps(later))
    edited["meta"] = {"lastEdit": "2026-12-06", "sha256": "eeee" * 16}
    edited["groups"][0]["subgroups"][0]["parents"][0]["d"][0]["name"] = "Porter, renamed again"
    res = learnlog.record(OLD, edited, iter(DRAFTS), None, pairs, snaps)
    assert res["added"] == 1 and res["change"] == 1
    for ln in first.splitlines():
        assert ln == learnlog.dumps(json.loads(ln))
    # an older snapshot or the same one is skipped
    assert "skipped" in learnlog.record(NEW, OLD, iter(()), None, pairs, snaps)
    assert "skipped" in learnlog.record(NEW, NEW, iter(()), None, pairs, snaps)


def test_summary_counts_fields(tmp_path):
    recs, _ = learnlog.records(OLD, NEW, iter(DRAFTS), None)
    s = learnlog.summary(recs)
    assert s["types"] == {"change": 2, "miss": 1, "pair": 2}
    assert s["fields"]["placement"] == [2, 2] and s["fields"]["owner"] == [1, 2]
    assert "| placement | 2/2 (100%) |" in learnlog.summary_md(s)


@pytest.mark.skipif(not shutil.which("git"), reason="needs git")
def test_backfill_from_git_history(tmp_path):
    repo = tmp_path / "repo"
    (repo / "data").mkdir(parents=True)

    def git(*a):
        subprocess.run(["git", "-C", str(repo), *a], check=True, capture_output=True)

    git("init", "-q")
    git("config", "user.email", "t@example.com")
    git("config", "user.name", "t")

    def commit(msg, **files):
        for name, doc in files.items():
            (repo / "data" / f"{name}.json").write_text(json.dumps(doc))
        git("add", "-A")
        git("commit", "-q", "-m", msg)

    commit("base", mpstruc=OLD, candidates=DRAFTS[1][1], curation={"entries": {}})
    commit("weekly drafts", candidates=DRAFTS[0][1])
    # the snapshot's own commit carries drafts made from it: they must not be used
    commit("new snapshot", mpstruc=NEW, candidates={"candidates": [{"pdb": "9MIS", "placement": "parent"}]})
    pairs, snaps = tmp_path / "p.jsonl", tmp_path / "s.jsonl"
    learnlog.backfill(repo, pairs, snaps, log=lambda s: None)
    rows = learnlog.read_jsonl(pairs)
    types = {(r["type"], r["pdb"]): r for r in rows}
    assert types[("pair", "9DAU")]["draft"]["versions"] == 2
    assert ("miss", "9MIS") in types
    learnlog.backfill(repo, pairs, snaps, log=lambda s: None)
    assert len(learnlog.read_jsonl(pairs)) == len(rows)


# ---------------------------------------------------------------- daily commit

def test_daily_commit_never_touches_curation(tmp_path):
    assert autoreject.CURATION not in autoreject.DAILY_FILES
    assert set(autoreject.DAILY_FILES) - {"data/mpstruc_links.json"} <= set(autoreject.DATA_FILES)
    # the learned rule tables go in a second commit, never with the day's mpstruc data
    assert set(autoreject.DAILY_RULE_FILES) <= set(autoreject.DATA_FILES)
    assert not set(autoreject.DAILY_RULE_FILES) & set(autoreject.DAILY_FILES)
    (tmp_path / "learning").mkdir()
    (tmp_path / "learning" / "snapshots.jsonl").write_text(
        json.dumps({"snapshot": "2026-12-02", "pair": 2, "miss": 1, "change": 3}) + "\n")
    msg = autoreject.daily_message("2026-12-03", tmp_path)
    assert msg == ("Daily mpstruc check (2026-12-03): mpstruc changed (lastEdit 2026-12-02); 3 newly listed "
                   "(2 suggested, 1 never suggested), 3 edited, 0 removed")


def test_web_never_rolls_the_saved_page_back(tmp_path):
    from mpstruc import web
    x = tmp_path / "old.xml"
    x.write_bytes(_xml(NEWER, edit="2026-12-01 10:00:00.0"))
    db = load(x)
    out = tmp_path / "mpstruc.json"
    assert web.older_than_saved(db, out) is None  # no saved file
    out.write_text(json.dumps({"meta": {"lastEdit": "2026-12-02 09:00:00.0"}}))
    assert "older" in web.older_than_saved(db, out)
    out.write_text(json.dumps({"meta": {"lastEdit": "2026-11-30 09:00:00.0"}}))
    assert web.older_than_saved(db, out) is None
