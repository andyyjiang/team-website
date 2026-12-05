"""The learning dataset around the learning log (mpstruc.learnset), on invented histories."""
import json

from mpstruc import learnset


def test_week_and_split():
    assert learnset.week_of("2026-11-20 17:22:23.0") == "2026-11-16"
    assert learnset.week_of("2026-11-16T00:00:00Z") == "2026-11-16"
    assert learnset.week_of(None) is None
    weeks = ["2026-10-12"] * 55 + ["2026-11-02"] * 38 + ["2026-11-16"] * 56
    assert learnset.cutoff_for(weeks) == "2026-11-16"
    # the newest week alone is too small: two weeks are held out
    assert learnset.cutoff_for(["2026-10-05"] * 50 + ["2026-10-12"] * 40 + ["2026-10-19"] * 10) == "2026-10-12"
    # never everything: the oldest week always trains
    assert learnset.cutoff_for(["2026-10-05"] * 1 + ["2026-10-12"] * 99) == "2026-10-12"
    assert learnset.cutoff_for(["2026-10-05"] * 9) is None
    assert learnset.split_of("2026-11-17T02:45:07Z", "2026-11-16") == "heldout"
    assert learnset.split_of("2026-11-15", "2026-11-16") == "train"
    assert learnset.split_of("2026-11-15", None) == "train"


def test_feedback_fields():
    f = learnset.feedback_fields({"pdb": "9WFO", "category": "description",
                                  "text": "missing 9WF2, 9WF3, 9WFO daughter proteins."})
    assert f[0] == "desc" and "placement" in f and "relatedLines" in f
    assert learnset.feedback_fields({"pdb": "24VA", "category": "membrane",
                                     "text": "Not a membrane protein due to no trans membrane segments."}) == ["membrane"]


def _cur(entries):
    return {"entries": entries}


def test_curator_edits_and_statuses():
    draft = {"name": "Porter A", "species": "Homo sapiens", "resolution": "3.1",
             "description": "cryo-EM structure<br /> apo, 3.20 &Aring;: 9ABD", "bibliography": {"pubMedId": "1"}}
    edited = dict(draft, name="Porter A (PA1), inward-open")
    curations = [
        ("c1", "2026-11-01T00:00:00+00:00", _cur({
            "9ABC": {"status": "rejected", "reasonCode": "unpublished", "auto": True, "by": "mpstruc-automation"},
            "9XYZ": {"status": "approved", "by": "x", "at": "2026-11-01T00:00:00Z", "placement": "daughter",
                     "subgroup": "S1", "owner": "1AAA", "suggested": "related", "suggestedSubgroup": "S1",
                     "suggestedOwner": "1AAA"}})),
        ("c2", "2026-11-10T00:00:00+00:00", _cur({
            "9ABC": {"status": "rejected", "reasonCode": "unpublished", "auto": True, "by": "mpstruc-automation"},
            "9XYZ": {"status": "approved", "by": "x", "at": "2026-11-09T00:00:00Z", "placement": "daughter",
                     "subgroup": "S1", "owner": "1AAA", "suggested": "related", "suggestedSubgroup": "S1",
                     "suggestedOwner": "1AAA", "mp": draft, "mpEdited": edited},
            "9NOT": {"status": "rejected", "reasonCode": "not_membrane", "by": "x", "at": "2026-11-09T00:00:00Z",
                     "suggested": "parent"}})),
    ]
    names = [("s1", {"S1": "Transporters"})]
    latest = {"9XYZ": {"kind": "daughter", "owner": "1AAA", "subgroupName": "Transporters", "name": "Porter A (PA1), inward-open",
                       "species": "Homo sapiens", "res": "3.10", "desc": "cryo-EM structure\napo, 3.20 Å: 9ABD"},
              "9ABC": {"kind": "related", "owner": "1AAA", "subgroupName": "Transporters"}}
    arrivals = {"9XYZ": {"snapshot": "2026-11-16 00:00:00.0"}}
    recs = {r["pdb"]: r for r in learnset.curator_edits(curations, names, {"s1": "2026-10-01"}, latest, arrivals)}
    assert set(recs) == {"9XYZ", "9NOT"}  # automatic decisions are not curator edits
    x = recs["9XYZ"]
    assert x["edits"]["placement"] == {"draft": "related", "curator": "daughter"}
    assert x["edits"]["name"]["curator"] == "Porter A (PA1), inward-open"
    assert "res" in x["kept"] and "subgroup" in x["kept"] and "relatedLines" in x["kept"]
    assert x["officialAgrees"]["placement"] == {"draft": False, "curator": True}
    assert x["officialAgrees"]["name"] == {"draft": False, "curator": True}
    assert x["arrived"].startswith("2026-11-16")
    assert recs["9NOT"]["edits"] == {"membrane": {"draft": True, "curator": False}}

    hist = learnset.status_history(curations)
    rl = learnset.rejected_later_listed(hist, latest, {}, set())
    assert [r["pdb"] for r in rl] == ["9ABC"] and rl[0]["byWhom"] == "auto"
    cur_now = curations[-1][2]
    cur_now["entries"]["9PND"] = {"status": "approved", "by": "x", "at": "2026-11-20T00:00:00Z", "pushed": {"at": "z"}}
    am = learnset.accepted_not_listed(cur_now, latest, "2026-11-25")
    assert [(r["pdb"], r["stage"], r["daysWaiting"]) for r in am] == [("9PND", "pushed", 5)]
    assert learnset.accepted_not_listed(cur_now, latest, "2026-11-19")[0]["daysWaiting"] is None
    assert learnset.checked_day({"timestamp": "Thu Dec 03 13:32:32 PST 2026"}) == "2026-12-03"


def test_blind_records(tmp_path):
    (tmp_path / "splits.json").write_text("{}")
    for split in ("r1", "test"):
        d = tmp_path / split
        d.mkdir()
        truth = {
            "9HUG": {"pdb": "9HUG", "roles": ["listing"], "listed": True, "inclusion": "membrane", "released": "2026-02-25",
                     "placements": [{"family": "Alpha-helical transmembrane", "subfamily": "SLC", "kind": "parent",
                                     "entry_pdb": "9HUG", "master_pdb": None, "name": "GlyT2", "species": "Homo sapiens",
                                     "domain": "E", "host": "HEK293 cells", "resolution": "2.97",
                                     "method": "cryo-EM structure",
                                     "related": [{"pdb": "9HUE", "what": "with bound ORG25543", "res": "2.49"}]}]},
            "10IJ": {"pdb": "10IJ", "roles": ["screen"], "listed": False, "inclusion": "not", "placements": []}}
        (d / "truth.json").write_text(json.dumps(truth))
        (d / "auto-0788a40.json").write_text(json.dumps([
            {"pdb": "9HUG", "include": True, "include_confidence": 0.9, "family": "Alpha-helical transmembrane",
             "subfamily": "SLC", "kind": "parent", "master_pdb": None, "name": "GlyT2", "species": "Homo sapiens",
             "domain": "E", "host": None, "resolution": "2.97", "method": "cryo-EM structure",
             "related": [{"pdb": "9HUE", "what": "with bound ORG25543", "res": "2.49"}]},
            {"pdb": "10IJ", "include": True, "include_confidence": 0.6, "name": "x"}]))
    recs = learnset.blind_records(tmp_path)
    assert {(r["round"], r["split"]) for r in recs} == {("r1", "train"), ("test", "heldout")}
    hug = next(r for r in recs if r["pdb"] == "9HUG")
    m = hug["match"]["current"]
    assert m["placement"] and m["name"] and m["res"] and m["relatedLines"] and not m["host"]
    assert "baseline" not in hug["auto"]  # no auto-8f82d60.json in this cache
    ij = next(r for r in recs if r["pdb"] == "10IJ")
    assert ij["match"]["current"] == {"include": False} and set(ij["auto"]["current"]) == {"include", "confidence"}
    assert learnset.blind_records(tmp_path / "nowhere") is None
