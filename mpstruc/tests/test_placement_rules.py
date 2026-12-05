"""placement_rules: partial-protein placements learned from official mpstruc (invented examples)."""
import json

from mpstruc import placement_rules as pr
from mpstruc.automation import Known


def _s(core, cit, rel):
    return {"core": set(core), "citation": set(cit), "released": rel}


def _k(pdb, kind, parent, core, cit, rel, sg="G01-S001"):
    key = parent if kind == "parent" else f"{parent}-{pdb}"
    return Known(pdb, key, kind, sg, parent, key, rel, _s(core, cit, rel))


def test_relation_of_protein_sets():
    assert pr.relation({"A"}, [{"A", "B"}]) == "subset"
    assert pr.relation({"A", "B", "C"}, [{"A", "B"}]) == "superset"
    assert pr.relation({"A", "C"}, [{"A", "B"}]) == "overlap"
    # an exact match anywhere is not a partial case (classify's same-protein rule takes it)
    assert pr.relation({"A"}, [{"A", "B"}, {"A"}]) is None
    assert pr.relation({"A"}, []) is None
    assert pr.relation({"A"}, [{"X"}]) is None  # shares nothing
    # subset wins over superset when both occur
    assert pr.relation({"A", "B"}, [{"A", "B", "C"}, {"A"}]) == "subset"


def test_decide_needs_enough_cases_and_a_clear_majority():
    counts = {"subset": {"n": 40, "daughter": 34, "parent": 6, "daughter_under_top_parent": 30},
              "superset": {"n": 10, "daughter": 9, "parent": 1, "daughter_under_top_parent": 9},
              "overlap": {"n": 60, "daughter": 31, "parent": 29, "daughter_under_top_parent": 25}}
    d = pr.decide(counts)
    assert d["subset"]["placement"] == "daughter" and d["subset"]["confidence"] == 0.75
    assert d["subset"]["rule"] == "subcomplex"
    assert d["superset"]["placement"] == "review"  # 9 of 10, but under MIN_N cases
    assert d["overlap"]["placement"] == "review"   # 52%: no clear majority
    assert pr.decision("subset", {"decision": d})["confidence"] == 0.75
    assert pr.decision("overlap", {"decision": d}) is None
    assert pr.decision(None, {"decision": d}) is None


def test_count_compares_with_earlier_entries_of_other_papers():
    P, Q = "G01-S001-P0001", "G01-S001-P0002"
    entries = [
        _k("1CPX", "parent", P, ["A", "B"], ["p0"], "2019-01-01"),   # before SINCE: context only
        _k("7SAM", "daughter", P, ["A", "B"], ["p0"], "2020-06-01"),  # same paper as 1CPX: no earlier entry
        _k("7SUB", "daughter", P, ["A"], ["p1"], "2021-01-01"),       # subcomplex: daughter under P
        _k("7SUP", "parent", Q, ["A", "B", "C"], ["p2"], "2022-01-01"),  # superset, made a new parent
        _k("7PLS", "daughter", P, ["A", "D"], ["p3"], "2023-01-01"),  # contains 7SUB's A: superset
        _k("7OVL", "daughter", Q, ["C", "E"], ["p5"], "2024-01-01"),  # shares C with 7SUP only: overlap
        _k("1OLD", "daughter", P, ["Z"], ["p4"], "2015-01-01"),
    ]
    c = pr.count(entries)
    assert c["subset"] == {"daughter": 1, "daughter_under_top_parent": 1, "n": 1}
    assert c["superset"] == {"daughter": 1, "daughter_under_top_parent": 1, "n": 2, "parent": 1}
    assert c["overlap"] == {"daughter": 1, "daughter_under_top_parent": 1, "n": 1}
    # excluded structures (guard, held-out) are not counted, but still serve as earlier entries
    c2 = pr.count(entries, exclude={"7SUB"})
    assert c2["subset"] == {} and c2["superset"]["n"] == 2


def test_heldout_pdbs_reads_the_learning_split(tmp_path):
    (tmp_path / "split.json").write_text(json.dumps({"heldoutSnapshots": ["abcdef123456"]}))
    (tmp_path / "pairs.jsonl").write_text("\n".join(json.dumps(r) for r in [
        {"pdb": "1TRN", "snapshotSha": "000000000000", "type": "pair"},
        {"pdb": "1HLD", "snapshotSha": "abcdef123456", "type": "miss"}]) + "\n")
    (tmp_path / "blind.jsonl").write_text("\n".join(json.dumps(r) for r in [
        {"pdb": "2TRN", "split": "train"},
        {"pdb": "2TST", "split": "heldout", "truth": {"entry_pdb": "2ENT", "master_pdb": "2MST"}}]) + "\n")
    assert pr.heldout_pdbs(tmp_path) == {"1HLD", "2TST", "2ENT", "2MST"}
    assert pr.heldout_pdbs(tmp_path / "missing") == set()


def _doc(dec):
    return {"decision": dec, "partial": {}}


def test_refresh_applies_counts_when_no_decision_changes(tmp_path, monkeypatch):
    path = tmp_path / "placement_rules.json"
    dec = {"subset": {"placement": "daughter", "confidence": 0.8, "rule": "subcomplex", "why": "a"}}
    path.write_text(json.dumps(_doc(dec)))
    monkeypatch.setattr(pr, "TABLE_PATH", path)
    new = _doc({"subset": dict(dec["subset"], confidence=0.9)}) | {"partial": {"subset": {"n": 99}}}
    monkeypatch.setattr(pr, "build", lambda write=False: new)
    calls = []
    out = pr.refresh(run_guard=lambda d: calls.append(d) or {})
    assert out["status"].startswith("applied") and not calls  # no guard run needed
    assert json.loads(path.read_text())["partial"] == {"subset": {"n": 99}}


def test_refresh_keeps_the_old_table_when_the_guard_gets_worse(tmp_path, monkeypatch):
    path = tmp_path / "placement_rules.json"
    old = _doc({"subset": {"placement": "review"}})
    path.write_text(json.dumps(old))
    monkeypatch.setattr(pr, "TABLE_PATH", path)
    new = _doc({"subset": {"placement": "daughter", "confidence": 0.8, "rule": "subcomplex", "why": "b"}})
    monkeypatch.setattr(pr, "build", lambda write=False: new)
    is_old = lambda d: d["decision"]["subset"]["placement"] == "review"
    worse = lambda d: {"kind": 100 if is_old(d) else 99, "master": 50}
    out = pr.refresh(run_guard=worse)
    assert out["status"].startswith("kept") and json.loads(path.read_text()) == old
    better = lambda d: {"kind": 100 if is_old(d) else 101, "master": 50}
    out = pr.refresh(run_guard=better)
    assert out["status"] == "applied (guard not worse)" and json.loads(path.read_text()) == new


def test_not_worse():
    assert pr.not_worse({"kind": 3, "master": 2}, {"kind": 3, "master": 2})
    assert not pr.not_worse({"kind": 3, "master": 2}, {"kind": 4, "master": 1})
