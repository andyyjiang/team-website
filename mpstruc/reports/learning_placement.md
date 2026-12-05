# Learning placement from drafts vs official mpstruc

What was learned for **placement** (parent / daughter / related, subfamily, owner) and **inclusion** from the
differences between the automation's drafts and official mpstruc, which is the truth: curators enter listings
from their own document, so curator decisions and feedback were used only as secondary evidence. Rules were
learned **only from the train split** of the learning dataset (`data/learning/split.json`, cut-off 2026-11-16).
The guard sample (`listing_eval`) and the held-out structures were left out of every count. The held-out
split was scored once, after the train gate.

## What the train differences are

| Source (train) | Placement / owner differences | Main cause |
|---|---|---|
| `pairs.jsonl` (61 drafted pairs) | placement 6, owner 11 | the paper's **head** (study lead) chosen differently (9N8Y vs mpstruc's 9Y1N; 9PWE vs 9ZYR), plus 2 `review` drafts |
| `blind.jsonl` r1-r3 (current automation, 279 listed and included) | owner 90 of 245 wrong | head choice: 57 related lines under the wrong head, 12 heads drafted as related, 10 daughters that mpstruc made lines of a paper-mate; 6 new parents that were lines |
| automation backtest, 2025 releases (814 structures mpstruc listed) | 295 not fully right | about 60% are head choice; then `review` with no default (34, 4.2%), new-protein subfamily (13), parent vs daughter |
| `curator_edits.jsonl` (20 train) | placement changed 6 | curators turned `review` into a daughter of the suggested parent 3 of 3 times on train (4 of 4 with held-out) |

### Head choice: tested again, still not learnable from the PDB entry

A per-study choice model (softmax over a study's members) was fitted on 1,407 official studies of 2020+ papers
(guard and held-out removed). Features: apo / ligand title, lowest / highest ID, ID position, best resolution,
resolution gap, focused or partial map, G protein, wild type, mutant, shortest title, title overlap with the
paper, first / last deposit. Scored 5-fold by study, it was right for **71.5%** of heads against **70.6%** for
the current rule (2.1). It won 72 studies and lost 60, which is not significant, and the gain was confined to
studies of 5+ members. Per paper year, the rule in place (apo title, then lowest ID) stays the best single rule
(73-76% for 2023-2026 papers; best resolution 33-42%, highest ID 14-24%). **No change was made.** This is
recorded as a "not rule" in CURATION_LESSONS section 6. Head choice remains the largest placement error.

### Partial protein matches: learnable, and the automation left them undecided

A structure that shares some, but not all, of its membrane proteins with listed entries (no exact match, no
shared paper) went to curators as `review` with no default, and every scorer counts that as wrong. Official
mpstruc decides these by how the protein sets relate (official parents and daughters of 2020+ papers, guard
and held-out removed):

| Relation to the earlier entries | Cases | Daughter | Parent | Daughter under the plurality parent | Decision |
|---|---|---|---|---|---|
| subset (a subcomplex) | 44 | 38 (86%) | 6 | 35 (80%) | **daughter**, confidence 0.80 |
| superset (protein plus a subunit / partner) | 83 | 54 (65%) | 29 | 44 (53%) | **daughter**, confidence 0.53 |
| overlap (complexes sharing a subunit) | 64 | 31 (48%) | 33 | 27 | stays `review` (coin flip) |

A relation becomes a default only with at least 20 cases and a daughter share of at least 60%.

## What changed in the code

* `mpstruc/placement_rules.py` (new): counts the table above on the current snapshot
  (`python -m mpstruc.placement_rules build`), and decides per relation. The output is `placement_rules.json`,
  which holds aggregate counts only.
* `automation.classify`: in the partial-protein branch, a subset becomes a daughter (rule `subcomplex`) and a
  superset a daughter (rule `supercomplex`) of the parent the rule already named. An overlap stays `review`.
  When a backtest refit adds a per-rule confidence for these rules to `model.json`, that confidence wins over
  the table's.
* **Automatic refresh:** the weekly job runs `python -m mpstruc.placement_rules refresh` before placing new
  structures. The count is deterministic for a snapshot. When no relation changes its decision, only the counts
  and confidences are written. When a decision flips, the guard sample is scored with the old and the new table,
  and the new one is written only if no placement figure (kind, master, subfamily, family) gets worse. On a
  failure or timeout the saved table stays. The file is in the bot's commit list. The daily job does not run
  it: it has no warm RCSB cache inside its 30-minute limit, and drafts are made weekly.
* The site's accuracy page names the two new rules. CURATION_LESSONS gets a new 2.15, a pointer from 2.8, and
  two entries in section 6. There are 7 new tests with invented examples.

## Gate (train) and held-out, before vs after

"Before" is `b70a17f` (the branch before this change). "After" is the same commit plus only this change,
run in a separate worktree so that parallel edits by other areas did not mix in.

| Check | Split | Before | After |
|---|---|---|---|
| listing_eval guard, 150 entries: placement type | guard | 94 | **98** |
| guard: master / subfamily / family | guard | 77/98, 139/150, 148/149 | 77/98, 139/150, 148/149 (same) |
| guard: every listing field, related lines | guard | unchanged | unchanged |
| backtest 2025 H1 (368): type / fully right | train | 309 / 238 | **311 / 240** |
| backtest 2025 H2 (446): type / fully right | train | 349 / 281 | **359 / 291** |
| backtest 2025: no default (`review`) | train | 34 of 814 (4.2%) | 10 (1.2%) |
| blind r1 / r2 / r3: kind, master, placement, subfamily | train | 92.1 / 78.2 / 80.2% kind | identical in every field |
| re-placed train arrivals (pairs, 61): type / fully right | train | 54 / 45 | 54 / 45 |
| re-placed train arrivals (misses, 32): type / fully right | train | 21 / 17 | **22 / 18** |
| **re-placed held-out arrivals (pairs, 30): type / fully right** | held-out | 21 / 18 | **22 / 19** |
| **re-placed held-out arrivals (misses, 26): type / fully right** | held-out | 21 / 12 | 21 / 12 |
| **blind test (78 listed): kind / master / placement** | held-out | 80.8 / 64.8 / 63.2% | identical |

How to read it:

* The blind scorer already read `review` as "daughter of the suggested parent". For the blind rounds this
  change only renames the rule and sets a confidence, so they do not move: 4, 6 and 8 decisions in r1-r3 and 2
  in test went from `review` to daughter.
* "Re-placed" means the structures of a week are placed with the code on the official snapshot just before
  them (train: 2 Oct for the 15 Oct arrivals, 15 Oct for the 6 Nov ones; held-out: 6 Nov for all), against the
  official listing.

**Regressions, stated plainly.** In the backtest, 5 structures that are new parents and 6 that are related
lines went from `review` (no default) to a wrong daughter default. On held-out, 9TGP and 9W5B also went from
`review` to a wrong daughter: mpstruc lists both as related lines under a paper-mate (a head-choice case). In
train, 5XTH (a new parent) became a wrong daughter. Per structure, the defaults are right less often than the
entry-level rates in the table: in the backtest, subcomplex 7 of 13 and supercomplex 5 of 11. That is because
a head's paper-mates are related lines, so the shown confidence is optimistic for non-head structures. A
backtest refit of `model.json` would replace it.

## Inclusion (membrane yes / no, misses, rejected but listed)

* **Awaiting-paper rule (1.1) holds on train.** In blind r1-r3, structures still citing "To be published" or a
  preprint with membrane likelihood of at least 0.41 were listed 12 of 102 times, against 279 of 485 published
  ones. Excluding them is right. The one rejected-but-listed structure, 9WFO, is in the held-out weeks and was
  not used.
* **Misses** in train (32) are back-catalogue releases outside the 26-week search window: they are not an
  inclusion error.
* **Blind train inclusion errors** (14 of 2,139) are known non-rules (MR1-TCR, Erlin oligomers, the 9ZRT ID
  typo), the five awaiting TRPV1 structures (11CJ-11CO), and two false inclusions. No new rule is supported.

## Left open

* Head choice: about 60% of wrong placements, with no PDB-only signal found (1,407 studies). A signal from
  outside the PDB entry (the paper's figure 1, abstract wording) would be needed.
* Overlap cases stay with curators (31 vs 33).
* A superset that mpstruc made a new parent (29 of 83) is not separable with the features counted: the share
  of shared proteins and the number of earlier parents do not split it.
