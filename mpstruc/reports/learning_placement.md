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

| Relation to the entries under the parent the rule names | Cases | Daughter | Parent | Daughter under that parent | Decision |
|---|---|---|---|---|---|
| subset (a subcomplex), sharing the parent's own protein | 34 | 29 | 5 | 28 (82%) | **daughter**, confidence 0.82 |
| superset (protein plus a subunit / partner), sharing the parent's own protein | 72 | 49 (68%) | 23 | 43 (59.7%) | stays `review` |
| overlap (complexes sharing a subunit) | 87 | 44 | 43 | 27 | stays `review` (coin flip) |
| unanchored (shared only through a chain the parent lacks, or a G protein / arrestin / antibody) | 21 | 16 | 5 | 9 (43%) | stays `review` |

A relation becomes a default only with at least 20 cases and with **the rule's own output** (daughter
under the parent it names) right in at least 60% of them.

**Corrected after review (Dec 2026).** The first version of this rule (cef7018) had two faults, both
found by the verification pass:

* It gated on "daughter anywhere" (superset 54 of 83, 65%) although what it suggests is "daughter of
  the plurality parent" (44 of 83, 53%). Superset was switched on below its own bar.
* It measured the relation against *any* earlier entry sharing a protein but named the plurality parent,
  so the two could come from different entries, and the shared protein could be a peptide ligand, G
  protein or partner chain. On the current drafts this made 31 `review` structures daughters, several
  plainly wrong: amyloid-beta fibrils (30ZN, 9VXE, 9ONC, 9XGU) became "subcomplexes" of FPR2 (6OMM, the
  only shared protein being the Abeta ligand of an FPR2 entry); mosquito OPN3-G<sub>i</sub> (28VK) a
  daughter of the mu-opioid receptor-G<sub>i</sub> entry; a ribosome-SecYEG complex (9T5G) one of
  Complex I; C3aR-G<sub>o</sub> (9KVS) and B1R (9LFA) daughters of other GPCRs through fusions or G
  proteins.

Now the relation is measured only against the entries under the named parent, the shared proteins must
include the parent entry's own protein (G protein, arrestin and antibody chains do not count), and the
counts above are made the same way. On the current drafts all 9 structures named above went back to
`review`, and 8 subcomplex defaults remain (11UF AMPA receptor-TARP-CNIH, 9PEW ATP synthase, 9QFP and
9WLS photosystem I, 9WAJ Na<sup>+</sup>,K<sup>+</sup>-ATPase, 9XEB and 9XRY complex II, 9XH2 US28),
against 31 before (15 subcomplex, 16 supercomplex).

## What changed in the code

* `mpstruc/placement_rules.py` (new): counts the table above on the current snapshot
  (`python -m mpstruc.placement_rules build`), and decides per relation. The output is `placement_rules.json`,
  which holds aggregate counts only.
* `automation.classify`: in the partial-protein branch, a subset of the entries under the named parent that
  shares the parent's own protein becomes a daughter of it (rule `subcomplex`). Superset, overlap and
  unanchored cases stay `review` (the `supercomplex` rule exists but is off in the table).
  `placement_rules.partial_case` is shared by classify and the counts, so the table counts exactly what
  the rule outputs.
  When a backtest refit adds a per-rule confidence for these rules to `model.json`, that confidence wins over
  the table's.
* **Automatic refresh:** the weekly job runs `python -m mpstruc.placement_rules refresh` before placing new
  structures. The count is deterministic for a snapshot. When no relation changes its decision, only the counts
  and confidences are written. When a decision flips, the guard sample is scored with the old and the new table,
  and the new one is written only if no placement figure (kind, master, subfamily, family) gets worse. On a
  failure or timeout the saved table stays. The file is in the bot's commit list. The daily job does not run
  it: drafts are made weekly.
* The site's accuracy page names the two new rules. CURATION_LESSONS gets a new 2.15, a pointer from 2.8, and
  two entries in section 6. There are 7 new tests with invented examples.

## Gate (train) and held-out, before vs after

"Before" is `b70a17f` (the branch before any placement learning). "First version" is cef7018 as first
reported. "Now" is the corrected rule (relation under the named parent, anchored on the parent's own
protein, gated on daughter-under-that-parent), with the naming and field learning in place. All run
offline on the same cache.

| Check | Split | Before | First version | **Now** |
|---|---|---|---|---|
| listing_eval guard, 150 entries: placement type | guard | 94 | 98 | **96** |
| guard: master / subfamily / family | guard | 77/98, 139/150, 148/149 | same | same |
| backtest 2025 H1 (368): type / fully right | train* | 309 / 238 | 311 / 240 | 310 / 239 |
| backtest 2025 H2 (446): type / fully right | train* | 349 / 281 | 359 / 291 | 354 / 286 |
| backtest 2025: no default (`review`) | train* | 34 of 814 | 10 | 27 |
| backtest: **per-structure precision of the new defaults** | train* | — | subcomplex 7/13, supercomplex 5/11 | **subcomplex 6/7** |
| blind r1 / r2 / r3: kind, master, placement, subfamily | train | 92.1 / 78.2 / 80.2% kind | identical | identical |
| re-placed train arrivals (pairs 61 / misses 32): type / fully right | train | 54/45, 21/17 | 54/45, 22/18 | 54/45, 21/17 |
| **re-placed held-out arrivals (pairs, 30): type / fully right** | held-out | 21 / 18 | 22 / 19 | **21 / 18** |
| **re-placed held-out arrivals (misses, 26): type / fully right** | held-out | 21 / 12 | 21 / 12 | 21 / 12 |
| **blind test (78 listed): kind / master / placement** | held-out | 80.8 / 64.8 / 63.2% | identical | identical |

\* The 2025 backtest years are also counted in the 2020+ table, so the backtest is not out-of-sample for
this rule.

How to read it, honestly:

* **There is no held-out evidence for this rule.** The first version's "held-out 18 -> 19 of 30" was one
  structure (34BQ), and it came only from the re-placement scorer counting `review` as wrong. 34BQ was
  already `review` under the right parent (6WB9); the blind scorer, which reads `review` as "daughter of
  the suggested parent", did not move at all. The same version also gave 9TGP and 9W5B wrong daughter
  defaults on held-out, so its new held-out defaults were right 1 of 3. The corrected rule fires on none
  of the 56 held-out structures; it changes no held-out figure.
* The guard +4 (94 -> 98) and backtest gains of the first version came from the same convention (a
  default shown instead of `review`) and partly from the superset default that did not meet its own bar.
  The corrected rule keeps +2 on the guard (two subcomplex defaults, both right) and, in the backtest,
  is right per structure 6 of 7 times.
* Under the blind convention (`review` = daughter of the suggested parent) the rule changes nothing:
  what it adds is a stated default and a confidence for the subcomplex case, not a better placement
  decision.

## Daily job

The daily check does not refresh this table (drafts are made weekly; the weekly run refreshes it with its
guard).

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
* Overlap cases stay with curators (44 daughters vs 43 parents of 87).
* Supersets stay with curators: 43 of 72 under the named parent, just under the bar. A superset that
  mpstruc made a new parent (23 of 72) is not separable with the features counted: the share
  of shared proteins and the number of earlier parents do not split it.
