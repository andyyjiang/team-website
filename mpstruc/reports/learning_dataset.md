# The learning dataset: automation drafts vs official mpstruc

Built by `python -m mpstruc.learnset build` from git history and saved data (after `python -m mpstruc.learnlog backfill` / `record`). Curators write listings in their own document and enter them in official mpstruc themselves, so **official mpstruc is the truth**; the automation's drafts (`data/candidates.json`) and the curators' saved decisions (`data/curation.json`) are compared with it.

Latest official snapshot: 2026-11-20 17:22:23.0. Snapshots in git: 2026-10-02 (29bc2c9), 2026-10-15 (51ee711), 2026-10-15 (7b95c18), 2026-11-06 (9439447), 2026-11-16 (5bc47f3), 2026-11-20 (a3fa727), 2026-11-20 (51a26e8).

## Files

| File | What one line is | Train | Held-out |
|---|---|---|---|
| `data/learning/pairs.jsonl` (pair) | structure newly in mpstruc that the automation drafted: draft, official listing, match per field | 61 | 30 |
| `data/learning/pairs.jsonl` (miss) | structure newly in mpstruc the automation never drafted | 32 | 26 |
| `data/learning/pairs.jsonl` (change) | existing listing mpstruc edited or moved | 2 | 7 |
| `data/learning/pairs.jsonl` (removed) | structure mpstruc stopped listing | 0 | 0 |
| `data/learning/curator_edits.jsonl` | structure a curator decided by hand (53 curation.json versions): draft -> curator per field | 20 | 15 |
| `data/learning/feedback.jsonl` | curator comment to the AI, sorted into fields | 0 | 5 |
| `data/learning/blind.jsonl` | structure of a blind round (Jan-Jun 2026 releases): truth vs automation baseline 8f82d60 and current 0788a40 | 2468 | 672 |

## Train / held-out split

Deterministic and by time. Each record's week is the ISO week (Monday) of the official snapshot it was found in, or of the curator's decision / comment. Going back from the newest week, whole weeks are held out until they hold at least 25% of the arrivals (pair + miss records). **Cut-off: 2026-11-16**; everything dated on or after it is held out (`data/learning/split.json` lists the cut-off, the held-out snapshots and the counts). The cut-off rolls forward as daily checks add weeks; a rule learned on train is scored once on the held-out weeks of the build it was learned from. The blind rounds keep their frozen split: r1, r2, r3 train, test held out.

| Week | Arrivals | Split |
|---|---|---|
| 2026-10-12 | 55 | train |
| 2026-11-02 | 38 | train |
| 2026-11-16 | 56 | heldout |

## Per snapshot

| Snapshot (lastEdit) | Week | Split | Drafted (pair) | with full listing text | Never drafted (miss) | Edits/moves (change) | Removed |
|---|---|---|---|---|---|---|---|
| 2026-10-15 18:08 | 2026-10-12 | train | 42 | 10 | 13 | 1 | 0 |
| 2026-11-06 16:26 | 2026-11-02 | train | 19 | 6 | 19 | 1 | 0 |
| 2026-11-16 20:30 | 2026-11-16 | heldout | 30 | 12 | 14 | 2 | 0 |
| 2026-11-20 17:22 | 2026-11-16 | heldout | 0 | 0 | 12 | 5 | 0 |

## Automation draft vs official, per field

Exact agreement after decoding markup and lowercasing; resolution compared as a number. Text fields (name ... doi) exist only where mpstruc lists the structure as a parent or daughter; `line` is the related line where mpstruc writes one.

| Field | Train | Held-out | All |
|---|---|---|---|
| desc | 1/16 (6%) | 2/12 (17%) | 3/28 (11%) |
| doi | 16/16 (100%) | 12/12 (100%) | 28/28 (100%) |
| domain | 16/16 (100%) | 12/12 (100%) | 28/28 (100%) |
| host | 6/16 (38%) | 3/12 (25%) | 9/28 (32%) |
| line | 0/12 (0%) | 3/14 (21%) | 3/26 (12%) |
| name | 0/16 (0%) | 3/12 (25%) | 3/28 (11%) |
| owner | 46/57 (81%) | 19/29 (66%) | 65/86 (76%) |
| placement | 55/61 (90%) | 21/30 (70%) | 76/91 (84%) |
| pmid | 16/16 (100%) | 11/12 (92%) | 27/28 (96%) |
| res | 16/16 (100%) | 12/12 (100%) | 28/28 (100%) |
| species | 14/16 (88%) | 7/12 (58%) | 21/28 (75%) |
| subgroup | 59/59 (100%) | 29/30 (97%) | 88/89 (99%) |

Placement, draft -> official: related -> related 44, daughter -> daughter 16, related -> description 13, related -> daughter 5, parent -> parent 3, daughter -> related 2, review -> parent 2, review -> related 2, review -> daughter 1, parent -> daughter 1, review -> description 1, daughter -> description 1.

Curators' saved decisions vs official (structures decided by hand before they appeared): owner 5/6 (83%), placement 5/6 (83%), subgroup 5/6 (83%).

## Misses: in mpstruc, never drafted

58 structures. By how mpstruc lists them: daughter 19, description 12, parent 8, related 19. 6 sit under a structure the automation did draft (siblings it left out: 9WF2, 9WF3, 9WF9, 9WFC, 9WFL, 9WFN). The rest are under entries the automation never drafted; the history analysis found those to be older releases (2011-2025) mpstruc added from its back catalogue, outside the automation's 26-week PDB window, so the weekly search could not have drafted them. They are still full truth listings to run the listing code on blind.

Top subfamilies: G Protein-Coupled Receptors: Class A 18, Cytokine Receptors 9, Carboxylases 6, ATP Binding Cassette (ABC) Transporters 5, Solute Carrier (SLC) Transporter Superfamily 4, Cys-Loop Receptor Family 3, Electron Transport Chain Supercomplexes (Respirasome) 3, Adventitious Membrane Proteins: Beta-sheet Pore-forming Toxins/Attack Complexes 3.

| Snapshot | Misses |
|---|---|
| 2026-10-15 | 3SQ6, 8FYN, 8HK2, 8HK3, 8HK5, 8QMP, 8ZRN, 8ZRP, 9ETZ, 9JEL, 9JF3, 9L0B, 9L0C |
| 2026-11-06 | 5XTH, 5XTI, 5Z62, 6HIJ, 7TBW, 7TBY, 7TBZ, 7TC0, 8C7M, 8CR5, 8CR6, 8CRB, 8ODX, 8ODZ, 8OE0, 8OE4, 8PB1, 8QQD, 8QQJ |
| 2026-11-16 | 7XXH, 7XXI, 7ZI0, 8K9K, 8K9L, 8QJ2, 8TB0, 8TB7, 9WF2, 9WF3, 9WF9, 9WFC, 9WFL, 9WFN |
| 2026-11-20 | 3UZA, 3UZC, 5JZH, 5JZT, 5JZW, 5V54, 7VKU, 8HNK, 8HNL, 8HNM, 8HNN, 9IMA |

## Listings mpstruc corrected itself

| Snapshot | PDB | Fields |
|---|---|---|
| 2026-10-15 | 9T7P | desc |
| 2026-11-06 | 6ETI | desc |
| 2026-11-16 | 4BZA | subgroupName |
| 2026-11-16 | 4C00 | subgroupName |
| 2026-11-20 | 7E4H | kind, name, owner |
| 2026-11-20 | 7E4I | ownerKind |
| 2026-11-20 | 9P0K | ownerKind |
| 2026-11-20 | 9P0L | ownerKind |
| 2026-11-20 | 9P0M | kind, owner |

## Rejected, but mpstruc lists it

1 structures were rejected in some data/curation.json version and are in the latest official snapshot (the official listing wins over the curation status).

| PDB | First rejected | Reason | By | Status now | In mpstruc since | Official listing |
|---|---|---|---|---|---|---|
| 9WFO | 2026-11-06 | unpublished | auto | rejected | 2026-11-16 | daughter of 9BUM in Carboxylases |

## Accepted by curators, not in mpstruc yet

18 structures are in Editing, approved, submitted or pushed in data/curation.json but not in the latest snapshot (lastEdit 2026-11-20, still the same export when last downloaded on 2026-12-03). Days = from the decision to that download; '-' = decided after it.

| PDB | Stage | Since | Days | Released | Placement |
|---|---|---|---|---|---|
| 12PO | editing | 2026-12-05 | - | 2026-12-02 | daughter of 4PIR |
| 12PP | editing | 2026-12-05 | - | 2026-12-02 | related of 12PO |
| 12PQ | editing | 2026-12-05 | - | 2026-12-02 | related of 12PO |
| 12PR | editing | 2026-12-05 | - | 2026-12-02 | related of 12PO |
| 12PT | editing | 2026-12-05 | - | 2026-12-02 | related of 12PO |
| 12PU | editing | 2026-12-05 | - | 2026-12-02 | related of 12PO |
| 12PV | editing | 2026-12-05 | - | 2026-12-02 | related of 12PO |
| 12PW | editing | 2026-12-05 | - | 2026-12-02 | related of 12PO |
| 12PX | editing | 2026-12-05 | - | 2026-12-02 | related of 12PO |
| 21FS | approved | 2026-11-13 | 20 | 2026-11-11 | parent |
| 22XS | approved | 2026-11-06 | 27 | 2026-11-04 | related of 22XP |
| 30CI | pushed | 2026-12-04 | - | 2026-11-25 | parent |
| 34OA | approved | 2026-11-19 | 14 | 2026-11-18 | daughter of 6M18 |
| 35YU | approved | 2026-11-06 | 27 | 2026-11-04 | daughter of 6BD4 |
| 43YC | approved | 2026-12-04 | - | 2026-11-11 | parent |
| 9I1Z | approved | 2026-11-13 | 20 | 2026-07-29 | daughter of 9KH5 |
| 9PTT | approved | 2026-11-07 | 26 | 2026-11-04 | daughter of 6BD4 |
| 9ZJH | approved | 2026-12-04 | - | 2026-11-25 | daughter of 2R4R |

Approved once and later rejected: 22XQ.

## Curator edits (secondary signal)

35 structures decided by hand in any of the 53 data/curation.json versions (approved 15, editing 9, rejected 11). Per field: how often the curator changed the automation's value, and kept it. Curator edits are not the truth (curators upload from their own document); they are a hint where mpstruc has not listed the structure yet.

| Field | Changed | Kept | Reached mpstruc: draft right | curator right |
|---|---|---|---|---|
| doi | 0 | 2 | - | - |
| domain | 0 | 3 | - | - |
| host | 0 | 3 | - | - |
| ligandNotes | 1 | 1 | - | - |
| membrane | 7 | 24 | 6/6 (100%) | 6/6 (100%) |
| method | 0 | 3 | - | - |
| name | 2 | 1 | - | - |
| owner | 1 | 20 | 4/6 (67%) | 5/6 (83%) |
| pdbTitle | 1 | 2 | - | - |
| placement | 6 | 18 | 1/6 (17%) | 2/6 (33%) |
| pmid | 0 | 2 | - | - |
| relatedLines | 1 | 2 | - | - |
| res | 0 | 3 | - | - |
| species | 0 | 3 | - | - |
| subgroup | 2 | 22 | 5/6 (83%) | 5/6 (83%) |

## Curator feedback (secondary signal)

5 comments (7 data/feedback.json versions). Fields each is about (a comment can name several):

| Field | Comments | PDB |
|---|---|---|
| desc | 2 | 9WFO, 43YC |
| host | 1 | 43YC |
| membrane | 2 | 24VA, 9W91 |
| name | 1 | 33WJ |
| placement | 2 | 9WFO, 33WJ |
| relatedLines | 2 | 9WFO, 43YC |

Commented structures mpstruc lists now: 9WFO (daughter of 9BUM).

## Blind rounds (reused)

PDB release weeks 7 Jan - 17 Jun 2026, curated blind and scored against mpstruc (`mpstruc/mpstruc/blind.py`, `reports/blind_learning.md`). Per structure: mpstruc's truth and the automation's decisions at the setup baseline (`baseline`, 8f82d60, identical to 57fded3 before round 1) and after round 3 (`current`, 0788a40). Caveat from the blind report: the baseline's test totals were seen while the rules were made, and `current` on r1-r3 is scored on the rounds its rules came from (an optimistic train score). Scored here with the simple exact-match rules of this report, so the rates differ from the blind report's own scorer.

| Round | Split | Structures | Listed in mpstruc | Membrane / not / uncertain |
|---|---|---|---|---|
| r1 | train | 716 | 89 | 89 / 530 / 97 |
| r2 | train | 806 | 101 | 101 / 541 / 164 |
| r3 | train | 946 | 101 | 101 / 777 / 68 |
| test | heldout | 672 | 78 | 78 / 544 / 50 |

| Field | baseline train | baseline held-out | current train | current held-out |
|---|---|---|---|---|
| domain | 83/83 (100%) | 27/27 (100%) | 87/87 (100%) | 27/27 (100%) |
| family | 256/260 (98%) | 76/76 (100%) | 277/279 (99%) | 76/76 (100%) |
| host | 53/83 (64%) | 22/27 (81%) | 63/87 (72%) | 19/27 (70%) |
| include | 2108/2139 (99%) | 620/622 (100%) | 2125/2139 (99%) | 619/622 (100%) |
| method | 80/83 (96%) | 26/27 (96%) | 84/87 (97%) | 26/27 (96%) |
| name | 2/83 (2%) | 1/27 (4%) | 6/87 (7%) | 2/27 (7%) |
| owner | 145/229 (63%) | 46/69 (67%) | 155/245 (63%) | 46/69 (67%) |
| placement | 225/260 (87%) | 63/76 (83%) | 242/279 (87%) | 63/76 (83%) |
| relatedLines | 3/55 (5%) | 2/20 (10%) | 6/59 (10%) | 3/20 (15%) |
| res | 81/83 (98%) | 27/27 (100%) | 85/87 (98%) | 27/27 (100%) |
| species | 78/83 (94%) | 25/27 (93%) | 84/87 (97%) | 26/27 (96%) |
| subgroup | 236/260 (91%) | 72/76 (95%) | 266/279 (95%) | 74/76 (97%) |

`include` is scored on structures mpstruc lists or that are clearly not membrane proteins (uncertain ones are left out); the other fields on listed structures the automation included.

## Using it

* Learn rules only from train records; score a change once on the held-out ones, as the blind rounds did.
* Truth is the `official` field. `curator` / `mpEdited` and feedback are hints, weighted below mpstruc.
* The daily check appends to `pairs.jsonl`; `learnset build` rebuilds the other files and this report.
* The time split is small today: grow it with the daily check before trusting per-field rates under ~30.
