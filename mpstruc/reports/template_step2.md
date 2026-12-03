# Learning from the checklist: what changed in the drafts

Rules learned from the supervisor-approved checklist rows (TRAIN split only), checked against
official mpstruc entries, and scored once on the HELD-OUT rows. Aggregate numbers only: the
checklist is private (it lives in the gitignored `cache/template/`); the examples below are invented.

Commands:

```bash
python3 -m mpstruc.template_rules build      # learned tables -> template_rules.json
python3 -m mpstruc.template_eval --split train   # drafts vs approved checklist rows (TRAIN)
python3 -m mpstruc.listing_eval              # drafts vs official mpstruc entries (the guard)
```

## What the drafts now do

| Rule | Learned from | What it does | Invented example |
|---|---|---|---|
| Host as curators write it | `template_rules.json` 'host': per organism, the written forms in official entries since 2020 and in TRAIN rows | The most common valid form: the cell line for human cells, the abbreviated genus for E. coli, S. frugiperda, S. cerevisiae; never the strain. A misspelt form is never valid. | 'Homo sapiens' -> 'HEK293 cells'; 'Escherichia coli BL21(DE3)' -> 'E. coli' |
| Species without strain | official entries: the binomial in 261 of 313 cases where the PDB adds a strain, the PDB's text in 8 | Genus + epithet; 'sp.' names and viruses unchanged | 'Widgetia fictiva K-12' -> 'Widgetia fictiva' |
| Resolution with two decimals | 1142 of 1151 official entries since 2023; 96% of approved rows | '3.10', not '3.1' | |
| Study lead | official studies since 2023: when one structure's PDB title says apo / ligand-free, it leads 140 of 166 times (the lowest ID: 105) | `automation.batch_leads` puts an apo structure first, then one whose title names no ligand, partner or mutation, then the first deposited | a study of 'X bound to Y' (9AAA) and 'apo X' (9AAB) is listed under 9AAB |
| Setting after the protein | 87 of 109 settings in official names since 2023 follow the protein with a space | 'X in nanodiscs, apo form', 'X in nanodiscs with bound Y' | |
| Family wording | the protein's own mpstruc entries | 'apo state' / 'apo form' and '... conformation' / '... state' as that family writes them | |
| Complexes named from the PDB title | approved names of multi-protein entries | A structure of several different proteins with no mpstruc name is named by the title's complex phrase (method words, organism, leading state and conditions dropped), not 'Chain A / Chain B' | 'Cryo-EM structure of Widgetia WtpA-WtpB complex in nanodiscs' -> 'WtpA-WtpB complex' |
| Gene symbols in capitals | approved names | 'Wdgt9 ...' -> 'WDGT9 ...' | |
| G protein written 'alpha (q)' | PDB entity names | '- G<sub>q</sub> complex', not '- G protein complex' | |
| Nanobody35 is a helper | as Nb35 already was | not named as a partner | |

## Results

TRAIN (189 rows; used for development), before -> after:

| Measure | Before | After |
|---|---|---|
| name exact / token F1 | 6.3% (12/189) / 0.599 | 6.9% (13/189) / 0.617 |
| species exact / F1 | 75.1% (142/189) / 0.868 | 83.6% (158/189) / 0.898 |
| host exact / F1 | 15.9% (20/126) / 0.33 | 70.6% (89/126) / 0.806 |
| host, all rows (both empty = match) | 26.5% (50/189) | 63.0% (119/189) |
| resolution, draft text = approved text | 54.8% (103/188) | 94.1% (177/188) |
| domain, method, resolution value | unchanged | unchanged |
| related lines drafted / under the main PDB | 82.6% / 56.1% | 84.4% / 57.4% |
| related wording exact / F1 (all) | 20.1% / 0.519 | 20.6% / 0.531 |
| parent vs daughter | 61.4% (116/189) | 64.6% (122/189) |
| family master | 65.8% (73/111) | 66.7% (74/111) |
| family, subfamily (top 1, top 3) | unchanged | unchanged |

HELD-OUT (83 rows; scored once, at the end):

| Measure | Before | After |
|---|---|---|
| name exact / token F1 | 4.8% (4/83) / 0.645 | 4.8% (4/83) / 0.660 |
| species exact / F1 | 78.3% (65/83) / 0.854 | 88.0% (73/83) / 0.880 |
| host exact / F1 | 17.9% (12/67) / 0.371 | 71.6% (48/67) / 0.800 |
| host, all rows | 19.3% (16/83) | 62.7% (52/83) |
| resolution, draft text = approved text | 62.7% (52/83) | 92.8% (77/83) |
| domain 96.7%, method 95.1%, resolution value 96.4% | unchanged | unchanged |
| related lines drafted | 82.7% (134/162) | 85.8% (139/162) |
| ... under the main PDB | 59.9% (97/162) | 67.9% (110/162) |
| related wording exact / F1 (all) | 11.2% (15/134) / 0.519 | 12.2% (17/139) / 0.537 |
| related resolution right | 99.3% | 100.0% |
| parent vs daughter | 61.4% (51/83) | 67.5% (56/83) |
| family master | 71.7% (43/60) | 78.3% (47/60) |
| family 100%, subfamily 93.9% (top 3 97.6%) | unchanged | unchanged |

Held-out regressions, all of them: 5 hosts whose approved text writes the full 'Spodoptera
frugiperda' now drafted 'S. frugiperda'; 3 hosts whose approved text keeps the E. coli strain;
3 studies whose curators lead with a ligand-bound structure now led by another one (their
related lines no longer sit under the main PDB: 15 lines); 2 related lines in two studies worded
worse after their study's lead changed (other lines of the same studies improved); one protein of
two chains renamed from the title by its short name, where the approved name keeps the long name.

OFFICIAL entries (guard: 150 official parents and daughters of 2023-2024 papers, checklist PDBs left
out, `python -m mpstruc.listing_eval`):

| Measure | Before | After |
|---|---|---|
| name exact / F1 | 8.0% / 0.659 | 8.7% / 0.676 |
| species exact | 83.3% (125/150) | 91.3% (137/150) |
| host exact | 7.3% (9/124) | 86.3% (107/124) |
| resolution, draft text = official text | 48.0% (72/150) | 94.0% (141/150) |
| related under the main PDB | 65.1% (170/261) | 69.7% (182/261) |
| related F1 (all) | 0.586 | 0.606 |
| parent vs daughter / family master | 61.3% / 76.5% | 62.7% / 78.6% |
| domain, method, family, subfamily | unchanged | unchanged |

Automation backtest (`python -m mpstruc.automation backtest`, test period Jul-Dec 2025, release week,
old and new code on the same caches; model.json and reports/backtest.* were not rewritten): finds
91.4% at 49.5 a week either way; placement type right 81.2% -> 83.3%, fully right 64.3% -> 66.7%
(same-paper-batch fully right 66.1% -> 67.6%, same-protein 69.5% -> 72.6%).

`related lines under the main PDB` moves by about 2 lines between identical runs (the
non-determinism noted in step 1); differences of that size are noise.

## Left as they are: questions for the curators

* **'apo form' or 'apo state'?** The approved TRAIN rows split about evenly (10 / 12 where the draft
  says 'apo form'); official entries of 2023-2024 favour 'apo form' (54 / 26), those of 2025-2026
  'apo state' (43 / 25), with no pattern by date or curator in the checklist. Drafts keep 'apo form'
  unless the protein's family already writes 'apo state'.
* **'x-ray structure' or 'X-ray structure'?** Approved rows: 8 / 7; official entries since 2023: 28 / 21.
* **'S. frugiperda' or 'Spodoptera frugiperda'?** Both are common (checklist 28 / 11, official
  291 / 264); the drafts use the abbreviation.
* **E. coli strain**: kept in a few approved rows ('E. coli BL21(DE3)'), dropped in most.
* **'with bound X' or 'in complex with X'** for a protein partner, and **'bound to X'**: the
  corrections go both ways; the drafts keep the current rule (proteins 'in complex with', other
  ligands 'with bound').
* **Which structure leads a study** when none is apo: curators often pick the one the paper
  features; the drafts fall back to the first deposited.

## Step 3: review fixes

Reviewers' findings on steps 1-2, checked one by one. Aggregate numbers only; examples are invented.

| Finding | Verdict | What changed |
|---|---|---|
| Dropping gray text glued words together ('with bound' + gray ' ' + 'X' -> 'with boundX'), and one row's red family master was lost | Real: 16 places where a dropped gray run sat between two word characters; 13 of them, in 9 reviewed rows, needed the space | `template._join`: when a dropped run began or ended with a space or punctuation and words meet on both sides, one space is kept ('Class B' + gray '1' + red '2' still gives 'Class B2'). The 'original' text (red dropped) is joined the same way. |
| Red/gray shades missed, explicit 'auto' colour ignored | Real (dark red 107 characters in one reviewed row, mid gray 73 in two unreviewed rows) | Red: r >= 0x90 and r - max(g, b) >= 0x80; gray: a neutral level 0x90-0xFE; an explicit 'auto' on a run resets a style's colour to normal. Highlighting (w:highlight, w:shd) is not a review mark in the user's description and stays unread. Tests for styles.xml colours, 'auto', dark red and mid gray. |
| Red decisions outside the labels, Word comments, curators' asides | Real (2 reviewed rows change master: one to 'unique' by a red sentence, one to a daughter by the gray-join fix; comments decide one unreviewed row) | A red 'make X (as) a unique protein' / 'Not unique, family master: X' overrides the label (the label is kept as `masterLabelled`); Word comments are read and kept per row, and a comment that lists PDBs 'as unique proteins' applies to those rows. '//...//' asides and lines after 'In mpstruc-' are notes; an 'XXXX: Name: ...' line after the main entry starts that PDB's own entry; ', 3.56 Å: 9ABC' on its own paragraph joins the line before; the main PDB is never its own related line. A red 'upload it right after X (family master: Y)' is left as a sort hint (ambiguous; the official entry agrees). |
| Complex names from the title worse than the chain names | Real | `listing.title_complex_name`: 'The atomic coordinate(s) of' is a lead-in; 'In situ', 'Wild-type', 'apo', a leading 'Open/Closed conformation' and the organism (also 'E coli', a misspelt epithet, or the genus spelt differently) are stripped; topics ('... structures', '... biogenesis') and run-together typos are rejected; 'co-purified', 'attached' end the phrase; 'bcc:aa3' stays one name; when the title names a partner the chains carry ('in complex with Y', 'X complex with Y') the chain names are kept; a state or partner already in the complex name is not repeated. Invented-example tests. |
| Non-deterministic species, host, chain order | Real | The PDB's GraphQL API returned an entry's entities 1..n in one fetch and n..1 in a later one. `rcsb.entry_details` now asks for entity IDs (backfilled once for the cached entries, matched by description, length and UniProt) and returns entities in ID order. Relist run twice gives identical files. |
| 9T5P related line lost its partner | Rejected as a code change | The commit before step 2 gives the same 'additional structure' on today's caches: the PDB now maps that study's LRRC8D chain to another UniProt accession than the lead's, so partner and protein can no longer be told apart. Data drift, not a rule. |
| Cross-split leakage | Real but small | `split_rows` also joins rows by the official family master of any of their PDBs (snapshot) and by the main PDB's UniProt accessions (helpers in more than 5 rows, such as G proteins, do not count). The split was remade once (`parse --resplit`): 40 of 277 rows changed side; 0 of 218 family masters now cross the split. One name-only near-duplicate pair across the split (two supercomplexes of different organisms) is not joined by any key and stays. |
| Guard in-sample for the learned host forms and lead statistic | Real | `template_rules.py` leaves out the guard's 150 entries and their related structures. The host table's winning forms do not change, so the guard numbers below are the same and now out-of-sample. The lead count, without the guard: an apo-titled structure leads 127 of 151 studies (was 140 of 166). The lead rule itself is written by hand (`lead_rank`), not fitted. |
| Guard sample depends on the private cache | Real | The sample is frozen in `guard_sample.json` (public PDB IDs only; the same 150 as before); `listing_eval --resample` draws it again. |

Numbers after the fixes. HELD-OUT and TRAIN are on the remade split, so the "before" column is the
step-2 code (commit 3469dfb, its own parser and template_rules.json) re-run on the remade split and
the same caches; it is not comparable with the step-2 tables above.

| Measure | TRAIN before | TRAIN after | HELD-OUT before | HELD-OUT after |
|---|---|---|---|---|
| rows | 190 | 190 | 82 | 82 |
| name exact / F1 | 6.8% / 0.642 | 6.8% / 0.643 | 4.9% / 0.601 | 4.9% / 0.602 |
| species exact | 81.1% (154/190) | 81.1% | 93.9% (77/82) | 93.9% |
| host exact | 73.5% (97/132) | 73.5% | 65.6% (40/61) | 65.6% |
| related lines in the approved text | 371 | 367 | 176 | 175 |
| ... drafted / under the main PDB | 84.1% / 58.2% | 84.7% / 58.9% | 86.4% / 65.3% | 86.9% / 65.7% |
| related wording exact / F1 (all) | 22.4% / 0.550 | 23.5% / 0.561 | 9.2% / 0.497 | 9.2% / 0.500 |
| parent vs daughter | 67.9% (129/190) | 67.9% | 59.8% (49/82) | 59.8% |
| family master | 69.4% (84/121) | 69.4% | 74.0% (37/50) | 74.0% |
| family / subfamily top 1 | 96.7% / 83.2% | unchanged | 100% / 93.7% | unchanged |

The approved text the drafts are scored against changed with the parser fixes (fewer related
lines: asides and the main PDB no longer count; 'family master X' read again): the gains are mostly
in the truth, and the two rows whose master was corrected were drafted as related structures before
and after. The complex-name rules move the checklist name scores by one row at most.

OFFICIAL guard (the frozen 150 entries, now out-of-sample for everything learned): every measure
unchanged - name 8.7% / 0.676, species 91.3%, host 86.3% (107/124), resolution text 94.0%, related
under the main PDB 69.7%, parent vs daughter 62.7%, family master 78.6%.

Relist of data/candidates.json (`python -m mpstruc.automation relist`), on the same caches: the
step-2 code run twice gives the committed file unchanged (0 changes, identical output, so no drift
left); the new code run twice gives identical files. Against the step-2 code: 123 names (79 two
chains swapped into entity order, 12 title names back to chain names, 8 chain names to a title name,
24 title names rewritten or partners reordered), 30 species and 18 hosts (entity order), 5
descriptions and 13 related lines (partners in entity order).

Left open: a study whose depositors number the same proteins differently from entry to entry (a
viral receptor with a human chemokine as entity 5 in one entry and 6 in the next) still gets two
species within the study; fixing that needs a choice of the species' entity that does not follow
entity order (the membrane protein's own chain), which is a rule change for the curators to confirm.
