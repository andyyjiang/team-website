# Blind round 3: what was applied

Changes made after the r3 analyses (inclusion, placement, naming, fields/related lines). Each was measured with
`python -m mpstruc.blind automation r3`, `... r1` and `... r2` (the earlier rounds) and on the official guard
(`python -m mpstruc.listing_eval`, 150 entries of 2023-2024 papers). The test split was not read, scored or
relabelled. The general rules for curators are in `../../CURATION_LESSONS.md` (revised for r3; rules marked
*(code)* are the ones below).

## Harness labels (r1, r2, r3)

The no-UniProt 'uncertain' rule (r2) now works per chain (`membrane.no_uniprot_segments`): a structure whose
G protein, Fab or nanobody has UniProt entries but whose receptor chain has none is judged on that chain.
`python -m mpstruc.blind relabel` was rerun: r3 +8 'uncertain' (consensus olfactory receptors), r1 +6
(zebrafish TAAR entries), r2 +0. Old labels are in `cache/blind/<split>/truth.before-relabel.json`.
`base-rl` below is the round-start decisions (HEAD 6cbb604) rescored on the new labels. With the OLD r3 labels,
the 8 consensus ORs would count as SCREEN false positives for `after`. The LLM's r3 SCREEN on the new labels is
P 1.0 / R 0.97. **Test split:** it still has the old labels (as noted in r2).

## Automation, before and after

| Metric | r3 before | r3 after | r1 before | r1 after | r2 before | r2 after |
|---|---|---|---|---|---|---|
| SCREEN P / R / F1 | 0.967 / 0.879 / 0.921 | **1.0 / 1.0 / 1.0** | 1.0 / 1.0 / 1.0 | 0.938 / 1.0 / 0.968 | 1.0 / 0.891 / 0.943 | 0.976 / 0.891 / 0.932 |
| SCREEN FP / FN | 1 / 4 | 0 / 0 | 0 / 0 | 1 / 0 | 0 / 5 | 1 / 5 |
| uncertain included | 37/68 | 43/68 | 60/97 | 59/97 | 53/94 | 53/94 |
| LISTING included | 88/101 | **98/101** | 88/89 | 89/89 | 92/101 | 92/101 |
| family | 85 | 96 | 88 | 89 | 92 | 92 |
| subfamily | 78 | 89 | 84 | 85 | 92 | 92 |
| kind | 70 | 81 | 81 | 82 | 79 | 79 |
| master | 38/86 | 45/86 | 55/77 | 55/77 | 55/92 | 55/92 |
| placement | 38/88 | **46/98** | 63/88 | 63/89 | 60/92 | 60/92 |
| name exact (token F1) | 0/28 (0.570) | 1/31 (0.594) | 1/30 (0.685) | 1/30 (0.690) | 2/26 (0.724) | 2/26 (0.731) |
| species / host | 25 / 21 of 28 | 29 / 24 of 31 | 30 / 23 of 30 | 30 / 23 of 30 | 25 / 16 of 26 | 25 / 16 of 26 |
| resolution / method | 28 / 28 | 31 / 31 of 31 | unchanged | unchanged | unchanged | unchanged |
| related line under the entry | 28/64 | 35/69 | 41/59 | 41/59 | 42/66 | 42/66 |
| related line exact | 3/28 | 7/35 | 16/41 | 16/41 | 2/42 | 2/42 |
| own line exact (F1) | 3/60 (0.276) | 7/67 (0.391) | 16/58 (0.489) | 16/59 (0.481) | 2/65 (0.310) | 2/65 (0.297) |
| error items | 112 | 98 | 74 | 74 | 107 | 108 |

Changes on the earlier rounds:
* r1: +1 listed (9P8A, a study part), −1 uncertain (9U9H, vaccinia tubular element, now capped by the viral
  rule), +1 FP (9J93, a native GluA1/A4 ATD-only map; study part of a paper whose TMD maps are listed).
* r2: +1 FP (9YFW, a VPS13A bridge-domain map; protein subset of a listed TM-resolved mate). Line F1 −0.013 from
  the NTSR1 study's GTP wording, where mpstruc kept depositor notation.

## Guard (listing_eval, 150 official entries), before and after

| Field | before | after |
|---|---|---|
| name exact / token F1 | 14/150 / 0.677 | 14/150 / 0.687 |
| species (same organism) | 138 (142) /150 | 139 (144) /150 |
| host (rows with a value; all rows) | 106/124; 131/150 | 106/124; 131/150 |
| related lines drafted / under the main PDB | 236 / 182 of 261 | 236 / 182 of 261 |
| related wording exact | 60/236 | 60/236 |
| related token F1 (drafted / all) | 0.675 / 0.610 | 0.677 / 0.613 |
| family, subfamily, parent vs daughter, master | 148, 139, 94, 77 | 148, 139, 94, 77 |

## Applied (in order of gain)

1. **Study part-maps** (`automation.study_part_rescue`, `attach_study_parts`, lesson 1.3b): in a published
   paper with a RESOLVED mate at or above the threshold, an UNMODELLED-TM map, or a NO_TM_PROTEIN map whose
   proteins are a subset of a mate's, is lifted to min(mate, 0.6) and placed as a related line under the mate's
   head (rule `study-part`). Counts (2023-25 studies with a listed TM-resolved member): 45 of 48 such maps
   listed; 0 of 17 when the mate is unlisted. r3 FN 4 → 0, LISTING +10, placement +8; r1 +1 listed, +1 FP;
   r2 +1 FP. Guard unchanged.
2. **Construct class** (`membrane.construct_class`): RESOLVED / UNMODELLED / NO_TM_IN_CONSTRUCT /
   NO_TM_PROTEIN per structure, from checked UniProt coverage and resolved residues; used by item 1.
3. **Uncited same-depositor batch** (`automation.batch_paper_keys`, `BATCH_DAYS = 7`): an uncited structure
   takes the paper of cited mates with the same first/last authors, a shared protein and release within 7 days
   (7,254 vs 58 pairs). r3 +2 placed (uncited G-protein maps of the MOR study).
4. **No-UniProt member joins its study** (`automation.join_unmapped`): no-evidence, no-UniProt structure in a
   one-study paper sharing a specific title word joins as related, confidence ≤0.7 (17 vs 6). r3 +1 placement.
5. **One entry per paper per parent** (`automation.merge_same_parent`): 1,396 of 1,401 papers since 2020.
   r3 +1 master, +2 related.
6. **Viral envelope cap** (`membrane.viral_envelope_only`, `VIRAL_ENVELOPE_CAP = 0.2`): every KW-0812 accession
   has KW-0261 → likelihood ≤0.2. Pool 0 of 285 listed; r1-r3 truth 0 of 68; all since 2015, 21 of 820.
   r3 FP 1 → 0; r1 −1 uncertain included.
7. **Per-chain no-UniProt rule** (`membrane.no_uniprot_segments`; nucleic-acid filter `[ACGTUNX]+`): see
   labels above. Prevents rRNA chains with modified bases counting as protein.
8. **Preprint DOI wins over the journal field** (`awaiting.citation_status`): 429 of 430 cached.
9. **Names, lines and fields** (`listing.py`, `markup.py`): r3 name F1 0.570 → 0.594 (+1 exact), own-line F1
   0.276 → 0.391 (+4 exact), species +4, host +3; guard name F1 +0.010, species +1, line F1 +0.002.
   * Systematic UniProt names rewritten to the title's short name + noun + (GENE) (`_title_short_name`;
     mpstruc rewrote 71 of 72).
   * State noun kept ('conformation' 240/19, 'form' 98/1); 'class N' kept (11/11); nucleotide adjectives
     ('GTP-bound', 'nucleotide free'; 7 vs 0) without repeating the nucleotide as a ligand.
   * Membrane-mimetic qualifier after 'in' ('in MSP2N2 lipid nanodisc'; 53 of 75).
   * Lines: sentence case (57/64), 'with'/'in' connective carried, no slash depositor codes, no 'Mix of'
     descriptions, title spelling within 2 edits (21 vs 2), all-caps words in normal case, VO4 → vanadate
     (14/2).
   * Species from the target, skipping any soluble UniProt carrier fused in (15 fixed, 0 broken of 334).
   * Markup K<sub>2P</sub>n (10 vs 2).
10. **LLM-side harness** (`blind.line_lint`, `add_markup` 'ligand and'): flags lines repeating the entry's first
    name word, 'degrees Celsius' and bare single words (64 of 4,060). No effect on automation scores.

Tests: `tests/test_round3.py` (18 tests, invented IDs) plus updated `test_listing.py` / `test_awaiting.py`;
full suite 473 passed.

## Rejected or deferred

* **Blind ID alias for mpstruc's ID typos** (a line listing the wrong PDB ID): would hard-code IDs; recorded in
  the guide as a data-quality issue.
* **Pilin TM floor exception**, **orthologue confidence cap in code**, **lower 'partial' confidence**: counts too
  small or no measured gain; orthologues kept as a guide rule (98 vs 108, keep ≤0.55).
* **batch_leads lead_rank consistency**: measured neutral on r1-r3 and the guard.
* **Bare state words get 'state'**: mpstruc keeps the bare word 55 vs 18, so not adding is already right; no
  further code.
* **Title-compound partner 'in complex with'** and **DAB title-code fallback**: supported (27/29) but not
  implemented this round; in the guide.
* **LLM name lint for words not in the title**: only the line lint was added.

## Caveats

* Item 1 adds 2 FPs on earlier rounds (9J93, 9YFW). Both are maps of papers whose TM-resolved maps mpstruc
  lists; the rule's 45/48 support is independent of the rounds. Net over r1-r3: SCREEN FN −4, FP +1 (r3 −1).
* The per-chain relabel is measured partly circularly (same rule labels and floors); the 8 r3 ORs are
  'uncertain', not 'membrane'. Judge on the test split with frozen labels.
