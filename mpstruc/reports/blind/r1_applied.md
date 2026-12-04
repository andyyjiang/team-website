# Blind round 1: what was applied

Changes made after the r1 analyses (inclusion, placement, naming, fields/related lines), each measured on
split r1 with `python -m mpstruc.blind automation r1` and on the official guard (`python -m mpstruc.listing_eval`,
150 entries of 2023-2024 papers). There are no earlier rounds' splits to re-check. The test split was not touched.
The general rules for curators are in `../../CURATION_LESSONS.md`.

## Automation on r1, before and after

| Metric | before (69d856e) | after |
|---|---|---|
| SCREEN P / R / F1 | 1.0 / 1.0 / 1.0 | 1.0 / 1.0 / 1.0 (no new FP) |
| uncertain included | 60/89 | 60/89 |
| LISTING included | 83/89 | 88/89 |
| subfamily | 77/89 | 84/89 |
| kind | 77/89 | 81/89 |
| master | 52/77 | 55/77 |
| placement | 60/83 | 63/88 |
| name (token F1) | 0/29 (0.669) | 0/30 (0.677) |
| host | 17/29 | 23/30 |
| resolution | 28/29 | 29/30 |
| method | 27/29 | 28/30 |
| related line under the entry | 39/58 | 41/59 |
| related line exact | 9/39 | 16/41 |
| own line exact (F1) | 9/54 (0.456) | 16/58 (0.489) |

## Guard (listing_eval), before and after

| Field | before | after |
|---|---|---|
| name token F1 | 0.676 | 0.676 |
| host (all rows; both empty = match) | 122/150 | 131/150 |
| host (rows with a value) | 107/124 | 106/124 |
| related lines drafted | 234/261 | 236/261 |
| related wording exact | 58/234 | 61/236 |
| related token F1 (drafted / all) | 0.676 / 0.606 | 0.677 / 0.612 |
| subfamily top 1, parent vs daughter, family master | 140, 94, 77 | 140, 94, 77 |

## Applied (in order of gain on r1)

1. **Same-study publication** (`awaiting.inherited_publication`, used by `automation.window_candidates` and
   `awaiting.update`): an entry citing a preprint or "To be published" counts as published when another entry
   of the study (same DOI/PubMed, or citation-title Jaccard >= 0.5 and released within 365 days) cites the
   journal paper; the suggestion records `publishedVia`. r1: +3 listed (GlyT2 lines), 0 FP.
2. **Blind cut-off = weekly cut-off**: `blind.run_automation` includes at model.json's `threshold` (0.41)
   instead of 0.5. r1: +2 listed (alpha7 nAChR-nanobody, likelihood 0.496), 0 FP. Together 83 -> 88 of 89.
3. **Host blank for expression in the source organism** (`listing._host`; human in human cells excepted).
   r1 host 17 -> 23; guard host-all-rows 122 -> 131 (one guard row with a heterologous-looking host lost).
4. **Related-line wording**: `_distinct_title` spaces glued labels ('State3A' -> 'state 3A'), keeps 'under'/'at'
   before a kept run, splits runs at the title's commas, ignores data-collection words (serial, synchrotron,
   chip, goniometer, platform) and rejects a lone letter/number; a line where only the dataset differs is the
   resolution alone (`listing._line`, never 'additional structure'); `differences` never repeats the lead's
   membrane mimetic (HEAD_KEYS = env). r1 own line exact 9 -> 15; guard exact 58 -> 61.
   Tested and rejected: also dropping the lead's partners, ligands, pH or every facet (same on r1, guard exact
   58, 58, 58 and 57 instead of 61).
5. **Ligand written with the title's code** when the title names it by its chemical ID ('OAA', not
   'oxaloacetate'). r1 +1 line exact; guard name F1 0.673 -> 0.674 against the same code without it.
6. **Photosystem + LHC antenna ranks the supercomplex subfamily first** (`automation.subgroup_scores`, InterPro
   PsaA/PsaB, PSII RC/CP43/CP47 with chlorophyll a/b-binding). r1 subfamily +2 (PSI-LHCI); guard unchanged.
7. **One study per connected set of shared proteins** (`automation.study_component` in classify step 1b): a
   related line no longer hangs under another related line. r1 master +1.
8. **Title's short name before a new protein's name** (`listing._title_symbol`): the gene as the title spells it
   (also after a species prefix: 'AtDiT1' -> 'DiT1'), else a symbol the title gives in brackets ('(Kir7.1)',
   not a mutation), else the gene as before. r1 name F1 0.669 -> 0.677; guard 0.676 unchanged.

## Rejected

* Gene symbol only when the title uses it (dropping it otherwise): r1 name F1 +0.007, but guard 0.676 -> 0.674;
  mpstruc often keeps the gene as an alias in brackets, so dropping it costs tokens. Replaced by item 8.
* Method 'serial synchrotron x-ray structure' / 'XFEL structure': only 2 of 7 serial-titled entries and about
  10 of 39 XFEL-titled entries use such a first line; the wording is free text.
* Head-choice changes (fewest ligands, most chains, earliest release, G-protein 'apo'): all below the current
  74.6% on 775 studies (placement analysis).
* Construct class / UniParc follow-up for deleted UniProt entries, LLM-decision lint and markup at merge:
  no effect on the automation's r1 score; left for the LLM-curator side (the lessons guide covers them).
