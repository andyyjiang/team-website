# What the blind curation rounds taught us

*Written for curators and site owners, not engineers. Final scoring on the held-out test split, 4 Dec 2026.
All data here is public PDB and mpstruc data. The rules we learned are in the
[curation lessons guide](../CURATION_LESSONS.md).*

## In short

* We tested two kinds of curator **blind**: they saw only what the PDB says about a new structure, never what
  mpstruc did with it. One is the weekly **automation** (Python code). The other is an **AI curator**: a language
  model working from a written brief.
* We ran three learning rounds. After each round we compared the decisions with what mpstruc did, found the
  recurring mistakes, and wrote general rules. A rule was kept only if counts over many mpstruc entries
  supported it, not just the round that exposed it.
* Then we scored a **held-out test split** once. No rule was made from it: no test structure, decision or
  error list was read during the learning rounds. One caveat: at setup (before round 1) the baseline
  automation was also run on test, and its aggregate scores and placement counts are in
  [baseline](blind/baseline.md), so those totals were visible while the rules were made.
* **AI curator, without vs with the lessons guide:** the guide helped on almost every measure. With it the AI
  curator placed structures under the right parent entry more often (52% to 61%) and wrote far better fields
  (resolution 69% to 96%, species 77% to 93%). It also stopped including every borderline structure (49 of 49
  to 28 of 49).
* **Automation, before vs after:** small gains on test (subfamily +2, placement +2, names and related-line
  wording a little better). There was one new false inclusion and three host fields got worse. The large gains
  seen in the learning rounds mostly did **not** repeat on test. That is honest evidence that some of those
  gains were specific to those weeks.
* **What is still hard for everyone:** picking which structure of a brand-new study becomes the main
  ("parent") entry, writing the entry name exactly as mpstruc would, and wording the related-structure lines.

## What was done

1. **Building a fair test.** We took the 24 PDB release weeks from 7 Jan to 17 Jun 2026. mpstruc had finished
   curating these weeks: between October and November it added only 2 more structures from them. We cut the
   weeks into four blocks of six. Three blocks became learning rounds (r1, r2, r3) and one was held out (test).
   All structures from one paper stay in the same block. Each curator got a "blinded" copy of mpstruc that
   leaves out everything from that block and everything released after it.
2. **Two tasks per round.**
   - *Screening:* go through every structure released in two weeks and decide which ones mpstruc lists.
   - *Listing:* for structures mpstruc did list, choose the family, the subfamily, the parent entry and the
     kind (new parent, daughter or related line), then write the name, species, host, resolution, method and
     related lines.
3. **Each round.** AI curators did the round in slices. The automation ran on the same structures. Both were
   scored against mpstruc. Code changes were then measured on that round and on a 150-entry "guard" sample of
   older mpstruc entries, and kept only if neither got worse. Rules went into the lessons guide.
4. **Final test.** We scored four curators once on the test split:
   - the AI curator with the lessons guide;
   - the AI curator without it;
   - the automation as it is now (commit 0788a40);
   - the automation as it was before round 1 (commit 57fded3). We re-ran this version in a temporary copy, and
     its output was byte-identical to the baseline run made at setup.

## Round by round: mistakes and what we learned

| Round | Main mistakes found | What we learned and changed |
|---|---|---|
| r1 (Feb-Mar weeks) | AI curator included too much: 18 non-membrane structures plus 10 same-study siblings. Both curators often chose the wrong parent within a new study. Related-line wording was rarely exact. The automation missed 6 listed structures: some because their paper was "not published yet" when a sibling's journal paper already was, others because they sat just below its cut-off. | A study counts as published when a sibling of the same study is. The cut-off now matches the weekly run. The host is left blank when a protein is made in its own organism. Related lines are written more like mpstruc's (only what differs from the main entry). New proteins use the title's short name. The lessons guide was started. |
| r2 (Mar-Apr weeks) | The study-head problem got worse (30 and 24 errors). The AI curator had 27 false inclusions. Mammalian transporters went to the wrong subfamily. A few listed proteins with no UniProt record were invisible to the membrane model. | Mammalian transporters go first to the "Solute Carrier (SLC)" subfamily. Unknown beta-barrels are placed by their UniProt keyword. Structures with no UniProt record but clear membrane segments are flagged for review. The automation now says how sure it is about the study head and offers alternatives. AI-curator output is checked for missing sub/superscripts and weak inclusion reasons. |
| r3 (Jan-Feb weeks) | Again mostly the study head: 34 and 32 errors, 15 of them from one connexin study. Listed "part maps" (for example a map of only the soluble part of a membrane complex) were missed. Some automation names copied UniProt's systematic names. | Part maps of a paper whose membrane-resolved structure is listed are included under that structure (45 of 48 such maps are listed in mpstruc). Uncited structures join their study by depositors and release week. One entry per paper per parent. Viral envelope proteins on their own are not included (21 of 820). Many naming and wording fixes. |

Details: [r1](blind/r1.md) / [r1 applied](blind/r1_applied.md), [r2](blind/r2.md) /
[r2 applied](blind/r2_applied.md), [r3](blind/r3.md) / [r3 applied](blind/r3_applied.md), and
[baseline](blind/baseline.md).

### The automation on the learning rounds (where it was tuned) and on test

These numbers show how much of the learning carried over. The learning splits were used to choose the rules,
so their gains are optimistic. Test is the honest check.

| Split | Version | Listed structures included | Subfamily | Kind | Parent PDB | Whole placement | Names exact (similarity) | Host | Related line exact |
|---|---|---|---|---|---|---|---|---|---|
| r1 | before | 83/89 | 77/89 | 77/89 | 52/77 | 60/83 | 0/29 (0.67) | 17/29 | 9/54 |
| r1 | after | 89/89 | 85/89 | 82/89 | 55/77 | 63/89 | 1/30 (0.69) | 23/30 | 16/59 |
| r2 | before | 92/101 | 83/101 | 79/101 | 55/92 | 51/92 | 1/26 (0.71) | 15/26 | 1/65 |
| r2 | after | 92/101 | 92/101 | 79/101 | 55/92 | 60/92 | 2/26 (0.73) | 16/26 | 2/65 |
| r3 | before | 85/101 | 76/101 | 69/101 | 38/86 | 38/85 | 0/28 (0.56) | 21/28 | 4/57 |
| r3 | after | 98/101 | 89/101 | 81/101 | 45/86 | 46/98 | 1/31 (0.59) | 24/31 | 7/67 |
| **test** | before | 76/78 | 72/78 | 63/78 | 46/71 | 46/76 | 1/27 (0.59) | 22/27 | 4/49 |
| **test** | after | 76/78 | 74/78 | 63/78 | 46/71 | 48/76 | 2/27 (0.59) | 19/27 | 5/49 |

## The test split (held out, scored once)

Test split: release weeks 1 Apr to 6 May 2026, 672 structures. Screening: 611 structures from the weeks of 15
and 29 Apr. Of these, mpstruc lists 18 and 544 are not membrane proteins. The other 49 are "uncertain": not
listed, but a membrane database or the membrane model calls them membrane proteins. Listing: 78 structures
that mpstruc listed.

| Measure | Automation before (57fded3) | Automation after (0788a40) | AI curator, no lessons | AI curator, with lessons |
|---|---|---|---|---|
| **Screening:** listed structures found | 16 of 18 | 16 of 18 | 16 of 18 | 16 of 18 |
| non-membrane structures wrongly included | 0 | 1 | 5 | 4 |
| precision / F1 | 1.00 / 0.941 | 0.94 / 0.914 | 0.76 / 0.821 | 0.80 / 0.842 |
| borderline ("uncertain") structures included | 28 of 49 | 28 of 49 | 49 of 49 | 28 of 49 |
| precision if every included borderline one counts as wrong | 0.364 | 0.356 | 0.229 | 0.333 |
| **Listing:** listed structures included | 76 of 78 | 76 of 78 | 75 of 78 | 76 of 78 |
| right family | 97% | 97% | 96% | 97% |
| right subfamily | 92% (72) | 95% (74) | 96% (75) | 97% (76) |
| right kind (parent / daughter / related) | 81% | 81% | 76% | 81% |
| right parent PDB | 65% (46/71) | 65% (46/71) | 52% (37/71) | 61% (43/71) |
| whole placement right | 61% | 63% | 57% | 63% |
| entry name exact (word overlap 0-1) | 1 of 27 (0.59) | 2 of 27 (0.59) | 2 of 26 (0.55) | 3 of 27 (0.59) |
| species | 93% | 96% | 77% | 93% |
| host | 81% | 70% | 54% | 67% |
| resolution | 100% | 100% | 69% | 96% |
| method line | 96% | 96% | 77% | 93% |
| related line under the right entry | 64% | 64% | 53% | 58% |
| related line wording exact (word overlap) | 4 of 29 (0.51) | 5 of 29 (0.58) | 4 of 24 (0.67) | 7 of 26 (0.69) |
| total error items | 76 | 76 | 81 | 76 |

How to read this:

* **Lessons help the AI curator.** The biggest change is discipline. Without the guide the AI curator
  included every borderline structure, wrote the resolution wrongly in a third of new entries, and placed
  structures under the wrong parent more often. With the guide it matches or beats the automation on
  subfamily, names and wording. It still trails slightly on choosing the parent PDB.
* **The automation's test gains are small.** It gained 2 subfamilies (a mammalian transporter study), 2
  placements, 1 name, 1 species and better line wording. It lost one screening decision and three hosts (see
  below). Parent choice and kind did not change.
* **Screening is a draw on recall.** Every curator found 16 of the 18 listed structures. All four missed the
  same two: phycobilisome maps that mpstruc lists under Photosystems.
* **One false inclusion is shared.** Three of the four curators included a ComEC DNA-uptake membrane protein
  (9VC6) that mpstruc has not listed. The automation included it through the new rule for proteins without a
  UniProt record. Under that same rule the learning splits would have called it "uncertain", but the test
  labels were frozen before the rule existed. If it were relabelled "uncertain", the current automation's
  screening would read precision 1.00, F1 0.941, the same as before. The AI curators would read 0.84 / 0.865
  with lessons and 0.80 / 0.842 without. The scores in the table use the frozen labels.

## Mistakes still being made

1. **Choosing the head of a new study.** This is still the biggest single source of placement errors. When a
   paper brings several new structures of a protein mpstruc does not yet have, one becomes the parent and the
   rest become related lines. On test, mpstruc's head was another new structure in 20 of 23 automation parent
   errors, 23 of 26 for the AI curator with lessons and 25 of 31 without. No rule we tried predicts mpstruc's
   choice better than "lowest PDB ID", which is right about 75% of the time over 760 studies. Lessons 2.1-2.2
   ask curators to say how unsure they are.
2. **Entry names are almost never exact** (2-3 of 27 for everyone). Names are close (about 60% word overlap)
   but differ in wording: which alias goes in brackets, whether a species prefix is used, and so on.
3. **Related-line wording** is exact for only 5-7 of 49 lines. mpstruc's wording depends on what makes each
   structure different (ligand, state, mutant, pH, nanodisc), which takes judgement.
4. **Kind:** about 1 in 5 structures is a related line where mpstruc made a daughter, or the other way round.
5. **Host for natively purified proteins.** The rule from round 1 leaves the host blank when the protein comes
   from its own organism. Over mpstruc this is right 1,221 times against 13 for non-human proteins. On test,
   mpstruc wrote "Bos taurus" as the host for three bovine heart respiratory complexes, so the automation lost
   those three.
6. **AI curators still over-include a little:** 4-5 non-membrane structures on test. These were a DNA-uptake
   protein and an insecticidal toxin complex in its translocation state.

## Decisions for a curator

These need a person who knows mpstruc's intent. The code cannot settle them from counts.

1. **ComEC (9VC6).** It is a polytopic membrane protein that mpstruc has not listed, although its release
   week is otherwise fully curated. Is this a deliberate exclusion or an entry still to add? Three of four
   blind curators included it.
2. **Insecticidal toxin in its membrane-translocation state** (Vip1-Vip2, 9VEG / 9VEJ / 9VEK). Both AI
   curators included it and mpstruc did not. Should toxin translocation complexes be listed?
3. **Phycobilisome maps (9W4J, 9W7K).** mpstruc lists them as related lines under Photosystems, but no
   curator, human-briefed or automatic, found them from PDB data. If this is policy, phycobilisome structures
   that have a membrane linker should be added to the guide.
4. **Host for native-source proteins.** mpstruc usually leaves it blank, but the three bovine complexes above
   have "Bos taurus". Should one form be standard?
5. **TamA (4C00) under Outer Membrane Autotransporters.** Refreshing the curator rules today found that its
   barrel has 16 strands. The curators' rule for that subfamily says 12, and 16 fits the Omp85-TpsB
   subfamily. See [rule_conflicts.md](rule_conflicts.md).
6. **No-UniProt flag in the weekly run.** Structures with no UniProt record but clear membrane segments are
   now shown for review (likelihood 0.5). On test this caught nothing new and caused the one false inclusion
   (ComEC above). Keep it as a review flag, or raise its bar?
7. **Study heads.** If mpstruc has an unwritten rule for which new structure heads a study (for example the
   structure discussed first in the paper), telling us would fix the largest remaining error.

## Caveats

* **The automation's plain screening precision is close to 1 by design.** Its borderline inclusions are
  labelled "uncertain" and not scored. Use the "borderline counts as wrong" row to compare it with the AI
  curators.
* **The learned tables were not blinded.** ligand_usage.json, style_lexicon.json, template_rules.json,
  model.json and membrane_model.json were fitted on mpstruc data that may include the official entries of
  these weeks. The before and after automation share them, so the comparison between the two is fair, but
  absolute name and line scores may be a little optimistic.
* **Some learning-round labels changed.** r1-r3 truth was relabelled during learning for structures with no
  UniProt record. Test was not relabelled.
* **The AI curators with and without lessons are separate runs of a language model.** Run-to-run variation is
  not measured. Differences of one or two structures are within noise.

## The live drafts after this work

We re-drafted the weekly candidates (data/candidates.json, 1,063 structures) with the improved code, in this
order: `relist`, `apply-rules`, `siblings`, `web links`.

* **Already applied now:** the improved names, related lines, species, host and markup. relist changed 189
  names, 64 descriptions and 117 related lines. The refresh changed the placement of 1
  candidate and found the TamA conflict above. siblings added no structures, and the EMDB links were already
  up to date.
* **Only at the next weekly run** (`python -m mpstruc.automation run`, which re-scores and re-places):
  everything about *which* structures are suggested and *where* they go. That covers:
  - inclusion rules: same-study publication, the no-UniProt flag, study part maps, the viral envelope cap,
    preprint DOIs, and joining uncited structures to their study;
  - placement rules: the SLC subfamily tie-break, the beta-barrel keyword fallback, photosystem supercomplexes,
    one study per set of shared proteins, one entry per paper per parent, and the study-head confidence with
    its alternative heads.

  relist re-drafts text only. It does not re-score or re-place.

## Reproduce

From `mpstruc/` (see the README):

```bash
python3 -m mpstruc.blind merge test llm            # and: merge test nolessons
python3 -m mpstruc.blind score test cache/blind/test/llm.json --label llm
python3 -m mpstruc.blind automation test           # current code, label auto-<sha>
# the setup commit, in a temporary worktree with mpstruc/cache linked to the shared cache:
git worktree add --detach cache/blind/wt-57fded3 57fded3
ln -s "$(readlink -f cache)" cache/blind/wt-57fded3/mpstruc/cache
(cd cache/blind/wt-57fded3/mpstruc && PYTHONHASHSEED=0 python3 -m mpstruc.blind automation test)
git worktree remove --force cache/blind/wt-57fded3
```

Outputs (local, not committed) are in `cache/blind/test/`: `score-*.json`, `errors-*.json` and `lint-*.json`.
