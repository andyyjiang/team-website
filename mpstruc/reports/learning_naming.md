# Learning names from drafts vs official mpstruc

What changed in how the automation writes an entry's **name**, learned from the differences between
its drafts and what official mpstruc listed. Official mpstruc is the truth: curators write listings in
their own document and enter them in mpstruc themselves, so a draft is right only if mpstruc wrote the
same thing.

Code: `mpstruc/naming.py` (counts, table, guard-gated refresh, pair scorer), `listing.py`
(`family_base`, `base_name`, `name_condition`). Table: `naming_rules.json`. Lessons: CURATION_LESSONS
3.9-3.14. Tests: `tests/test_naming.py` (invented entries and official copies).

## Data used (train only)

| Source | Names compared |
|---|---|
| Blind rounds r1, r2, r3 (`blind automation`, mpstruc lists the structure as parent or daughter) | 87 |
| Learning pairs, train weeks (`data/learning/pairs.jsonl` pair + miss records with an official name, re-drafted from the official copy they appeared in: `python -m mpstruc.naming score`) | 31 |
| Official entries of 2020+ papers whose PDB title shows a rule's trigger (counts for the rules; guard sample + related, blind test and held-out structures left out) | 1,380 entries with cached PDB data; per-rule n below |
| Curator edits / feedback | no name edit has reached mpstruc yet (learnset report); the 5 feedback comments are all in held-out weeks. Not used. |

Held-out (measured once, at the end): blind test split (27 names) and the learning pairs of the
held-out weeks (24 names).

## What the drafts got wrong (train), and what became a rule

Every name difference in r1-r3 and the train pairs was read. The recurring kinds, and what was done:

| Difference (draft -> official) | Train examples | Official-mpstruc count behind it | Done |
|---|---|---|---|
| Family name capitalised although the family writes it in lower case ("Gastric H<sup>+</sup>,K<sup>+</sup>-ATPase" -> "gastric ...") | 9VVO, 9XRO, 25NX, 9NX2, 9W33 | keep lower case when >= 60% of the family's names start lower case: 100 of 117 right; capitalise always: 26 of 117 | rule 3.9 (`lowercase_family`, share learned) |
| Partner calmodulin dropped when the title calls it "CaM" | 9L8W, 9VU9, 9ZRR | title names calmodulin -> name names it 15 of 15 | rule 3.10 (`calmodulin`) |
| Antibody the title names left out ("in complex with F1 nanobody", "Nb265 nanobody") | 9QTN, 9UOT, 9NNZ | title names an antibody, no helper / G protein: named 53 of 80; megabody 4 of 10 (kept out) | rule 3.11 (`antibody`, clone codes only, no megabody) |
| "in nanodiscs" for a title that says "nanodisc" | 9PXN, 12AG | title singular -> name singular 42 of 51 | rule 3.12 (`nanodisc_number`) |
| ", local refinement" / ", focused refinement" missing | 9PPQ, 9PQD, 9S3O, 9S3Z | title local/focused refinement -> in name 9 of 10; consensus 6 of 8 | rule 3.13 (`refinement`, `consensus`) |
| Ligand's role dropped ("with bound SIM1" -> "with bound agonist SIM1") | 9XN2-9XN4, 9W33, 9QO8, 9YFU, 9Y1N | title puts a role before the ligand -> name keeps it 46 of 67 | rule 3.14 (`ligand_role`; "small molecule" dropped) |
| "(OXGR1)-G<sub>q</sub> complex - G<sub>q</sub> complex" (family name with a plain "-Gq" not cut) | 9VO2, 9VMN-9VMP | bug | `base_name` cuts a plain -Gs/-Gi/-Gq/-Go like "- G<sub>q</sub>" |
| "- G<sub>o</sub> complex with bound G<sub>o</sub> heterotrimer" | 9PQD | bug | a G protein / heterotrimer the title names is never a ligand name |
| New parent named "GENE UniProt-name" instead of the title's short name ("AVPR1A Vasopressin V1a receptor" vs "Vasopressin receptor 1a (V1aR)") | 9XB1, 21DU, 9L0I, 9YGZ, 9HUG | already lesson 3.1; the remaining cases have no short name the code can find in the title | not changed |
| Trailing UniProt number after a title symbol ("Kir7.1 Inward rectifier potassium channel 13", "DiT1 Dicarboxylate transporter 1") | 9PR5, 9MCR, 9MCU, 9QSX | only 30 official cases with that shape (number dropped 8, kept 22 by a loose test): no support | not a rule |
| Missing ligand / partner / state the title gives only in a code or in the paper (0505, "full agonist", ceramide, "DMSO control") | 9PPQ, 9M42, 9VJ4, 9OL6 | ligand selection (ligands.py) and section 6 not-rules | not changed here |
| "with bound X" vs "in complex with X", "bound to", typos ("Cagrilitide", "G<sub>0</sub>") | 10KT, 9W3F, 9WS4, 9UWQ | section 6 not-rules | not changed |

## Gate (train) — before vs after

Before = origin/daily-mpstruc-check at cef7018 (with the placement learning already in), after = the
same plus this change. Both run offline on the same cache.

| Measure | Before | After |
|---|---|---|
| Blind r1 name exact / token F1 | 1/30, 0.690 | 2/30, 0.715 |
| Blind r2 name exact / token F1 | 2/26, 0.731 | 2/26, 0.736 |
| Blind r3 name exact / token F1 | 1/31, 0.594 | 2/31, 0.609 |
| Blind r1-r3 together | 4/87, 0.668 | 6/87, 0.684 |
| Learning pairs, train (31 names) exact / case-insensitive / F1 | 2 / 3 / 0.618 | 2 / 3 / 0.631 |
| **Guard** (listing_eval, 150 entries) name exact / case-insensitive / F1 | 15 / 17 / 0.688 | **18 / 19 / 0.694** |
| Guard related lines exact / F1, kind | 60 / 0.677, 98 | 60 / 0.677, 98 (unchanged) |
| Blind r1-r3, every other field (placement, lines, host ...) | | unchanged |

Guard entries whose name changed: 18. Three became exact (8EHW, 7TDT "in nanodisc"; 7Y24 lower
case). Nine changed only in case (lower case kept); the official name starts in lower case in 8 of
them (8QQM's official name starts with another word, "Nicotinic"). Of the other nine, 8 gained token
F1 (roles, nanodisc) and one lost: 8DWC 0.667 -> 0.640 ("with bound agonist BAM8-22"; mpstruc gives
no role there).

## Held-out — measured once

| Measure | Before | After |
|---|---|---|
| Blind test split, name exact / token F1 (27 names) | 2/27, 0.591 | 3/27, 0.595 |
| Learning pairs, held-out weeks (24 names) exact / case-insensitive / F1 | 5 / 5 / 0.704 | 5 / 5 / 0.707 |
| Blind test, every other field | | unchanged |

Held-out changes: 9LEV became exact ("zinc activated channel (ZAC) in nanodisc, apo state"); 8HNN
gained the role ("with bound antagonist SCH546738", F1 0.476 -> 0.545); 9IMA "atypical Class C
orphan" now has mpstruc's lower case (still not exact); one regression in case only: 9WD5
"tetrameric photosystem I" (mpstruc: "Photosystem I (PSI)-CpcL-Phycobilisome(PBS) supercomplex",
wrong before and after).

**Honest reading:** on held-out there is **no detectable change**: +1 exact name of 27 on the blind test
(9LEV) and +1 word on one of 24 held-out pairs (8HNN gains "antagonist"); 9IMA changed only in case. One
structure in each held-out set is within noise. The train and guard gains are larger (guard exact 15 -> 18
of 150), but those cases were also where the rules were found. No leakage was found (held-out structures
and their related lines are excluded from the counts, no rule names a PDB ID, and no held-out structure
has co-arriving family members visible during re-drafting).

**Low-evidence rules switched off (Dec 2026).** `consensus` switched on at 6 of 8 and `refinement` at 9 of
10 under the first threshold (8 cases). A rule now needs at least 15 cases and a 95% Wilson lower bound of
at least 50% on its rate, so both are off (lower bounds 0.41 and 0.60, n 8 and 10) until more official
cases accumulate; the weekly guard-checked refresh switches them on by itself then. Effect: guard names
unchanged (18 / 19 / 0.694), held-out unchanged (blind test 3/27, F1 0.595; held-out pairs 5/24, F1
0.707), train pairs unchanged (2 / 3 / 0.631); blind train rounds keep 6 of 87 exact, token F1 r1 0.715 ->
0.704 and r3 0.609 -> 0.596 (the in-sample refinement cases such as 9PQD, 9PPQ that the rule was read from).
The other rules have 15 to 117 cases and lower bounds of 0.55 to 0.80.

## Refreshing the table automatically

`python -m mpstruc.naming refresh --guard` runs in the weekly job (before the automation drafts), and
`python -m mpstruc.naming refresh` without the guard in the daily job (when mpstruc changed, after the
day's data is committed). Both re-count every rule on `data/mpstruc.json` with the current rolling
split, deterministically. If nothing that changes drafts would change (each rule's on/off, and the
learned share for the family case), the new counts are written. If something would, the weekly job
runs the guard with the old and the new table and keeps the new one only if the guard's name exact
match and token F1 are not worse; otherwise, and always in the daily job (two listing_eval runs do
not fit its time limit), the old choice stays and the table records the change as `pending`. If the
guard cannot run (no network, timeout), nothing switches. The steps cannot fail a job.

Current table (`naming_rules.json`, official copy of 2026-11-20, 413 guard, 672 blind-test and 63
held-out structures left out):

| Rule | n | held | 95% lower bound | on |
|---|---|---|---|---|
| lowercase_family (share 0.6) | 117 | 100 right (capitalise always: 26) | 0.78 | yes |
| refinement | 10 | 9 | 0.60 | **no** (n < 15) |
| consensus | 8 | 6 | 0.41 | **no** |
| nanodisc_number | 51 | 42 | 0.70 | yes |
| calmodulin | 15 | 15 | 0.80 | yes |
| antibody | 80 | 53 | 0.55 | yes |
| ligand_role | 67 | 46 | 0.57 | yes |

A rule is on when it held in at least 60% of at least 15 entries with a 95% Wilson lower bound of at least
50% (the family case: when the learned share beats capitalising every name). The learned share of the
family case is guard-checked like an on/off switch.

## Reproduce

```
export MPSTRUC_CACHE=/path/to/mpstruc/cache          # RCSB cache with cache/blind
python -m mpstruc.naming build                       # the table
MPSTRUC_BLIND_LABEL=x python -m mpstruc.blind automation r1   # r2, r3 (train); test once
python -m mpstruc.naming score --split train         # learning pairs (heldout: once)
python -m mpstruc.listing_eval --json                # the guard
```
