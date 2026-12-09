# mpstruc curation tool

A database browser and automation pipeline for
[mpstruc](https://blanco.biomol.uci.edu/mpstruc/), *Membrane Proteins of Known 3D Structure*
(created at UC Irvine by Stephen White and Craig Snider, and now jointly managed by members
of the USC Bridge Institute). This is the curation team's tool.

## Status

| Deliverable | State |
|---|---|
| 1. XML parser, validation against the reference xlsx, integrity report | **done, awaiting review** |
| 2. Database tab (`../mpstruc.html`) | done |
| 3. Placement analysis, automation pipeline, evaluation harness | done (`reports/placement_analysis.md`, `reports/backtest.md`) |
| 4. Automation tab (`../mpstruc.html#/automation`) and weekly job | done, in review |
| 5. Final README | this file grows with each deliverable |

## Quick start

```bash
pip install openpyxl pytest
python3 -m pytest -q              # 46 tests, offline
python3 -m mpstruc.report         # writes reports/ (uses RCSB; add --offline to skip)
python3 -m mpstruc.web            # writes ../data/mpstruc.json for the website (uses RCSB + PubMed)
python3 -m mpstruc.placement      # how curators place structures -> reports/placement_analysis.md
python3 -m mpstruc.automation backtest   # fit + test the automation -> model.json, reports/backtest.md
python3 -m mpstruc.automation run        # this week's suggestions -> ../data/candidates.json
python3 -m mpstruc.status changed         # did official mpstruc change since ../data/mpstruc.json? (exit 0 yes, 10 no, else error)
python3 -m mpstruc.status refresh         # which suggestions / approved / pushed structures mpstruc lists now
python3 -m mpstruc.learnlog record        # drafts vs official for HEAD:data/mpstruc.json -> data/mpstruc.json
python3 -m mpstruc.learnlog backfill      # the same for every snapshot in git history (idempotent)
python3 -m mpstruc.learnlog summary       # agreement per field -> reports/learning.md
python3 -m mpstruc.automation apply-rules  # curator_rules.json on the current candidates, no weekly run
python3 -m mpstruc.template parse          # curators' checklist (cache/template/*.docx, private) -> rows + split
python3 -m mpstruc.template_style          # what the supervisor corrects -> reports/template_style.md
python3 -m mpstruc.template_eval --split all --write   # drafts vs approved entries -> reports/template_baseline.md
python3 -m mpstruc.template_rules build    # conventions learned from approved + official entries -> template_rules.json
python3 -m mpstruc.placement_rules build   # partial-protein placement defaults from official entries -> placement_rules.json
python3 -m mpstruc.placement_rules refresh # the same, applied only if the listing_eval guard's placement is not worse (weekly job)
python3 -m mpstruc.naming build            # naming conventions counted on official entries -> naming_rules.json
python3 -m mpstruc.naming refresh [--guard]  # the same; a rule (or the case share) switches only if the guard's names are not worse
                                             # (weekly, --guard); daily without the guard: switches stay pending
python3 -m mpstruc.naming score            # re-draft the learning pairs (train split) and compare names with mpstruc
python3 -m mpstruc.issues refresh          # recheck every structure's data issues (daily); a fixed one disappears
python3 -m mpstruc.issues init             # start ../data/issues_resolved.json (first-seen dates from git history)
python3 -m mpstruc.field_rules build       # bibliography (PubMed vs PDB) and host-kind conventions -> field_rules.json
python3 -m mpstruc.field_rules refresh     # the same; a decision changes only if the guard is not worse (daily; weekly with --listing-guard)
python3 -m mpstruc.field_rules score --split train|heldout|guard   # draft bibliographies vs official ones
python3 -m mpstruc.listing_eval            # drafts vs official mpstruc entries (guard for listing changes)
python3 -m mpstruc.fusion_names            # how official names treat fused partners -> reports/fusion_names.md
python3 -m mpstruc.blind prepare           # blind splits r1/r2/r3/test -> cache/blind/ (dossiers, truth, blinded KB)
python3 -m mpstruc.blind kb r1 "ABC transporter"   # search mpstruc as a blind curator of r1 may see it
python3 -m mpstruc.blind score r1 decisions.json   # compare decisions with what mpstruc did
python3 -m mpstruc.blind automation r1     # the weekly automation, blind, scored the same way (label: MPSTRUC_BLIND_LABEL or auto-<sha>)
python3 -m mpstruc.blind merge r1 llm      # merge curator slices (adds mpstruc markup; lint-llm.json lists inclusions to justify)
python3 -m mpstruc.blind relabel r1        # no-UniProt structures with 3+ predicted TM segments -> 'uncertain' (never 'test')
python3 -m mpstruc.blind score r1 cache/blind/r1/llm.json --label llm   # score merged curator decisions under a label
python3 -m mpstruc.blind report            # reports/blind/baseline.md from the auto-<sha> scores
python3 -m mpstruc.blind merge test llm && python3 -m mpstruc.blind score test cache/blind/test/llm.json --label llm  # held-out test: score once
```

Blind curation (summary for non-engineers, test-split results and open curator decisions):
[reports/blind_learning.md](reports/blind_learning.md). To score an older automation commit, check it out in a
temporary `git worktree` under `cache/blind/`, link its `mpstruc/cache` to the shared cache, and run
`python3 -m mpstruc.blind automation <split>` there (output label `auto-<sha>`; see the report's Reproduce section).

The curators' checklist (a Word file) is private: it lives only in the gitignored `cache/template/`, with
everything parsed from it. Committed reports built from it hold aggregate numbers only.

Set `MPSTRUC_XML=/path/to/newer.xml` to use a newer mpstruc export than the saved snapshot.

The database page is `mpstruc.html` at the site root. It loads `data/mpstruc.json`; regenerate
that file with `python3 -m mpstruc.web` whenever the XML snapshot changes. Preview it with
`python3 -m http.server` in the site root and open http://localhost:8000/mpstruc.html.

## Layout

| Path | What it is |
|---|---|
| `fixtures/mpstruc_2026-10-02.xml` | The 2 Oct 2026 mpstruc XML snapshot (SHA-256 `4174f67b…`) |
| `fixtures/mpstruc_XML.xlsx` | Reference flattening of the same snapshot |
| `mpstruc/xmlparse.py` | Lossless line-based reader/writer (the export is not well-formed XML) |
| `mpstruc/model.py` | Typed model (groups → subgroups → parents → daughters → related), record keys, exact XML writer |
| `mpstruc/text.py` | Raw markup → display text, entity repair, inline PDB citations |
| `mpstruc/resolution.py` | Resolution grammar |
| `mpstruc/flatten.py` | 4-sheet xlsx layout (Structures, References, Subfamilies) |
| `mpstruc/validate.py` | Cell-by-cell comparison with the reference xlsx |
| `mpstruc/integrity.py` | Data-integrity checks (offline and RCSB-backed) |
| `mpstruc/rcsb.py` | Cached RCSB client (holdings, entry summaries) |
| `mpstruc/report.py` | Writes `reports/validation.md`, `integrity.md`, and the JSON versions |
| `mpstruc/web.py` | Exports `../data/mpstruc.json` for the website (sanitised HTML, PDB details, data-issue flags) |
| `mpstruc/issues.py` | Daily data-issue recheck: rewrites only the flags in `../data/mpstruc.json`, records fixed issues in `../data/issues_resolved.json` |
| `mpstruc/pubmed.py` | Cached PubMed client used by the citation checks |
| `mpstruc/placement.py` | Measures how curators split parent / daughter / related (UniProt, organism, paper) |
| `mpstruc/automation.py` | Finds new PDB releases, scores how likely mpstruc lists them, proposes placements; backtest |
| `curator_rules.json` | The curators' own placement rules, one item per subfamily (see "Curators' rules" below) |
| `mpstruc/rules.py` | Loads and checks `curator_rules.json`; matches each rule to a subfamily by name |
| `mpstruc/barrel.py` | Counts the strands of a membrane beta-barrel from a structure's C-alpha coordinates |
| `mpstruc/template.py` | Reads the curators' checklist: red = supervisor's correction, gray/struck = removed; frozen train/held-out split |
| `mpstruc/template_style.py` | Categorises the supervisor's corrections (`reports/template_style.md`) |
| `mpstruc/template_eval.py` | Drafts each reviewed row with the weekly job's code (own structures removed) and scores it |
| `mpstruc/template_rules.py` | Learned writing conventions (host, species, study lead) used by the drafts; `reports/template_step2.md` |
| `template_rules.json` | Those conventions as aggregate counts (official entries since 2020 except the guard sample, checklist TRAIN rows) |
| `mpstruc/listing_eval.py` | Drafts a fixed sample of official entries (2023-2024 papers) the same way and scores them |
| `guard_sample.json` | That sample, frozen (public PDB IDs only), so every checkout scores the same entries |
| `model.json` | Fitted likelihood model, default cut-off and per-rule confidence (from `backtest`) |
| `mpstruc/blind.py` | Blind curation harness: frozen week splits, PDB-only dossiers, blinded mpstruc search (`kb`), scoring of decisions against mpstruc, the automation run blind (`reports/blind/baseline.md`) |
| `mpstruc/fusion_names.py` | How official names treat fused partners (BRIL, T4L, designed fiducials): `reports/fusion_names.md` |
| `reports/blind_learning.md` | What the blind rounds found: round-by-round mistakes, test-split scores, open curator decisions |
| `CURATION_LESSONS.md` | General curation rules learned in the blind rounds (inclusion, placement, naming, fields, related lines), with counts and public examples |
| `../.github/workflows/mpstruc-weekly.yml` | Wednesday job: refresh `../data/candidates.json` and `../data/mpstruc.json` |
| `../.github/workflows/mpstruc-daily.yml` | Daily check: when official mpstruc changed, rebuild `../data/mpstruc.json`, refresh what it lists, append learning records (see "Daily check and learning log") |
| `mpstruc/status.py` | Whether mpstruc changed (`changed`), and which suggestions / approved / pushed structures it lists now (`refresh`) |
| `mpstruc/learnlog.py` | Append-only log of the automation's drafts vs the official listings (`../data/learning/`), its summary `reports/learning.md` |
| `mpstruc/learnset.py` | The learning dataset around that log: curator edits, feedback, blind rounds, train / held-out split, `reports/learning_dataset.md` |
| `mpstruc/placement_rules.py` | Placement defaults learned from official mpstruc (a subcomplex or protein-plus-partner of a listed entry is a daughter); refreshed weekly, guard-checked; `reports/learning_placement.md` |
| `placement_rules.json` | Those defaults as aggregate counts (official 2020+ entries except the guard sample and the learning dataset's held-out structures) |
| `mpstruc/naming.py` | Naming conventions learned from official mpstruc (family case, calmodulin, named antibodies, nanodisc number, local refinement, ligand roles); refreshed daily and weekly, guard-checked; `reports/learning_naming.md` |
| `naming_rules.json` | Those conventions as aggregate counts and on/off choices (official 2020+ entries except the guard sample, blind test and held-out structures) |
| `mpstruc/field_rules.py` | Bibliography written as official mpstruc writes it (PubMed's journal, issue, pages, authors, title; PubMed looked up by PMID or DOI) and expression hosts that name no species (vectors, "Mammalia"); refreshed daily and weekly, guard-checked; `reports/learning_fields.md` |
| `field_rules.json` | Those conventions as aggregate counts and decisions (official papers except the guard sample, blind test and held-out structures and papers) |

## Daily check and learning log

Curators write listings in their own document and enter them in official mpstruc themselves; the
automation's drafts (`../data/candidates.json`) and the curators' saved decisions and edits
(`../data/curation.json`) are not what gets uploaded. The official export is the ground truth, so it
is checked every day (`../.github/workflows/mpstruc-daily.yml`, 11:23 UTC, also by hand):

1. Download the export (about a second). If that fails the check stops: it never rebuilds from the
   older saved snapshot.
2. `python -m mpstruc.status changed`: compares the export's content digest (SHA-256 with the
   download time blanked, `model.content_digest`) with `meta.contentSha256` in `../data/mpstruc.json`.
   Unchanged, or older than the saved snapshot (exit 10): nothing else runs and nothing is committed.
   Any other exit code (a crash) fails the run, so a broken check is never read as "unchanged".
3. Changed: `python -m mpstruc.web` (the database page, about a minute), `python -m mpstruc.anchors`,
   then `python -m mpstruc.status refresh`. That uses the weekly run's own "where is it in mpstruc"
   logic (`automation.in_mpstruc`, on a KB built from the export alone): it adds every suggestion
   mpstruc now has to `inMpstruc` in `../data/candidates.json` and writes `../data/mpstruc_status.json`
   (counts of suggestions / in Editing / approved / pushed / submitted structures in mpstruc and
   not, and for each one in mpstruc where it is and since which snapshot). The site's
   *In mpstruc* / *Not in mpstruc yet* views follow the rebuilt `../data/mpstruc.json` by themselves.
4. `python -m mpstruc.learnlog record` and `summary`, `python -m mpstruc.learnset build`, then
   `python -m mpstruc.autoreject push --daily`, which commits only those data files (never
   `../data/curation.json`) with the weekly job's rebase-and-retry helper.
   Every day, changed or not, `python -m mpstruc.issues refresh` rechecks the data issues of every
   structure first (see "Daily data-issue recheck" below); on an unchanged day its result is committed
   alone with `push --daily --issues-only`, and only when the issues changed.
5. Only after that commit: `python -m mpstruc.naming refresh` (no guard: a rule that would switch is
   marked pending for the weekly run) and `python -m mpstruc.field_rules refresh`, committed apart with
   `push --daily --rules-only`. A slow or failed refresh cannot hold back the day's mpstruc data.

`python -m mpstruc.web` never overwrites `../data/mpstruc.json` with an export whose lastEdit is older
than the saved one (a weekly run whose download failed falls back to the saved fixture); the weekly
job also skips the rebuild, anchors and learning dataset steps without a fresh download. Both
workflows check out the branch tip when they start, so a run queued behind the other one sees its
data commit.

The PDB search and drafting (about 20 minutes) stay weekly. The weekly job also runs steps 3 and 4
after its own rebuild (only with a fresh download). Both workflows share the `mpstruc-data`
concurrency group, so they never run at the same time.

### Daily data-issue recheck

The "N issues for curators" notes on the site come from `mpstruc/integrity.py` (checks on the export,
plus RCSB holdings / GraphQL and PubMed). `python -m mpstruc.issues refresh` reruns them every day on
the day's export with fresh PDB and PubMed facts (the Actions cache starts empty; about 80 s) and
rewrites each entry's `flags` and `meta.flagCounts` in `../data/mpstruc.json`, so an issue that was
fixed (mpstruc corrected a resolution, the PDB updated a citation) disappears the next day, even when
mpstruc itself did not change. When the PDB check worked it also refreshes the PDB facts shown beside
the issues (each entry's `x` and `relPdb`, EMDB maps kept), so a cleared issue never sits next to the
old PDB value. It refuses a `../data/mpstruc.json` built from another export. A lookup that fails
(network error, an RCSB or PubMed error reply, even a partial one, after retries; or more than half of
a check's issues gone at once) never clears issues: that check's previous issues are kept, and the
commit message says so. "Previous" includes the open issues in `../data/issues_resolved.json`, so on a
day mpstruc changed, a lookup that silently returned nothing during the rebuild is still caught. A drop
seen on 3 different days in a row is accepted as real (the run's step summary says so beforehand);
`--accept-drop` accepts it at once.

`../data/issues_resolved.json` records the open issues (with the day each was first seen) and the
issues fixed in the last 90 days: when, and whether mpstruc's entry changed (`by: "mpstruc"`), only
the PDB / PubMed record (`"pdb"`), or the entry left mpstruc (`"removed"`). The site shows a
"Fixed in mpstruc on <date>" note on the entry for 7 days and a "Recently fixed" list on the
data-issues page (`#/search/*issues`). Both files are written only when something changed.

**Learning log** (`../data/learning/pairs.jsonl`, one JSON object per line, sorted keys; append-only,
deduplicated by type + PDB + snapshot). For each change between the committed and the new snapshot:

| type | What it holds |
|---|---|
| `pair` | A structure newly in mpstruc that the automation suggested: its last draft before the snapshot (placement, subfamily, owner, rule, confidence, membrane score, top alternatives, listing fields, the candidates.json version and how many versions suggested it), the curators' decision and `mpEdited` edits if any, the official listing, and `match` / `curatorMatch` field by field |
| `miss` | Newly in mpstruc, never suggested (in no candidates.json version read, not in curation.json): the official listing |
| `change` | An existing listing mpstruc edited or moved (`before` / `after`, changed fields only) |
| `removed` | A structure mpstruc no longer lists |

The official listing is kept as text (entities decoded, line breaks as `\n`, links dropped, `<sub>`,
`<sup>`, `<i>` kept); a code mpstruc only names in a description is `kind: "description"`
(`relatedLine: true` when written as a related line). Drafts come from git (`fetch-depth: 0` in the
workflows): the newest `data/candidates.json` committed before the snapshot, else the draft saved
with a curator decision. `../data/learning/snapshots.jsonl` has one line per comparison.
`learnlog backfill` filled the log from the snapshots in git history (Oct 2 to Nov 20, 2026);
`reports/learning.md` is the per-field summary.

**Learning dataset** (`python -m mpstruc.learnset build`, run by both workflows after the log; also
by hand with `--blind-dir` pointing at a `cache/blind` from the blind rounds). From git history and
saved data it rebuilds, around `pairs.jsonl`:

| File | What one line is |
|---|---|
| `../data/learning/curator_edits.jsonl` | A structure a curator decided by hand in any `curation.json` version (last state): draft -> curator per field (placement, subfamily, owner, membrane, and `mp` -> `mpEdited` text fields), status history, and which of the two agrees with the official listing once mpstruc has it |
| `../data/learning/feedback.jsonl` | A curator comment (`feedback.json`, every version), sorted into the listing fields it is about, with the draft it was about and the official listing once mpstruc has it |
| `../data/learning/blind.jsonl` | A structure of a blind round (Jan-Jun 2026 releases): mpstruc's truth and the automation's blind decisions at the baseline (8f82d60 = 57fded3) and after round 3 (0788a40). Kept as committed when the cache is missing (as in Actions) |
| `../data/learning/split.json` | The train / held-out split and its counts |

The split is by time: each record's week is the ISO week of the snapshot it was found in (or of the
decision / comment); whole weeks, newest first, are held out until they hold at least 25% of the
arrivals, and everything on or after that cut-off is held out. It rolls forward as weeks are added.
The blind rounds keep their frozen split (r1-r3 train, test held out). `reports/learning_dataset.md`
has the counts per field and per week, the misses, the rejected structures mpstruc later listed and
the accepted ones it does not list yet. `curation.json` and `feedback.json` are only read.

## Design decisions

- **Why not a standard XML parser.** The export contains HTML entities that XML doesn't
  define (`&Aring;`, `&nbsp;`), misspelled entities (`&Ariing;`, `&alfa;`), unescaped `&`, and
  broken tags (`<ahref='…'>`, an unclosed `<a>`, `<super>`). Strict parsers reject the file, and
  "recover" modes silently lose text. The file is strictly one element per line, so we parse
  that grammar and keep every field's raw content byte-for-byte. Writing the model back
  reproduces the file exactly, and a test enforces this.
- **Schema.** The element order for every record type is enforced in `model.py`. Any
  deviation raises `MpstrucParseError`. This replaces an XSD, which could not validate a file
  that isn't well-formed XML.
- **Record keys.** Keys look like `G03-S136-P0002-D001-R003`: group, then subgroup *within its
  group*, then parent, daughter, and related entry. They match the reference xlsx. Subgroups are
  always identified by key, because two subgroups are both named *Hydrolases*.
- **Raw vs display.** Stored fields are never modified. Display text comes from `to_text`:
  `<br />` becomes a newline, other tags are dropped, entities are decoded, and the known
  misspellings are repaired.
- **Resolution.** `1.8 Å (P63 crystal form)` parses to 1.8. `3.4/3.7 Å` parses to 3.4
  (kind *multiple*). NMR and electron-crystallography text becomes null with a method hint. `-`
  and `HEK293 cells` are *unparseable* and reported. Missing resolution is null, never 0.

## Reports

- `reports/validation.md`: round trip, totals, and the xlsx diff. Every difference is
  classified, and the test suite requires zero unexplained differences.
- `reports/integrity.md`: findings for curators, grouped by check. Nothing is auto-corrected.

## Curators' rules

Curators can state how a subfamily is recognised, and the automation follows it. The rules are
in `curator_rules.json`; add one by adding an item and running
`python3 -m mpstruc.automation apply-rules` (the weekly job reads the file too):

```json
{"subgroup": "Omp85-TpsB Outer Membrane Transporter Superfamily", "subgroupKey": "G02-S007",
 "note": "Typically 16-stranded beta-barrel.", "barrelStrands": 16, "tolerance": 1,
 "addedBy": "curator", "addedOn": "2026-11-13"}
```

- `subgroup` is the subfamily's name exactly as in mpstruc (rules are matched by name; the key
  is kept for reference). `note` is the curator's sentence, shown on the subfamily's page.
- `barrelStrands` (optional) is the typical number of strands of the membrane barrel, and
  `tolerance` how far a counted number may be from it. Other criteria can be added as new fields.
- **Counting.** `mpstruc/barrel.py` counts the strands from the C-alpha coordinates of the
  outer-membrane protein's chains (PDB ModelServer, cached): strands that are hydrogen-bonded side
  by side in a ring, in chain order. POTRA, plug and passenger domains are other sheets and are
  not counted; barrels made by several chains (trimeric autotransporters, MspA) are counted over the
  assembly. The count of a barrel whose seam is open (BamA or Sam50 with a substrate) is a lower
  bound and is shown as "at least N"; when two rings fit the same strands it is shown as a range
  ("8 to 10"). `python3 -m mpstruc.barrel validate` compares it with known structures
  (`reports/barrel_validation.md`: 56 of 57 exactly right, 14 of 16 open barrels).
- **Membrane barrels only.** UniProt's keywords describe the full-length protein, so a ring of
  strands is read as a membrane barrel only if it lies in the membrane part UniProt names
  (transmembrane strands, a barrel domain, the membrane anchor or translocator domain); a ring
  made by several chains that cannot be checked this way needs 12 or more strands. The head and
  stalk fragments of trimeric autotransporters, which close rings of 6 to 17 strands, are in the
  guard set of `reports/barrel_validation.md`, and the tests fail if one is read as a barrel.
- **Placement.** If the count contradicts the suggested subfamily's rule and fits another ruled
  subfamily, the suggestion moves there (TamA, 16 strands: Omp85-TpsB, not Autotransporters). The
  barrel that is checked is the best one known for the paper: a closed barrel in the structure,
  else in another structure of the same paper, else UniProt's membrane strands if all are
  resolved; and a structure that would join an official entry which itself contradicts the rule
  (TamA 4C00) moves with it. An open barrel decides only what its lower bound decides: 13 strands
  seen in an open barrel are not "a 12-strand autotransporter". A barrel made by several chains
  moves nothing. A new protein that only its protein families put in a ruled subfamily, counted
  without a barrel and with a membrane score under 50%, goes to review; a structure whose
  coordinates could not be fetched is left as it is ("rule not checked"), never treated as
  having no barrel. Each candidate records `barrelStrands` and `ruleCheck`.
- **Membrane score.** A barrel of 8 or more strands counted in an outer-membrane protein counts as
  a resolved barrel when UniProt names no barrel domain (BamA in BAM complexes). The model is not
  retrained; `python3 -m mpstruc.membrane barrels` measures the effect (`reports/barrel_membrane.md`).
- **Official entries.** `reports/rule_conflicts.md` and `../data/curator_rules.json` list the
  official mpstruc entries whose barrel contradicts a rule. This is information for the curators;
  the automation never changes official mpstruc.

## How the automation decides

Rules come from `reports/placement_analysis.md`. They were tested by replaying July to December 2025
week by week, with each structure as it looked in its release week (no paper linked yet if the PDB
linked it later, no PDB annotations added later), against what curators did (`reports/backtest.md`):

| A new structure that… | is suggested as | fully right* |
|---|---|---|
| comes from the same paper as an mpstruc entry, same protein | related entry of that entry | 67% |
| comes from the same paper as other new structures, same protein | related to the lowest PDB ID among them | 66% |
| is the same protein(s) as an mpstruc entry, new paper | daughter of the parent holding most of that protein | 69% |
| shares only some proteins (complex or fusion differs) | curator decides (no default) | — |
| is a protein mpstruc does not have | new parent in the best-matching subfamily | 46% |

\* type, subfamily and parent/owner all match the curators' choice. Overall, at the default cut-off,
the automation finds 92% of what mpstruc adds, shows about 50 structures a week (about 1 in 3 of
them are added), picks the right subfamily first 93% of the time, and gets the whole placement right
64% of the time (type alone: 81%).

- **Membrane proteins in a structure** are the UniProt accessions with a transmembrane keyword, not
  the PDB's OPM/PDBTM/MemProtMD tags, which new releases no longer receive.
- **"Same paper"** uses the PDB's citation, or, until a paper is linked (about half of new releases
  in their first weeks), the first and last depositing author.
- **Families** come from UniProt's InterPro entries, which exist on release day.
- **The likelihood that mpstruc lists a structure** comes from a small logistic model over these
  signals, the experimental method and words in the PDB title. Its cut-off is chosen by
  cross-validation grouped by paper. RCSB's own copy of the mpstruc classification is never used.
- **Limitations:**
  - Curation lag is not modelled; shifting the cut-off date by 30–90 days moved the results by
    1 point or less.
  - UniProt families and keywords are today's versions.
  - The rules were designed on the full snapshot, which includes the test period.
- **Curator decisions** are saved in the browser and leave it only as downloaded CSV or mpstruc XML
  blocks. The weekly job re-checks the last 26 weeks, so suggestions improve as papers are linked.
  Every other PDB entry citing a candidate's paper, released before or after those 26 weeks and not in
  mpstruc or decided, is taken in too (`mpstruc/siblings.py`, marked `sibling` in `data/candidates.json`) when
  it is at least 10% likely to be a membrane protein, or is the same protein as a kept candidate of the paper,
  so a study is suggested whole under its first-deposited structure (reissued IDs such as 24UG count as newer
  than every 9xxx ID); `python -m mpstruc.automation siblings` adds them to the current file without a weekly
  run. The paper lookup is cached for 3 days; if the PDB search fails, a paper keeps its last cached entries,
  or in CI (no cache) the entries the previous `data/candidates.json` held.
- **Other structures of the same paper.** A paper on two or more significantly different proteins
  (its structures fall into more than one entry as the automation places them: separate parents or
  daughters, not related lines of one entry, and not two entries of the same membrane proteins:
  the same protein under two UniProt accessions, a strain duplicate or an ortholog, counts once when
  the sequences are 98% identical or UniProt gives both the same name) gets the curators' line "Other structures reported in the same publication: …" on each of
  its parents and daughters (never on a related line). The list (`samePaper` in `data/candidates.json`)
  holds every other PDB ID of the paper that is a suggestion or already in mpstruc, whatever week it was
  released in; `run`, `relist`, `siblings` and `apply-rules` fill it. The Automation tab shows it on the
  card, each ID linking to its card or mpstruc listing, and puts it in the copied text; it is not part of
  the mpstruc entry (mpstruc entries do not use it, 0 in the official file).
- **Designed fusion partners in names.** A designed partner fused to the protein (no UniProt entry, named
  in the chain's PDB name, the entry or paper saying it is designed or a fiducial) is named with its
  insertion site from the UniProt alignment and the membrane segments: "<protein> - BROL (designed
  fiducial protein) ICL3 fusion with bound E23". Routine partners (BRIL, T4 lysozyme, PGS, GFP, LgBiT,
  rubredoxin, ...) stay out of the name, as official mpstruc rarely names them (`reports/fusion_names.md`,
  counted over the entries with cached details only). The "(designed fiducial protein)" wording is the
  tool's own placeholder, not taken from official mpstruc (21TY: "artificially designed fiducial marker")
  or the curators ("de novo-designed α-helical fiducial protein"); the user is to choose it.
