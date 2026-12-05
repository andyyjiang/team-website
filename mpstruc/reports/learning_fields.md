# Learning the listing fields from drafts vs official mpstruc

What was learned for the fields other than name and placement: **species, expression host,
resolution, method, description / related-line wording and bibliography**. The truth is official
mpstruc: curators write listings in their own document, so curator edits and feedback are only
secondary evidence. Rules were learned **only from the train split** (`data/learning/split.json`,
cut-off 2026-11-16). The guard sample (`listing_eval`, 150 entries), the blind test split and the
held-out weeks' structures and papers were left out of every count. The held-out split was scored
once, after the train gate.

## Where the train differences are

| Field | Train evidence | Difference found | Learnable? |
|---|---|---|---|
| **Bibliography** | 870 official papers of 2023-2026 (one per paper), PDB citation and PubMed record each | The draft copies the PDB's citation; mpstruc copies **PubMed**. Journal abbreviation right for 582 of 870 papers, issue for 0 of 759 (the PDB has none), pages 644 of 694, authors 723 of 870 (accents), titles 686 of 870 | **Yes**, large counts |
| Host | 50 papers (2020+) whose PDB host names no species | "Mammalian expression vector ...-pcDNA3.1", "Mammalia" -> HEK293 cells (13 of 15); baculovirus / insect vectors, "Spodoptera aff. frugiperda" -> S. frugiperda (27 of 32). The draft wrote "Mammalian expression", "Baculovirus expression", ... | **Yes** |
| Host | same-species rule | E. coli made in E. coli: blank 126, written 7 (2020+); yeast in yeast blank 25 vs 5. Lesson 5.1 holds | no change |
| Host | "S. frugiperda" vs "Spodoptera frugiperda" | blind r1-r3 truth 11 vs 8, train pairs 3 vs 6, official 2026 papers 23 vs 20 | coin flip, not a rule |
| Species | official 2020+ entries, 2,259 with a draft species: 2,049 equal | Renamed taxa (Thermosynechococcus vestitus / elongatus 5 vs 7, Cereibacter / Rhodobacter 5 vs 3, Salmonella enterica / typhimurium 11 vs 3); recent entries lean to the PDB's current name | not a rule |
| Resolution | 1,142 of 1,151 official 2023+ entries use two decimals | Already the draft's format. NMR entries write "NMR structure" in the field (29 of 36 since 2020) | supported, but **not encoded**: the site's editor accepts only a number there and handles NMR itself |
| Method | official X-ray entries with an XFEL source | "XFEL structure" 7, "x-ray structure" 3 overall, but 2024+ only 1 vs 3 | not a rule |
| Related lines | 2023+ official lines | "with bound X" 788 vs "with X" 61: already the draft's default. The rest of the wording difference is in what the difference-finder picks (ligand names, states), not a format rule | no format rule |
| Curator edits (train, 20) | — | no edit of species, host, resolution, method or bibliography | no evidence |
| Feedback (5) | all in the held-out weeks | not used | — |

The old train pairs (drafts of 15 Oct and 6 Nov) also showed "Homo sapiens" as a host and "2.6"
resolutions; both are already fixed in the current code (template_rules host forms, two decimals),
so they gave nothing new.

### The bibliography convention, counted

Per field, on the 870 train papers: how often each source equals the official text (entities and
spaces normalised). The PubMed record is the one production can reach from the PDB entry (868 of 870).

| Field | PDB citation | PubMed record | Taken from |
|---|---|---|---|
| authors | 723 | 857 | PubMed |
| title | 686 | 748 raw, **845** with the marks below dropped | PubMed |
| journal | 582 | 861 | PubMed |
| year | 850 | 850 | PubMed (850 vs 849 among the 868 with a record: a one-paper margin) |
| volume | 780 of 787 | 781 | PubMed (a one-paper margin) |
| issue | 0 of 759 | 749 (+5 "Pt 2" written "2") | PubMed |
| pages | 644 of 694 | 667 | PubMed |

PubMed writes a sub/superscript as "(x)"; curators drop the parentheses: charges "K(+)" 21 of 22,
numbers "PIP(2)" 33 of 35, digit+letter "A(2A)" 10 of 10, letters "Na(V)1.5" 40 of 42, never kept
as "(x)". Roman numerals ("Fe(II)", 2 titles) stay. Issues "Pt 6" are written "6" (5 of 5). For a
paper PubMed does not have yet, 28 PDB journal abbreviations are mapped to the official form
("Nat.Struct.Mol.Biol." -> "Nat Struct Mol Biol", "Embo J." -> "EMBO J"), each seen for at least 2
papers with 60% agreeing.

## What changed in the code

* `mpstruc/field_rules.py` (new) and `field_rules.json` (aggregate counts and decisions only).
  * `build` counts the table above per paper, decides per field whether PubMed is taken (at least 30
    papers, PubMed right in at least 60% and more often than the PDB), which title marks are dropped,
    the "Pt" issue form, whether shortened page ranges are written in full (no train case yet: off),
    the journal map, and the host kinds.
  * `apply`, called at the end of `automation.add_listings`, looks the drafts' papers up in PubMed
    (by PubMed ID; by DOI when the PDB has no PubMed ID yet), with caches (`pubmed_records.json`,
    `pubmed_dois.json`) and a re-fetch after a week while volume, issue or pages are missing. It
    rewrites `mp.bibliography`. Without PubMed it keeps the PDB's citation with the mapped journal;
    it never fails a run. Tests never call PubMed (`tests/conftest.py`).
* `template_rules.host_written`: a host that names no species is replaced by the organism learned for
  its kind ("mammalian" -> Homo sapiens -> "HEK293 cells"; "insect" -> Spodoptera frugiperda ->
  "S. frugiperda"). A kind is used from 5 papers with 60% one organism; "Eukaryota" (3 papers) is not.
* **Automatic refresh.** `python -m mpstruc.field_rules refresh` runs in the daily job (after the
  naming refresh) and in the weekly job (before new structures are placed, with `--listing-guard`).
  It re-counts on the newest official copy with the rolling split. New counts are always written.
  A changed decision is applied only when the guard sample's 142 papers' bibliographies are not
  worse in any field. A changed host kind additionally needs listing_eval's hosts (exact, same
  organism, all rows) not worse, so it changes only in the weekly job. Without PubMed, on failure or
  on timeout, the saved table stays. `field_rules.json` is in both bot commit lists.
* CURATION_LESSONS: new 5.1a and 5.5, a note in 5.2, three entries in section 6. README: commands
  and layout rows. 17 new tests with invented examples.

## Gate (train and guard) and held-out, before vs after

"Before" is the draft as listing.build writes it from the PDB. "After" is the same draft passed
through `field_rules`. Bibliography: `python -m mpstruc.field_rules score --split <split>`. PubMed
records were fetched on 5 Dec 2026 for every split.

### Bibliography (papers whose official field is filled; exact after normalising entities)

Every split looks the PubMed record up the way `apply` does in production: the PDB citation's PubMed
ID, else the PubMed ID found for the PDB citation's DOI. An earlier version of this report looked it
up with the **official mpstruc PubMed ID**, which is part of the answer; that inflated held-out
authors, title and volume by one paper each (one held-out paper cannot be reached from the PDB entry)
and the train and guard figures by a few papers. The figures below are the corrected ones (cached
PubMed records of 5 Dec 2026). The decisions in `field_rules.json` did not change with the correction.

| Field | Train (870) before / after | Guard (142) before / after | **Held-out (26) before / after** |
|---|---|---|---|
| authors | 723 / **857** | 118 / **138** | 19 / **25** |
| title | 686 / **845** | 116 / **136** | 20 / **24** |
| journal | 582 / **862** | 102 / **140** | 16 / **26** |
| year | 850 / **851** | 136 / **137** | 26 / 26 |
| volume | 780 / **781** of 787 | 132 / **133** of 136 | 25 / 25 (no change) |
| issue | 0 / **754** of 759 | 0 / **128** of 130 | 0 / **22** of 22 |
| pages | 644 / **667** of 694 | 121 / **127** of 134 | 8 / **7** of 9 |

Fields the official listing leaves blank but the draft fills (before / after): train volume 78 / 78,
issue 0 / 80, pages 123 / 123; guard issue 0 / 7; held-out issue 0 / 1, pages 12 / 12.

Journal from the learned map alone (no PubMed record): train 839 of 870 (in-sample, optimistic),
guard 136 of 142, held-out 25 of 26.

### Host and the other listing fields

| Check | Before | After |
|---|---|---|
| Train papers (2020+) with a host that names no species: exact / same organism | 4 / 8 of 50 | **24 / 40** of 50 |
| listing_eval guard: host exact / same organism / all rows (both blank = match) | 106 / 111 / 131 | **107 / 112 / 132** |
| guard: species, domain, resolution, method, related lines, placement | — | unchanged (same drafts) |
| Blind r1-r3 (train): structures with such a host | 1 (already right) | 1 (unchanged) |
| **Held-out arrivals and blind test**: structures with such a host | 0 | 0 (no effect) |

The guard was run in a separate worktree on `a8921be` (naming learning) plus only this change, and
compared draft by draft with the same commit without it: only two drafts differ. 8VPN ("Mammalian
expression vector BsrGI-MCS-pcDNA3.1") is now "HEK293 cells" as in mpstruc. 8ZFL ("Spodoptera aff.
frugiperda 1 BOLD-2017") is now "S. frugiperda", where mpstruc left it blank: wrong before and after.
The listing_eval guard does not score bibliographies, so the bibliography guard above is
field_rules' own score on the guard sample's papers.

**Regressions and caveats, stated plainly.**

* Held-out pages: 8 -> 7 of 9. PubMed shortens page ranges ("1318-20", "1898-903") and curators wrote
  them in full ("1318-1320"). The train split had no such case, so the table has a `pageRanges` switch
  that is still off; it turns on by itself once at least 3 train papers show it (guard-checked). It was
  found by looking at held-out errors, so a held-out score after it turns on would not be clean.
* Held-out issue and pages: the draft fills 1 issue and 1 more pages field that mpstruc left blank.
  Curators often enter a paper before its issue exists; PubMed records fetched today are more complete
  than at listing time, so every split's after-score for volume, issue and pages is somewhat optimistic.
* At drafting time many papers have no PubMed ID yet (current candidates: 590 with one, 36 with only a
  DOI, 474 with neither, most of them unpublished). The DOI lookup covers the second group; the third
  keeps the PDB's citation with the mapped journal.
* Title, year: a handful of differences remain (official titles with &lt;em&gt; or &lt;sub&gt; markup, or
  a title PubMed later corrected; the print year when a paper appeared online in December).

## Left open

* Related-line wording beyond "with bound X" (which ligand, state words) is in the difference-finder,
  not a field convention: no format rule supported.
* The NMR resolution text ("NMR structure") is supported by the counts but conflicts with the site's
  numeric resolution field; left to the site.
* Species synonyms, XFEL method lines and "S. frugiperda" vs "Spodoptera frugiperda" stay curators'
  choices (section 6 of CURATION_LESSONS).
