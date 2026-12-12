# What the automation drafted vs what official mpstruc listed

Built by `python -m mpstruc.learnlog summary` from `data/learning/pairs.jsonl` (one record per structure newly in mpstruc, per edit mpstruc made, per removal).
Curators enter listings in mpstruc from their own document, so the official listing is the truth here.

Snapshots compared: 2026-10-15 18:08:31.0, 2026-11-06 16:26:16.0, 2026-11-16 20:30:10.0, 2026-11-20 17:22:23.0, 2026-12-09 15:42:46.0, 2026-12-11 19:30:29.0

| Records | Count |
|---|---|
| change | 13 |
| miss | 68 |
| pair | 114 |

Misses (in mpstruc, never suggested) by how mpstruc lists them: daughter 22, description 12, parent 11, related 23

## Automation draft vs official, per field

| Field | Agrees |
|---|---|
| desc | 5/41 (12%) |
| doi | 41/41 (100%) |
| domain | 41/41 (100%) |
| host | 11/41 (27%) |
| line | 4/33 (12%) |
| name | 3/41 (7%) |
| owner | 71/106 (67%) |
| placement | 88/114 (77%) |
| pmid | 40/41 (98%) |
| res | 41/41 (100%) |
| species | 34/41 (83%) |
| subgroup | 108/111 (97%) |

## Placement (draft -> official)

| Draft -> official | Count |
|---|---|
| related -> related | 51 |
| daughter -> daughter | 20 |
| related -> description | 13 |
| related -> daughter | 10 |
| daughter -> related | 5 |
| parent -> parent | 4 |
| review -> parent | 3 |
| review -> daughter | 2 |
| review -> related | 2 |
| parent -> daughter | 1 |
| review -> description | 1 |
| daughter -> description | 1 |
| daughter -> parent | 1 |

## Curators' saved placement vs official

| Field | Agrees |
|---|---|
| owner | 7/8 (88%) |
| placement | 8/10 (80%) |
| subgroup | 9/10 (90%) |
