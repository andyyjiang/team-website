# What the automation drafted vs what official mpstruc listed

Built by `python -m mpstruc.learnlog summary` from `data/learning/pairs.jsonl` (one record per structure newly in mpstruc, per edit mpstruc made, per removal).
Curators enter listings in mpstruc from their own document, so the official listing is the truth here.

Snapshots compared: 2026-10-15 18:08:31.0, 2026-11-06 16:26:16.0, 2026-11-16 20:30:10.0, 2026-11-20 17:22:23.0

| Records | Count |
|---|---|
| change | 9 |
| miss | 58 |
| pair | 91 |

Misses (in mpstruc, never suggested) by how mpstruc lists them: daughter 19, description 12, parent 8, related 19

## Automation draft vs official, per field

| Field | Agrees |
|---|---|
| desc | 3/28 (11%) |
| doi | 28/28 (100%) |
| domain | 28/28 (100%) |
| host | 9/28 (32%) |
| line | 3/26 (12%) |
| name | 3/28 (11%) |
| owner | 65/86 (76%) |
| placement | 76/91 (84%) |
| pmid | 27/28 (96%) |
| res | 28/28 (100%) |
| species | 21/28 (75%) |
| subgroup | 88/89 (99%) |

## Placement (draft -> official)

| Draft -> official | Count |
|---|---|
| related -> related | 44 |
| daughter -> daughter | 16 |
| related -> description | 13 |
| related -> daughter | 5 |
| parent -> parent | 3 |
| daughter -> related | 2 |
| review -> parent | 2 |
| review -> related | 2 |
| review -> daughter | 1 |
| parent -> daughter | 1 |
| review -> description | 1 |
| daughter -> description | 1 |

## Curators' saved placement vs official

| Field | Agrees |
|---|---|
| owner | 5/6 (83%) |
| placement | 5/6 (83%) |
| subgroup | 5/6 (83%) |
