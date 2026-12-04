# Fusion partners in official mpstruc names

Written by `python -m mpstruc.fusion_names` from the 2 Oct 2026 snapshot and the cached PDB
details (2,071 of 4,337 official parents and daughters have them).
242 of those entries have a membrane-protein chain fused to a partner.

| Partner | Fused entries | Name names the partner |
|---|---|---|
| BRIL | 124 | 5 |
| T4 lysozyme | 50 | 0 |
| GFP-like | 26 | 0 |
| PGS | 11 | 0 |
| luciferase fragment (LgBiT) | 10 | 0 |
| glycosidase (xylanase, sialidase, endoglucanase) | 6 | 0 |
| MBP | 5 | 0 |
| rubredoxin | 5 | 0 |
| flavodoxin | 3 | 0 |
| thioredoxin | 1 | 0 |
| designed | 1 | 1 |

Names that give the insertion site (ICL3, N-/C-terminal, ...): 0 of 242.

Names that do name the partner:

- 8JJ8 (2024, BRIL): β2 adrenergic receptor - modified BRIL (mBRIL) construct with bound partial agonist formoterol
- 8CU6 (2022, BRIL): A2A adenosine receptor in complex with LJ-4517, A2AAR-StaR2-S277-bRIL construct
- 8PWN (2023, BRIL): A2A adenosine receptor, A2AAR-StaR2-bRIL construct, native-SAD structure determined at wavelength 2.75 Å
- 21TY (2026, designed): GPR43 free fatty-acid receptor 2 (FFAR2) - ARK1 (artificially designed fiducial marker) complex with bound GLPG0974
- 9B3M (2025, BRIL): NorA efflux pump, inward-open confirmation (NorA-BRIL fusion)
- 8XIT (2024, BRIL): Vesicular monoamine transporter 2 (VMAT2, SLC18A2 family), BRIL replaces TM8/9 loop

**Rule kept in listing.py (fusion_partner).** Routine partners are left out of the name, as
curators do (the five BRIL names are about the construct itself: a modified BRIL, BRIL replacing
a loop, a named StaR-bRIL construct). A designed partner
with no UniProt entry, named in the chain's PDB name, in an entry that says it is designed (a
fiducial, de novo) is named as '<protein> - <PARTNER> (<designed fiducial protein>) <site> fusion'.
No official name gives a site; it is added, from the chain's UniProt alignment and the receptor's
membrane segments, because the curators' own entries for the structures of the designed-fiducial
paper (their report on 9ZJD-9ZJK) write it; it is left out when it cannot be derived.
