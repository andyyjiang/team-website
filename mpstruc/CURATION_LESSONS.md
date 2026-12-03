# Curation lessons for mpstruc

General rules for deciding whether and how a new PDB structure goes into mpstruc, for any curator
(human or AI). Each rule gives a short reason (counts over many mpstruc entries) and a public example.
Examples are PDB/mpstruc entries and are public. Rules are added after each blind round only when the
counts across mpstruc support them; single-round idiosyncrasies are listed at the end as **not rules**.

Started after blind round 1 (r1). Counts come from `data/mpstruc.json` (mpstruc as of 25 Nov 2026)
and the cached PDB data; the scripts are under `cache/blind/r1/analysis-*/` (local).

---

## 1. Inclusion: does mpstruc list it?

**1.1 Only once the paper is out.** If the PDB citation is "To be published", "unpublished", in
preparation, or a preprint server (bioRxiv, Research Square ...), exclude it with reason *awaiting
paper*, even when it is clearly a membrane protein. It comes back when the paper appears.
*Why:* entries released Apr-Sep 2025 with such a citation: 0 of 1,944 listed after 14 months
(0 of 212 even at membrane likelihood >= 0.5). Of 2,416 listed structures released since 2024, only
31 still carry a non-journal citation, and each sits under an entry whose paper is published.

**1.2 ...but a study is published when any of its entries cites the journal paper.** Before calling a
structure *awaiting paper*, check the study's other PDB entries (same DOI/PubMed, or a near-identical
citation title, released within a year). If one cites the journal paper, judge every structure of the
study on membrane content as usual. Compare titles on their specific words: 'cryo-EM structure of human
X bound ...' shares half its words with many unrelated papers.
*Why:* with such a published sister entry, 13 of 20 preprint/TBP-cited entries were listed; without
one, 16 of 6,305. Over all cached PDB summaries, unpublished entries whose title-mate is listed: 16 listed
/ 16 not (mostly unrelated studies) with only grammatical stop words, 17 / 6 once generic structure words
(cryo-EM, crystal, structure, human, bound, complex, state) are ignored too. *Example:* 9HUE and 9HUF cite the GlyT2 bioRxiv preprint, 9HUG the Nat Commun paper;
mpstruc lists 9HUE/9HUF as related lines under 9HUG.

**1.3 The model must contain a membrane-crossing part.**
- (a) Every TM segment is absent from the construct (ectodomain, ATD, VFT, cytosolic domain,
  TM-deleted construct): exclude, even when the study is listed. *(0 of 996 listed.)*
- (b) No protein in the model has a TM segment (isolated soluble sector, G-protein-only map, soluble
  toxin monomer): exclude by default. *(6 of 4,512 listed; 3 of 39 with a listed TM-resolved mate.)*
- (c) The full-length protein was in the sample but only an outer part was modelled (local/focused
  refinement): include only together with the same study's TM-resolved structures, as a related line.
  *(7 of 10 listed when such a mate is listed, 0 of 19 when it is not.)*
*Example:* the soluble V1 maps of the V/A-ATPase study (9U6F and its siblings) are not listed; its
Vo-domain maps are (9U6G under 3J0J).

**1.4 Old precedent is not current practice.** Soluble rotary-ATPase parts listed in 2009-2015
entries do not mean a soluble sector is listed today (10 recent V/A V1 maps were not).

**1.5 Judge each structure of a study on its own proteins.** A study-level call carries over to a
sibling only if the sibling has the same membrane proteins with the same TM content. Maps with a
different subunit set (soluble sector, G-protein-only local map) are judged separately.
*Why:* in r1, 20 of 28 LLM inclusion errors were one wrong call copied to 5-10 siblings.

**1.6 A likelihood of 0.4-0.5 is not a "no".** These are mostly full-length membrane proteins whose TM
is unmodelled, or proteins with weak UniProt annotation (backtest: cut-off 0.41 gives 92% recall vs 81%
at 0.50). *Example:* the α7 nAChR-nanobody complexes 9QTN/9QTO scored 0.496 and are listed.

**1.7 Deleted UniProt entries.** If UniProt no longer has the entry, judge membrane content from the
structure itself (helix count, family), not from "UniProt lists no TM".

**1.8 Do not try to predict mpstruc's backlog.** About 60% of published, TM-resolved structures are
still unlisted a year later, and nothing in the PDB data predicts which (listed and unlisted papers
look alike). Include published TM-resolved structures; exclude awaiting-paper ones (1.1).

---

## 2. Placement: family, subfamily, parent / daughter / related

**2.1 Choose the study's head in this order:** (a) a structure whose PDB title says apo, ligand-free,
substrate-free, nucleotide-free, empty or resting; (b) otherwise one whose title names no bound ligand,
partner or mutation; (c) then the lowest classic PDB ID (first deposited), even if another was released
earlier. Never use release date or list order.
*Why:* 578 of 775 studies with 2023+ papers (74.6%); every alternative tested scored lower (earliest
release 72.6%, most chains 68.6%, fewest ligands 70.8%). *Example:* GlyT2: 9HUG (substrate-free) heads
9HUE/9HUF/9R1H.

**2.2 About a quarter of heads follow what the paper features and cannot be predicted.** When no member
has an apo title, treat the head as uncertain and check the paper's title/abstract for the state it
singles out; one wrong head makes every line of the study wrong. *Example:* the NTSR1-G protein study
is headed by the GTP-bound 9P81, not the "apo" 9P7Z (its "apo" refers to the G protein).

**2.3 Choose the head only among structures you list.** A soluble domain or partner that is not listed
can never head the study (r1: one excluded V1 map made 10 masters wrong).

**2.4 Group a paper's structures by protein, not by paper.** Each protein in a paper (no shared
membrane UniProt) gets its own entry; structures of the same protein are its related lines.
*Why:* a structure sharing no core UniProt with the paper's other entries gets its own entry 322 times
vs 131 as a related line (71%); a structure of the same protein in the same paper is a related line
4,223 times vs 74 own entries (98%). *Example:* FKS2 9WZT is its own parent beside FKS1 9WY1;
DiT2.1 9MCU its own parent beside DiT1 9MCR.

**2.5 Structures linked through shared subunits form one study under one head.** A related line always
hangs under a parent or daughter, never under another related line (4 of 6,222).
*Example:* 9M7U (SLAH1 + tRNA) shares SLAH1 with 9M7S (SLAH1 + SLAH3), which shares SLAH3 with the
head 9M7R: all three are one study under 9M7R.

**2.6 Related lines are only for the same paper.** 99% of related lines come from the same publication
as their entry. A new paper on a listed protein makes a daughter of that protein's parent, never a
related line under another paper's entry. *Example:* GPR61 9YFU is a daughter of 8KGK, not a line under
8TB0.

**2.7 An orthologue from another species gets a new parent** in the same subfamily (89% of new
accessions whose protein name already existed). *Example:* human SK2 9VU9 is a new parent, not a
daughter of rat SK2 8V2G.

**2.8 A subcomplex of an existing complex (same accessions) is a daughter of that complex's parent**, in
that parent's subfamily (73% strict subset; 98.7% exact match). *Example:* R. rubrum RC 9KZH is a
daughter of the R. rubrum LH1-RC 7EQD in Light-Harvesting+Reaction Center Complexes.

**2.9 A photosystem solved with its LHC antenna goes in "Photosystem+Light-Harvesting Complex
Supercomplex"** (listed parents with both: 12 there vs 5 in Photosystems; photosystems without LHC are
in Photosystems 50 vs 7). *Example:* PSI-LHCI 9LUU.

**2.10 Several parents of the same protein: keep the one with the most structures** (69 of 93). The
subfamily follows the parent chosen. Some choices are not learnable (SERT 9PNS under 6DZW rather than
5I6X; ba3 oxidase 9VDJ under caa3 2YEV rather than 1EHK).

---

## 3. Entry names

**3.1 Name a new protein by the short name its PDB title or paper uses, plus a class noun**, with a
common alias in brackets: "glycine transporter 2 (GlyT2)", "Kir7.1 Inward-Rectifier Potassium Channel",
"MRP2 ... (also known as ABCC2)". Put the HGNC/UniProt gene symbol first only when the title itself
uses it. *Why:* with the gene in the title, mpstruc's name has it 201 of 209 times; without, 111 of 684.
Families with a common nomenclature (Kir, Cav, Nav, CHRN, GABR, GRIA, P2RX) use the common name 78%.
*Replaces* template_step2's "gene symbol first for new proteins" (it agreed with mpstruc 35% of the time).

**3.2 Never name a complex by listing its chains** when the title names the complex
("PstSCAB phosphate transporter", not "PstA / PstC").

**3.3 For a daughter, start with the parent's protein name exactly as mpstruc writes it**, then this
structure's conditions (86% of daughters since 2020). For a new parent in a covered subfamily, copy the
subfamily's naming pattern ("AQP3 aquaporin water channel", "Cytochrome C Oxidase, ba<sub>3</sub>",
"Photosystem I-LHCI dimer supercomplex"). A name is never condition-only.

**3.4 The name carries every condition the head's PDB title states:** ligand (under the title's code),
partner, domain or construct ("V<sub>o</sub> domain"), state (any "<adjective> state", 74% kept) and
setting. *Example:* 9PR5 "Kir7.1 ..., extended state".

**3.5 Leave out what the title does not support:** stabilising helpers (BRIL and other fusions,
anti-BRIL Fab, anti-Fab nanobody, scFv16, Nb35, megabody; BRIL left out 10 of 14), localisation and
"(... family)" labels, the method or platform, "apo" when the title does not say it (97%), and lipids,
detergents or cofactors that are only in the model. Keep a nanobody or Fab only when it is the subject.

**3.6 Apo noun: follow the title** ("apo state" if the title says apo state, "apo form" for "apo form" or
a bare "apo"; 104 of 132). *Replaces* "use the family's majority form".

**3.7 Markup:** G<sub>q</sub>, G<sub>i</sub>, α<sub>2A</sub>, Ca<sup>2+</sup>, ba<sub>3</sub>,
F<sub>o</sub> (consistent in mpstruc). Do not add markup to Q10 or Vo by rule (mpstruc is inconsistent).

---

## 4. Related lines

**4.1 Write only what sets the structure apart from the entry it hangs under.** Do not repeat the
membrane mimetic (nanodisc, liposome) or a partner already in the entry name. *Why:* a shared nanodisc
is repeated in 37 of 164 lines, liposomes 0 of 7. *Example:* V/A-ATPase Vo lines 9U6H... are
"state 2", not "in liposomes, state 2".
**But keep** pH, open/closed state and detergent words when the title gives them: mpstruc repeats them
(pH 15 of 24, open/closed 37 of 40, detergent 56 of 72).

**4.2 Copy the ligand exactly as the title writes it** (OAA, 2-OG, Glu, α-KG, AZ-GS, malate): no
"Full name (ABBR)", no chemical-dictionary name. *Why:* title codes kept bare in 404 of 526 lines;
"Full (CODE)" 9 times. Most replacements are INNs of well-known drugs (CBZ -> carbamazepine).
*Example:* 9MCS "with bound OAA". "compound N" only for a bare number; a named code stands alone
("with bound Z7149"). When the title gives only a paper-internal number, use the paper's code
(9VUB "with bound CAD-1883").

**4.3 Grammar:** "with bound X" (not "X-bound": 95% since 2023), ligand before state ("with bound X,
inward-open state", 85%), the title's order for nanobodies/Fabs ("E6 nanobody", 33 of 35), and
glued labels spaced ("state1" -> "state 1", 79%). Keep the title's preposition ("under pmf condition").

**4.4 Never copy depositor code strings or write a lone letter/number.** "NADH-active-DDM" is "with
bound DDM", "S1+2S3" is "1SLAH1 + 2SLAH3 heteromeric complex". If only the dataset differs, write just
the resolution ("2.80 Å"); mpstruc never writes "additional structure" (0 of 4,503).

**4.5 Never drop a component the title names** ("+tRNA" means "with bound tRNA").

---

## 5. Other fields

**5.1 Host ("expressed in"): blank when the protein was made in its own organism** (PDB host = source
species: E. coli in E. coli, yeast in yeast) or purified from its native source. *Why:* blank in 126 of
141 same-species entries since 2015 and 206 of 224 with no PDB host. Exception: human proteins in human
cells are written ("HEK293 cells", 96%). For complexes, take the host of the main membrane protein.

**5.2 Resolution with two decimals** ("3.50", 97.3% since 2023), the PDB's value.

**5.3 Method:** "x-ray structure", "cryo-EM structure". Serial/XFEL wording is free text in mpstruc
(see 6) and is not set by rule.

---

## 6. Not rules (counts do not support them; do not encode)

- "with bound X" vs "in complex with X" for small molecules: near even overall (139 vs 75 since 2023
  for 'with bound'); use "with bound" by default.
- "at pH" vs "pH" (61%), keeping role words such as "substrate"/"inhibitor" (63% / 6 of 13).
- "S. frugiperda" vs "Spodoptera frugiperda" (23 vs 23 in 2026).
- Dropping a conformation that differs from the entry name in a line (kept 60 of 68).
- "Orphan GPRnn class A receptor" naming (16 of 44 GPR parents).
- "serial synchrotron x-ray structure" / "XFEL structure" method lines (about 10 of 39 XFEL-titled
  entries use "XFEL structure"; serial-synchrotron wording only 2 of 7).
- PstSCAB under MFS, ba3 under caa3: single mpstruc choices, not subfamily rules.
- mpstruc typos and paper-only values (resolution from the paper, "aureobasidine", "G<sub>0</sub>").
