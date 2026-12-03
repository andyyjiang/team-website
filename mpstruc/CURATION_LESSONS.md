# Curation lessons for mpstruc

General rules for deciding whether and how a new PDB structure goes into mpstruc, for any curator
(human or AI). Each rule gives a short reason (counts over many mpstruc entries) and a public example.
Examples are PDB/mpstruc entries and are public. Rules are added after each blind round only when the
counts across mpstruc support them; single-round idiosyncrasies are listed at the end as **not rules**.

Started after blind round 1 (r1), revised after round 2 (r2). Counts come from `data/mpstruc.json`
(mpstruc as of 25 Nov 2026) and the cached PDB data; the scripts are under `cache/blind/r*/analysis-*/`
(local). Rules marked *(code)* are also applied by the weekly automation.

**Work in this order:** decide inclusion for each structure on its own (section 1), then place the
included ones (section 2), then write names and lines (sections 3-5). A section-2 or -3 rule never
decides inclusion.

---

## 1. Inclusion: does mpstruc list it?

**1.1 Only once the paper is out.** If the PDB citation is "To be published", "unpublished", in
preparation, or a preprint server (bioRxiv, Research Square ...), exclude it with reason *awaiting
paper*, even when it is clearly a membrane protein. It comes back when the paper appears. A preprint
that has a PubMed ID is still a preprint.
*Why:* entries released Apr-Sep 2025 with such a citation: 0 of 1,944 listed after 14 months
(0 of 212 even at membrane likelihood >= 0.5). Of 2,416 listed structures released since 2024, only
31 still carry a non-journal citation, and each sits under an entry whose paper is published. Preprints
with a PMID and a resolved TM part in r1+r2: 5 listed (one TRPV1 study) vs 6 unlisted plus 27 more;
only 4 of 4,373 mpstruc entries cite a preprint.

**1.2 ...but a study is published when any of its entries cites the journal paper.** Before calling a
structure *awaiting paper*, check the study's other PDB entries (same DOI/PubMed, or a near-identical
citation title, released within a year). If one cites the journal paper, judge every structure of the
study on membrane content as usual. Compare titles on their specific words: 'cryo-EM structure of human
X bound ...' shares half its words with many unrelated papers. *(code)*
*Why:* with such a published sister entry, 13 of 20 preprint/TBP-cited entries were listed; without
one, 16 of 6,305. *Example:* 9HUE and 9HUF cite the GlyT2 bioRxiv preprint, 9HUG the Nat Commun paper;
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
entries do not mean a soluble sector is listed today (10 recent V/A V1 maps were not), and one 2021
flagellar LP-ring entry does not make every flagellar ring listable (see 1.6).

**1.5 Judge each structure of a study on its own proteins.** A study-level call carries over to a
sibling only if the sibling has the same membrane proteins with the same TM content. Maps with a
different subunit set (soluble sector, G-protein-only local map, ring or rod of a machine) are judged
separately. *Why:* one wrong call copied to the whole study made 20 of 28 LLM false positives in r1
and 13 of 27 in r2.

**1.6 Sub-assemblies of membrane machines.** A ring, rod, hook, C-ring or periplasmic scaffold of a
flagellar, secretion or pilus machine is listed only when the same study also has a map with a
resolved TM part (stator, export apparatus, intact motor in the membrane); the soluble maps then are
related lines of that map (1.3c). If no map of the study has a resolved TM helix or membrane barrel,
exclude the whole study. A lipoprotein anchor is not a TM part.
*Why:* flagellar ring/rod/hook/C-ring maps released 2019-2025 with no TM component: 5 of 36 listed
(two studies); TM-containing stator/export/intact-motor maps: 15 of 34 (the usual backlog rate).
*Example:* the V. cholerae flagellar LP/H/T-ring and rod-hook maps of r2 (no resolved TM) are not listed.

**1.7 No live UniProt entry: judge the structure itself.** If UniProt has no entry (deleted, or the
chains are not mapped yet), "UniProt lists no TM" means nothing. Count hydrophobic helices in the
sequence or the model: a published structure with 3 or more predicted TM helices in one chain is a
membrane protein (then apply 1.1 and 1.9). *(code: such structures are floored at 0.5, review.)*
*Why:* the 15 mpstruc-listed structures released since 2024 without a live UniProt entry all scored
<= 0.12 on the UniProt-based model; a 3-segment hydropathy test (19-residue window, mean >= 1.6) flags
12 of them, 178 of 190 listed r1+r2 structures that do have UniProt, and 38 of 973 unlisted ones. Among
structures with no UniProt it is right about 3 times in 4 (the misses are designed proteins).
*Example:* zebrafish Abcb4 (9ODY-9OE9, UniProt entry deleted, 10 predicted segments) and the far-red
PSII monomer 9T5U (no chain mapped) are TM proteins with published papers.

**1.8 A likelihood of 0.4-0.5 is not a "no".** These are mostly full-length membrane proteins whose TM
is unmodelled, or proteins with weak UniProt annotation (backtest: cut-off 0.41 gives 92% recall vs 81%
at 0.50). *Example:* the α7 nAChR-nanobody complexes 9QTN/9QTO scored 0.496 and are listed.

**1.9 Do not try to predict mpstruc's backlog.** About 60% of published, TM-resolved structures are
still unlisted a year later, and nothing in the PDB data predicts which (listed and unlisted papers
look alike). Include published TM-resolved structures; exclude awaiting-paper ones (1.1).

**1.10 Secretin pores are membrane β-barrels.** A resolved secretin pore (the secretin domain,
Pfam PF00263, modelled in an outer-membrane protein) is listed when published, under the Type II/III/IV
Secretion System subfamilies. Fragments with only the periplasmic N0-N3 domains are not (1.3a).
*Why:* PDB entries with PF00263 released before Dec 2025: 20 of 27 listed; with N-domain-only
fragments counted, 27 of 58, nearly all unlisted ones being those fragments. The membrane model scores
most secretins low (9 of 13 listed ones below 0.25), so do not trust a low score here.
*Example:* P. aeruginosa PilQ 6VE2/6VE3/6VE4.

**1.11 Calibrate and justify.** Never include at confidence below 0.6: if you are that unsure,
exclude and say why. The reason for including must name the resolved membrane part (1.3) and the
published paper (1.1/1.2). Placement lessons (section 2, e.g. 2.7 "an orthologue gets a new parent")
are never an inclusion reason. *Why:* LLM inclusions below 0.6 confidence in r1+r2: 2 listed vs 24 not.

---

## 2. Placement: family, subfamily, parent / daughter / related

Placement lessons apply only to structures that passed section 1.

**2.1 Choose the study's head in this order:** (a) a structure whose PDB title literally says apo,
ligand-free, substrate-free, nucleotide-free, empty or resting; (b) otherwise the lowest classic PDB ID
(first deposited), even if another was released earlier. Never use release date or list order, and
never read "with X" vs "without X", ion presence, pH or a class number as "apo". *(code)*
*Why:* the rule is right for 568 of 760 studies of 2023+ papers (74.7%); every alternative tested
scored lower: lowest ID alone 70.1%, best resolution 41.4%, highest ID 17.1%, most UniProt 65.3%,
G-protein member 69.5%, the "odd one out" 55.8%, shortest title 57.5%, "lowest ID unless another is
better by >= g Å" 55-73% for every g. The literal apo test is a real signal (where it decides: 47 vs 19
since 2023); the old clause "title names no bound ligand" is not (57 vs 59 since 2020), so it was dropped.
*Example:* GlyT2: 9HUG (substrate-free) heads 9HUE/9HUF/9R1H. NCLX: 9PS1 ("with calcium", lowest ID)
heads 9PS4 ("without calcium"), not the other way round.

**2.2 About a quarter of heads cannot be predicted: state it.** Without an apo title the lowest-ID head
is right in 78% of 2-member studies, 69% of 3-4, 67% of 5-9 and 59% of 10+. Give the head no more
confidence than that and name the best-resolution member as the alternative head; one wrong head makes
every line of the study wrong. *(code: confidence capped, `altHeads` lists best-resolution and
highest-ID members.)* *Example:* the NTSR1-G protein study is headed by the GTP-bound 9P81, not the
"apo" 9P7Z; the A2A fragment-screen study is headed by its highest ID, 7IO0.

**2.3 Choose the head only among structures you list.** A soluble domain or partner that is not listed
can never head the study (r1: one excluded V1 map made 10 masters wrong).

**2.4 Group a paper's structures by protein, not by paper.** Each protein in a paper (no shared
membrane UniProt) gets its own entry; structures of the same protein are its related lines.
*Why:* a structure sharing no core UniProt with the paper's other entries gets its own entry 322 times
vs 131 as a related line (71%); a structure of the same protein in the same paper is a related line
4,223 times vs 74 own entries (98%). *Example:* FKS2 9WZT is its own parent beside FKS1 9WY1.

**2.5 Structures linked through shared subunits form one study under one head.** A related line always
hangs under a parent or daughter, never under another related line (4 of 6,222). A paper-mate that adds
a subunit to the head's protein is a related line under the head, even when that exact complex already
has its own entry (48 vs 2). *Example:* 9M7U (SLAH1 + tRNA) shares SLAH1 with 9M7S (SLAH1 + SLAH3),
which shares SLAH3 with the head 9M7R: all three are one study under 9M7R. *(code)*

**2.6 Related lines are only for the same paper.** 99% of related lines come from the same publication
as their entry. A new paper on a listed protein makes a daughter of that protein's parent, never a
related line under another paper's entry. *Example:* GPR61 9YFU is a daughter of 8KGK, not a line under 8TB0.

**2.7 A new paper on a listed protein is a daughter**, including a receptor's first arrestin complex.
*Why:* new 2020+ entries whose exact core UniProt set had an earlier entry: daughter 1,034, parent 55
(95%); in GPCR subfamilies 316 vs 7; arrestin complexes of listed receptors 14 of 16 daughters
(e.g. 6TKO, 6U1N, 8WRZ). An orthologue from another species (new accession) gets a new parent in the
same subfamily (89%). *Example:* human SK2 9VU9 is a new parent, not a daughter of rat SK2 8V2G.

**2.8 A subcomplex of an existing complex (same accessions) is a daughter of that complex's parent**, in
that parent's subfamily (73% strict subset; 98.7% exact match). *Example:* R. rubrum RC 9KZH is a
daughter of the R. rubrum LH1-RC 7EQD in Light-Harvesting+Reaction Center Complexes.

**2.9 A photosystem solved with its LHC antenna goes in "Photosystem+Light-Harvesting Complex
Supercomplex"** (listed parents with both: 12 there vs 5 in Photosystems; photosystems without LHC are
in Photosystems 50 vs 7). *(code)* *Example:* PSI-LHCI 9LUU.

**2.10 Several parents of the same protein: keep the one with the most structures** (69 of 93). The
subfamily follows the parent chosen. Name the runner-up when it is close. Some choices are not
learnable (SERT 9PNS under 6DZW rather than 5I6X).

**2.11 New mammalian solute carriers: SLC superfamily first (tie-break, about two in three).** When a
new mammalian secondary transporter's family also has a family-level subgroup (MFS, APC, NSS, CaCA,
SSS, CDF ...), mpstruc files it under "Solute Carrier (SLC) Transporter Superfamily" more often; a
prokaryotic one stays in the family subgroup. Name both as the top two. A protein already listed
follows its parent (2.10). *(code)*
*Why:* parents since 2020 in these subgroups: mammals 80 SLC vs 41 family; prokaryotes 4 vs 14. Restricted to parents whose Pfam is shared by the SLC subgroup and a family subgroup (the ambiguous case): mammals 42 vs 18, prokaryotes 1 vs 8.
*Example:* rat NCLX 9PS1 is in the SLC superfamily although its Pfam (CaCA) votes for CaCA.

**2.12 A β-barrel with no family precedent still goes in the β-barrel group.** When no UniProt, Pfam or
InterPro family links it to mpstruc but UniProt says Transmembrane β strand or Porin, use the β-barrel
group: "Porins and Relatives" for a bacterial porin, "Mitochondrial Outer Membrane Beta Barrel
Proteins" for a eukaryote, else "Monomeric/Dimeric". *(code)*
*Why:* listed entries with KW-1134: β-barrel group 278 of 288; with KW-0626 (Porin): 110 of 114,
"Porins and Relatives" the plurality (57 of 84 outside mitochondria). *Example:* Chlamydia MOMP 9OQ7.

---

## 3. Entry names

**3.1 Name a new protein by the short name its PDB title or paper uses, plus a class noun**, with a
common alias in brackets: "glycine transporter 2 (GlyT2)", "Kir7.1 Inward-Rectifier Potassium Channel",
"NCC sodium-chloride cotransporter". Put the HGNC/UniProt gene symbol first only when the title itself
uses it, and never leave a bare acronym ("NCC with bound ..." is wrong). *Why:* with the gene in the
title, mpstruc's name has it 201 of 209 times; without, 111 of 684. When title and PDB entity name
disagree, mpstruc's name is closer to the title 298 vs 172. *Example:* 9YGZ "Green cone opsin (GCO)",
not "OPN1MW Medium-wave-sensitive opsin 1".

**3.2 Never name a complex by listing its chains** when the title names the complex
("PstSCAB phosphate transporter", not "PstA / PstC").

**3.3 For a daughter, start with the parent's protein name exactly as mpstruc writes it**, then this
structure's conditions (86% of daughters since 2020). For a new parent in a covered subfamily, copy the
subfamily's naming pattern ("AQP3 aquaporin water channel", "Photosystem I-LHCI dimer supercomplex").
A name is never condition-only.

**3.4 The name carries every condition the head's PDB title states**, copied as the title writes it:
ligand (under the title's code), partner, domain or construct, state (any "<adjective> state", 74%
kept), setting, and descriptive phrases ("spermine-blocked", "<X>-activated": kept 17, rewritten as
"with bound X" 0; nanodisc singular/plural as the title: 147 of 197). Change only markup, method words
and the connective "with bound". *Example:* 9PR5 "Kir7.1 ..., extended state".

**3.5 Leave out what the title does not support:** stabilising helpers in any spelling (BRIL and other
fusions, anti-BRIL Fab, anti-Fab nanobody, scFv16, Nb35/Nanobody35, megabodies), a peptide partner the
title does not mention (omitted 78 of 91; but a peptide substrate the title gives in shorthand, such as
"AF" for Ala-Phe, is named), localisation and "(... family)" labels, the method or platform,
"apo" when the title does not say it (97%), and lipids, detergents or cofactors only in the model. Keep
a nanobody or Fab only when it is the subject. *(code)*

**3.6 Apo noun: follow the title** ("apo state" if the title says apo state, "apo form" for "apo form" or
a bare "apo"; 2023+: 42 vs 20 and 24 vs 5). *(code)* *Example:* 23PH "ABCB7 ..., apo state".

**3.7 Markup always:** G<sub>q</sub>/G<sub>i</sub>/G<sub>s</sub>/G<sub>o</sub>, A<sub>2A</sub>,
CB<sub>1</sub>, β<sub>2</sub>/α<sub>2A</sub> adrenergic, AMY<sub>1</sub>R, Ca<sup>2+</sup>,
Na<sup>+</sup>, F<sub>1</sub>F<sub>o</sub>, ba<sub>3</sub>. mpstruc is 95-100% consistent on these
(G-α subtypes 393 of 406, Greek+digit before "adrenergic" 46 of 46, ions 504 of 504). Leave "β2 subunit"
plain (53 of 60) and do not add markup to Q10 or Vo by rule.

---

## 4. Related lines

**4.1 Write only what sets the structure apart from the entry it hangs under.** Do not repeat the
membrane mimetic, the G protein or a named antibody of the entry name; name a G protein only when it
differs from the entry's. *Why:* a shared nanodisc is repeated in 37 of 164 lines; under entries with
a G protein in the name, 271 lines name none, 29 repeat it, 61 name a different one. *(code)*
**But keep** pH, open/closed state and detergent words when the title gives them: mpstruc repeats them
(pH 15 of 24, open/closed 37 of 40, detergent 56 of 72).

**4.2 Copy the ligand as the title writes it** (OAA, 2-OG, Glu, α-KG, AZ-GS, itaconic acid): no
"Full name (ABBR)", never a chemical-dictionary or IUPAC name, and common chemical words in lower case
("succinic acid", never "succinic Acid"). In "<X> bound <protein>" titles, X is the ligand.
*Why:* title codes kept bare in 404 of 526 lines; systematic-looking names in 16 of 978 lines whose
ligand has one; Title-case acid names written all lower case 6 of 6. *(code)* *Example:* 9MCS
"with bound OAA"; 9M1S "with bound itaconic acid" (PDB name 2-methylidenebutanedioic acid).

**4.3 Grammar:** "with bound X" (not "X-bound": 95% since 2023), ligand before state ("with bound X,
inward-open state", 85%), the title's order for nanobodies/Fabs ("E6 nanobody", 33 of 35), glued state
labels spaced ("state1" -> "state 1", 79%; not compound codes like "Compound50"). Keep the title's
preposition ("under pmf condition"). For a G-protein partner write "- G<sub>i</sub> complex", not
"in complex with Gi1 hetero trimer" (195 vs 1 since 2020).

**4.4 Never copy depositor strings, codes, species names or a lone letter/number.** "NADH-active-DDM" is
"with bound DDM"; a construct code becomes words ("(del2-25)" -> "N-terminal (2-25) truncated", "(FL)"
-> "full length"; mpstruc: Δ 53, truncated 17, full length 71, "del" codes 0); an antibody is
"in complex with <clone> Fab", never "Mus musculus MAB-18B Fab" (organism names in 0 of 3,860 lines).
*(code)*

**4.5 Identical titles do not mean nothing differs.** When the two structures carry different
compounds, name the related structure's ligand (the paper's code; the PDB compound ID as a flagged last
resort). A bare resolution line ("2.80 Å") is the rare exception: 5 of 126 identical-title pairs,
6 of 3,860 lines since 2020. *(code)* *Replaces* r1's "if only the dataset differs, write just the
resolution", which made bare lines where a ligand differed. *Example:* 23IW names its compound
(LZD505) under 23IV; a bare "2.42 Å" line was wrong.

**4.6 Never drop a component the title names** ("+tRNA" means "with bound tRNA").

**4.7 Fix the head first.** One wrong head costs 5-15 errors: every member's line plus the head's own
fields. Before finishing, check that every entry you write has species, host, resolution and method,
and that no member of the study is left without a line.

---

## 5. Other fields

**5.1 Host ("expressed in"): blank when the protein was made in its own organism** (PDB host = source
species: E. coli in E. coli, yeast in yeast) or purified from its native source. *Why:* blank in 126 of
141 same-species entries since 2015 and 206 of 224 with no PDB host. Exception: human proteins in human
cells are written ("HEK293 cells", 450 of 496). For complexes, take the host of the main membrane
protein. A genus-only PDB host "Spodoptera" is S. frugiperda (6 of 7). *(code)*

**5.2 Resolution with two decimals** ("3.50", 1,091 vs 49 since 2020), the PDB's value.

**5.3 Method:** "x-ray structure" (57 vs 3 "X-ray diffraction structure" since 2023), "cryo-EM structure".

**5.4 Species is the target protein's organism**, never a fusion tag's (BRIL/b562, T4 lysozyme, GFP,
LgBiT) or "synthetic construct". *Why:* matching a chimera's name parts with its source organisms and
skipping tags fixes 48 mpstruc entries and breaks none. *(code)* *Example:* MasR 25IK is Homo sapiens,
although its first source organism (the BRIL part) is E. coli.

---

## 6. Not rules (counts do not support them; do not encode)

- "with bound X" vs "in complex with X": "with bound" by default (since 2023 lines 199 vs 90, names
  86 vs 46), but the title's "in complex with" is sometimes kept; neither is an error to chase.
- "Full name (ABBR)" for ligands (1.8% of ligand phrases), role words ("LZD505 agonist", 9.5%),
  "neutralizing" (1 of 3,860), "local refinement of <protein> ..." (2 vs 27 "..., local refinement").
- "without X" contrast lines (3 vs about 2,994 silent) and stating an absent ligand (16 vs 18).
- Naming the G subtype when the title says only "G protein" (23 named, 17 kept, 44 neither).
- "calcium" vs "Ca<sup>2+</sup>" in a line (125 vs 94); "at pH" vs "pH"; dropping a daughter's nanodisc.
- "S. frugiperda" vs "Spodoptera frugiperda" (2026: 23 vs 24), E. coli strains in host or species
  (kept 3 of 49), hosts or resolutions that only the paper gives (host differs from the PDB in 6.7%).
- Head choice by best resolution, highest ID, G-protein member, most proteins, shortest title or
  the "odd one out" (all below lowest ID, see 2.1).
- A new parent for an already listed receptor or arrestin complex, or a daughter instead of a related
  line for a paper-mate with an extra subunit: mpstruc made these exceptions in r2 (9ZZO, 9UWM, 9UWQ),
  against 95-98% of its own entries (2.5, 2.7).
- MR1-TCR ectodomain crystal structures listed in Immune Receptors: a one-off (81 MR1 entries, none
  listed before; lesson 1.3a stands).
- "Orphan GPRnn class A receptor" naming (16 of 44 GPR parents); "serial synchrotron x-ray structure" /
  "XFEL structure" method lines (about 10 of 39).
- PstSCAB under MFS, ba3 under caa3: single mpstruc choices, not subfamily rules.
- mpstruc typos and study-private notation ("Cagrilitide", "Sphingosine-2-phosphate", "G<sub>0</sub>",
  "MasR1", "aureobasidine", the NTSR1 study's "GDP8s, C1 state" shorthand).
