# Curation lessons for mpstruc

General rules for deciding whether and how a new PDB structure goes into mpstruc, for any curator
(human or AI). Each rule gives a short reason (counts over many mpstruc entries) and a public example.
Examples are PDB/mpstruc entries and are public. Rules are added after each blind round only when the
counts across mpstruc support them; single-round idiosyncrasies are listed at the end as **not rules**.

Started after blind round 1 (r1), revised after rounds 2 (r2) and 3 (r3). Counts come from `data/mpstruc.json`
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
A bioRxiv/medRxiv (10.1101/YYYY.MM.DD...), Research Square or similar preprint DOI means preprint
whatever the journal field says ('bioarchive', 'Preprint archive'): 429 of 430 cached entries with such
a DOI also had a preprint journal name; the one that did not was counted as published by mistake. *(code)*

**1.2 ...but a study is published when any of its entries cites the journal paper.** Before calling a
structure *awaiting paper*, check the study's other PDB entries (same DOI/PubMed, or a near-identical
citation title, released within a year). If one cites the journal paper, judge every structure of the
study on membrane content as usual. Compare titles on their specific words: 'cryo-EM structure of human
X bound ...' shares half its words with many unrelated papers. *(code)*
*Why:* with such a published sister entry, 13 of 20 preprint/TBP-cited entries were listed; without
one, 16 of 6,305. *Example:* 9HUE and 9HUF cite the GlyT2 bioRxiv preprint, 9HUG the Nat Commun paper;
mpstruc lists 9HUE/9HUF as related lines under 9HUG.

**1.3 The model must contain a membrane-crossing part, or be a part-map of a study that has one.**
- (a) Every TM segment is absent from the construct (ectodomain, ATD/NTD or VFT expressed alone,
  cytosolic domain, TM-deleted construct): exclude, even when the study is listed. *(NO_TM_IN_CONSTRUCT
  without a TM-resolved mate: 0 of 955 listed in the Apr-Sep 2025 pool.)*
- (b) **Study part-maps** are listed with their study, as related lines under its head, when a
  published structure of the same paper has its TM part resolved and is included, and either
  - the TM protein was in the sample but its TM part is not modelled (local or focused refinement of
    the NTD/LBD, the F1/stalk map of an intact ATP synthase, a disordered TM), or
  - every protein in the map is also in that TM-resolved mate (a G-protein-only local refinement of a
    receptor-G protein complex, the F1 head of a map that also has Fo).
  Include it at no more confidence than the mate (0.6 at most). It is never a reason to include on its
  own: no included TM-resolved mate means exclude. *(code: study_part_rescue)*
  *Why:* studies released 2023-2025 that mpstruc lists, with a listed TM-resolved member: such maps are
  listed 45 of 48 (unmodelled-TM maps 36 of 40, G-protein-only subsets 17 of 17); when the TM-resolved
  mate is not listed, 0 of 17 (they share its backlog fate). The old rule "exclude a G-protein-only or
  soluble map by default" counted unlisted (backlog) mates in its denominator and was wrong: r3 lost 4
  listed G-protein maps to it.
- (c) A soluble sector whose subunits are in no TM-resolved map of the study stays excluded.
*Examples:* the MOR-G<sub>i</sub> G-protein local maps 9ODH/9ODI are lines under 9ODE; the F-ATP
synthase state maps 9VKP-9VKR (TM not modelled) are listed with the c-ring map 9VKS. Not listed: the
V/A-ATPase V1 maps (9U6F and siblings; V1 subunits are not in the Vo map 9U6G).

**1.4 Old precedent is not current practice.** Soluble rotary-ATPase parts listed in 2009-2015
entries do not mean a soluble sector is listed today (10 recent V/A V1 maps were not), and one 2021
flagellar LP-ring entry does not make every flagellar ring listable (see 1.6).

**1.5 Judge each structure of a study on its own proteins.** A study-level call carries over to a
sibling only if the sibling has the same membrane proteins with the same TM content. Maps with a
different subunit set (soluble sector, G-protein-only local map, ring or rod of a machine) are judged
separately, by 1.3: a part-map comes along only under 1.3(b). *Why:* one wrong call copied to the whole study made 20 of 28 LLM false positives in r1
and 13 of 27 in r2.

**1.6 Sub-assemblies of membrane machines.** A ring, rod, hook, C-ring or periplasmic scaffold of a
flagellar, secretion or pilus machine is listed only when the same study also has a map with a
resolved TM part (stator, export apparatus, intact motor in the membrane); the soluble maps then are
related lines of that map (1.3c). If no map of the study has a resolved TM helix or membrane barrel,
exclude the whole study. A lipoprotein anchor is not a TM part.
*Why:* flagellar ring/rod/hook/C-ring maps released 2019-2025 with no TM component: 5 of 36 listed
(two studies); TM-containing stator/export/intact-motor maps: 15 of 34 (the usual backlog rate).
*Example:* the V. cholerae flagellar LP/H/T-ring and rod-hook maps of r2 (no resolved TM) are not listed.

**1.7 No live UniProt entry: judge that chain itself.** If a chain has no UniProt entry (deleted, or
not mapped yet), "UniProt lists no TM" means nothing for it, even when its partners (G protein, Fab,
nanobody) do have entries. Count hydrophobic helices in that chain's sequence or model: a published
structure with 3 or more predicted TM helices in such a chain is a membrane protein (then apply 1.1
and 1.9). Consensus or designed versions of a receptor family mpstruc lists count like the natural
ones (every olfactory-receptor structure before 2026: 13 of 13 listed). *(code: floored at 0.5,
review; judged per chain since r3, which on r1-r3 flags no non-membrane structure once rRNA chains with
modified bases are recognised as RNA.)*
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
**1.12 Viral envelope and spike glycoproteins are not listed**, nor virions, virus-like particles or
their receptor-bound complexes, even with the TM anchor modelled. Viral ion channels (influenza M2,
BM2) and viral GPCRs, transporters or enzymes are listed. A complex that also holds a host membrane
protein with a resolved TM is judged on that protein. *(code: capped at 0.2 when every UniProt protein
with the Transmembrane keyword is a viral envelope protein, KW-0261.)*
*Why:* such structures, Apr-Sep 2025 pool 0 of 285 listed (0 of 15 at likelihood >= 0.41); r1-r3 truth
0 of 68; all cached entries since 2015, 21 of 820 (2018-2020 spike/HA entries). An alphavirus
polyprotein also carries the ion-channel keyword (its 6K part): 0 of 59 listed, so that is no exception.
*Example:* the Semliki Forest virus E1/E2 trimer with an ApoER2 domain (9RBR) is not listed.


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

**2.3 Choose the head among all the study's structures you list, by 2.1, and only those.** A soluble
domain or partner that is not listed can never head the study (r1: one excluded V1 map made 10 masters
wrong). Part-maps you list under 1.3(b) count as members, and TM resolution is not a head criterion:
never prefer a member because it is "the only TM-resolved one" or a TMD map. A focused, local or
sub-part map (c-ring, F1, stalk, NTD/LBD/TMD) rarely heads when an intact-complex map exists (5 of 36
studies since 2020). *Example:* the intact F-ATP synthase map 9VKP heads its study, not the c-ring map
9VKS (r3: 8 LLM errors from the "TM-resolved head" choice).

**2.4 Group a paper's structures by protein, not by paper.** Each protein in a paper (no shared
membrane UniProt) gets its own entry; structures of the same protein are its related lines.
*Why:* a structure sharing no core UniProt with the paper's other entries gets its own entry 322 times
vs 131 as a related line (71%); a structure of the same protein in the same paper is a related line
4,223 times vs 74 own entries (98%). *Example:* FKS2 9WZT is its own parent beside FKS1 9WY1.
Paralogs of one paper get their own entries about 4 times in 5 (since 2020: together 228 vs 734).
**Orthologues** of one protein in one paper (pig and rabbit RyR1; human and rat) are a coin flip
(together 98 vs 108 since 2020): decide by this rule but name the other choice and keep the
placement confidence at or below 0.55.

**2.5 Structures linked through shared subunits form one study under one head.** A related line always
hangs under a parent or daughter, never under another related line (4 of 6,222). A paper-mate that adds
a subunit to the head's protein is a related line under the head, even when that exact complex already
has its own entry (48 vs 2). *Example:* 9M7U (SLAH1 + tRNA) shares SLAH1 with 9M7S (SLAH1 + SLAH3),
which shares SLAH3 with the head 9M7R: all three are one study under 9M7R. *(code)*
- A structure whose PDB entry has **no paper linked yet**, from the same first and last depositor, of
  the same protein and released within a week of a cited study, belongs to that study (7,254 vs 58
  pairs, 99%). Two structures that cite *different* papers stay apart even when the depositors match
  (2 vs 12). *(code: batch_paper_keys)* *Example:* the uncited MOR maps 9ODM/9ODN are lines under 9ODE.
- A structure with **no UniProt mapping** in a paper whose other structures form one study is a line
  of that study when its title names the same protein (17 vs 6 per structure); give it its own entry
  only when the title names another organism or a designed variant. *(code: join_unmapped)*
  *Example:* "pentameric Nanchung" 9NVS (no UniProt mapping) is a line under 9NVN.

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
daughter of the R. rubrum LH1-RC 7EQD in Light-Harvesting+Reaction Center Complexes. For subsets, supersets and overlaps of
*other* papers' entries see 2.15.

**2.9 A photosystem solved with its LHC antenna goes in "Photosystem+Light-Harvesting Complex
Supercomplex"** (listed parents with both: 12 there vs 5 in Photosystems; photosystems without LHC are
in Photosystems 50 vs 7). *(code)* *Example:* PSI-LHCI 9LUU.

**2.10 Several parents of the same protein: keep the one with the most structures** (69 of 93). The
subfamily follows the parent chosen. Name the runner-up when it is close. Some choices are not
learnable (SERT 9PNS under 6DZW rather than 5I6X). If the PDB's UniProt species disagrees with the
paper's construct (the title or abstract says human), follow the paper for species and parent, and say so.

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

**2.13 A paper never gets two entries under the same parent** (1,396 of 1,401 papers since 2020). If
two proteins of one paper both map to one existing parent (a paralog filed there earlier, e.g. Cx50
under a Cx46 parent), make ONE daughter with one head (2.1) and put the other protein's structures
under it as related lines. *(code: merge_same_parent)* *Example:* the sheep connexin-46/-50 study is one
daughter of 6MHQ (headed by 9Z9B), not two.

**2.14 "Novel Membrane Proteins" is for proteins of unknown function** (15 parents since 2020, none
named as an enzyme). A protein with a known reaction goes to its enzyme subfamily (TMEM164, a lipid
acyltransferase, 9LW1). For a complex that shares only one auxiliary subunit with a listed complex
of another function, check the catalytic subunits' family before inheriting its subfamily.

**2.15 Partial protein match: decide by how the protein sets relate.** When a structure shares some, but
not all, of its membrane proteins with listed entries (no entry has exactly its proteins, 2.7) and no
paper links it to one (2.6), take the parent most of those entries hang under and compare the structure
with **the entries under that parent only** *(code: `placement_rules.json`, re-counted weekly,
guard-checked)*:
- **subset** (a subcomplex of a listed complex), when the shared proteins include the parent's own
  protein: daughter of that parent. *Why:* official 2020+ entries in this case 29 of 34 daughters, 28 of
  34 under that parent (confidence 0.82). *Example:* MC3R-G<sub>s</sub> 9K3F is a daughter of 8IOC.
- **superset** (the parent's protein plus a new subunit or partner): **no default**. 49 of 72 were
  daughters, but only 43 of 72 (60% is the bar; 59.7%) under the parent the rule would name, and 23
  became new parents.
- **overlap** (two complexes that share a subunit, neither containing the other): no default. *Why:*
  44 daughters vs 43 parents of 87.
- **unanchored**: the overlap runs only through a chain the parent does not hold itself, or through a G
  protein, arrestin or antibody (amyloid-beta fibrils vs an FPR2 entry with an amyloid-beta ligand; a
  receptor-G<sub>i</sub> complex vs another receptor's G<sub>i</sub> complex): never a default. *Why:*
  daughter under that parent 9 of 21.
*How this was corrected (Dec 2026):* the first version measured the relation against any earlier entry and
named the plurality parent, so the two could come from different entries (Abeta fibrils became
"subcomplexes" of FPR2, mosquito OPN3-G<sub>i</sub> a daughter of the mu-opioid receptor), and it switched
superset on although its output (daughter under the named parent) was right only 53% of the time.
*Backtest (2025 releases; these years are also counted in the table, so it is not out-of-sample):* the
subcomplex default was right per structure 6 of 7 (the first version: subcomplex 7 of 13, supercomplex
5 of 11). On the learning dataset's held-out weeks the rule fires on no structure, so there is no
held-out evidence for or against it yet.

---

## 3. Entry names

**3.1 Name a new protein by the short name its PDB title or paper uses, plus a class noun**, with a
common alias in brackets: "glycine transporter 2 (GlyT2)", "Kir7.1 Inward-Rectifier Potassium Channel",
"NCC sodium-chloride cotransporter". Put the HGNC/UniProt gene symbol first only when the title itself
uses it, and never leave a bare acronym ("NCC with bound ..." is wrong). *Why:* with the gene in the
title, mpstruc's name has it 201 of 209 times; without, 111 of 684. When title and PDB entity name
disagree, mpstruc's name is closer to the title 298 vs 172. *Example:* 9YGZ "Green cone opsin (GCO)",
not "OPN1MW Medium-wave-sensitive opsin 1".
Never write "GENE Official-UniProt-name", and never copy a **systematic** entity name ("... subfamily
K member 6", "Probable ...", "Putative ...", "Transmembrane protein 164", "... domain-containing
protein"): mpstruc rewrote such names 71 of 72 times. Use the title's short name (TWIK-2, V1aR,
TMEM164, GPR75) with a class noun, and the gene as an alias in brackets. *(code)*
*Example:* 9E94 is "Two-Pore Domain Potassium Channel K<sub>2P</sub>6.1 (TWIK-2; KCNK6)", not "KCNK6
Potassium channel subfamily K member 6"; 9XB1 "Vasopressin receptor 1a (V1aR)".

**3.2 Never name a complex by listing its chains** when the title names the complex
("PstSCAB phosphate transporter", not "PstA / PstC").

**3.3 For a daughter, start with the parent's protein name exactly as mpstruc writes it** (its protein
base, without the parent's own conditions), then this structure's conditions (86% of daughters since
2020; 2024-25: 291 of 384 start with the parent's base). For a new parent copy the title's protein
phrase in the title's order. Add no state, class noun or alias that neither the title nor mpstruc's
sibling names give ("ligand-free state (opsin)", "homomeric channel"), and no species or tissue word
inside the name ("pig RyR1", "Cerebellar ..."). For a new parent in a covered subfamily, copy the
subfamily's naming pattern ("AQP3 aquaporin water channel", "Photosystem I-LHCI dimer supercomplex").
A name is never condition-only.

**3.4 The name carries every condition the head's PDB title states**, copied as the title writes it:
ligand (under the title's code), partner, domain or construct, state (any "<adjective> state", 74%
kept), setting, and descriptive phrases ("spermine-blocked", "<X>-activated": kept 17, rewritten as
"with bound X" 0; nanodisc singular/plural as the title: 147 of 197). Change only markup, method words
and the connective "with bound". *Example:* 9PR5 "Kir7.1 ..., extended state".
- A state named with a word outside the automation's own list is kept as the title writes it:
  a hyphenated qualifier ("one-flash state", "cold-open state", "E2-AlF state": 70 of 73 names and
  lines of 2020+ papers) or a one-word "-ed" / "-al" qualifier, "dark" or "ground" ("extended state",
  "gated state", "rotational state 2": 86 of 96). Not "<ligand>-bound state" (write "with bound X"),
  a compound holding a protein or mutation code, or any other single word (139 of 273). *(code)*
- Keep the title's **state noun**: "<adj> conformation" stays "conformation" (240 vs 19 "state" since
  2018), "<adj> form" stays "form" (98 vs 1). *(code)* *Example:* 9OL4 "... open conformation".
- Keep **"class N"** (11 of 11 names; 94 of 102 lines). *(code)*
- Copy a **membrane-mimetic phrase** as written, qualifier and number included, after "in"
  ("in MSP2N2 lipid nanodisc"; qualifier kept 53 of 75, number 55 of 75). *(code)* *Example:* 9SMK.
- A title compound "Protein-Partner" or "Protein/Partner" means "in complex with Partner" (partner
  named 27 of 29), never "with bound Partner".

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
Na<sup>+</sup>, F<sub>1</sub>F<sub>o</sub>, ba<sub>3</sub>, K<sub>2P</sub>n.m (10 vs 2; "K<sub>2P</sub>6.1"). mpstruc is 95-100% consistent on these
(G-α subtypes 393 of 406, Greek+digit before "adrenergic" 46 of 46, ions 504 of 504). Leave "β2 subunit"
plain (53 of 60) and do not add markup to Q10 or Vo by rule.

---
**3.8 A nucleotide state given as an adjective is copied as the adjective:** "GTP-bound", "GDP-bound",
"GTP-unbound", "nucleotide free", never turned into "with bound GTP" (G-nucleotides since 2015: "X-bound"
7, "with bound GTP/GDP" 0; "nucleotide-free" titles keep it 11 of 14). "with bound X" stays the default
for drugs and substrates; for ATP/ADP the two forms are close (49 vs 38), so follow the title. *(code)*
*Example:* 9ODE "μ-opioid receptor-G<sub>i</sub> complex with bound lofentanil, nucleotide free".

Lessons 3.9-3.14 were learned from the differences between the automation's drafts and official
mpstruc (learning dataset train split and blind rounds r1-r3; `python -m mpstruc.naming`,
reports/learning_naming.md). Counts are official entries of 2020+ papers whose PDB title shows the
trigger, without the guard sample, the blind test split and the held-out weeks; they are re-counted
on every new official copy into naming_rules.json, and a rule changes on/off only when the
listing_eval guard is not worse.

**3.9 A family written in lower case keeps it.** A daughter copies its family's name with the
family's own first letter when most of the family is written that way ("gastric H<sup>+</sup>,K<sup>+</sup>-ATPase
with bound YK01", "lipoprotein outer membrane localization (Lol) protein LolCDE ..."). *Why:* daughters
of families whose usual name starts in lower case: with lower case kept once at least 60% of the
family's names start in lower case, 100 of 117 come out in the right case; capitalising always gets
26 of 117 right. Mixed families (the glucagon receptor family, about half and half) stay capitalised. *(code)*

**3.10 Name calmodulin when the title does, as the title spells it** ("KCNQ2 rectifier K<sup>+</sup>
channel in complex with CaM and QO-58" for a "KCNQ2-CaM" title): 15 of 15 such official names name it.
Not again when the family name already says it ("... (SK) channel calmodulin complex"). *(code)*

**3.11 An antibody the title names with its clone is named** when it is not a routine helper (3.5)
and there is no G protein or arrestin: "in complex with nanobody Nb10", "in complex with Fab25".
*Why:* titles naming an antibody without a helper or G protein: named 53 of 80; with the clone code
the automation recognises, 10 of 12. Megabodies stay out (4 of 10, section 6). *(code)*

**3.12 Nanodisc in the title's number:** a title that says "nanodisc" gives "in nanodisc" (42 of 51
official names), "nanodiscs" stays plural (3.4). *(code)* *Example:* 9PXN "HCN1 hyperpolarization-activated
channel in nanodisc, apo state".

**3.13 A local / focused refinement or consensus map stays at the end of the name** (", local
refinement", ", focused refinement"): titles with local/focused refinement 9 of 10, consensus 6 of 8.
*(code, but switched off: too few cases. A rule needs 15 cases and a 95% lower bound of at least 50%;
9 of 10 gives 0.60 but n is 10, 6 of 8 gives 0.41. It switches on by itself, guard-checked in the weekly
run, once enough official cases accumulate.)* *Examples:* 9PPQ "μ-opioid receptor, with bound 0505, local refinement"; 9S3O "..., focused refinement".

**3.14 Keep the ligand's role when the title puts it right before the ligand** ("with bound agonist
SIM1", "with bound antagonist S5A1", "inverse agonist compound 15"): 46 of 67 official names that name
such a ligand keep the role. Drop "small molecule" ("small molecule agonist SIM1" -> "agonist SIM1").
A role written after the ligand ("LZD505 agonist") stays a not-rule (section 6). *(code)*

Also fixed while learning (bugs, not conventions): a family name with a plain "-Gq"/"-Gi" complex
("2-oxoglutarate receptor 1 (OXGR1)-Gq complex ...") now loses its condition like "- G<sub>q</sub>"
does (the draft read "...-G<sub>q</sub> complex - G<sub>q</sub> complex"), and a G protein the title
names ("Go heterotrimer") is never taken as the name of a bound compound.


## 4. Related lines

**4.1 Write only what sets the structure apart from the entry it hangs under.** Do not repeat the
membrane mimetic, the G protein or a named antibody of the entry name; name a G protein only when it
differs from the entry's. *Why:* a shared nanodisc is repeated in 37 of 164 lines; under entries with
a G protein in the name, 271 lines name none, 29 repeat it, 61 name a different one. *(code)*
**But keep** pH, open/closed state and detergent words when the title gives them: mpstruc repeats them
(pH 15 of 24, open/closed 37 of 40, detergent 56 of 72).
Never repeat the entry's own protein name, its oligomer or construct word when the head shares it
(pentameric, homomeric, TMD), a partner or tool antibody the head also has, sample words (native,
bovine) or a setting every structure of the study shares (a related title holding the entry name's
first word omits it 773 times vs 59; a token the head's title shares appears in 13.5% of lines, one
only the related title has in 56%). Check: delete each word of your line that is also in the entry
name; what remains is the line. Whether to repeat a ligand the head also has is a coin flip (71 vs 116
omitted, close per study type), so follow the title. *(code)* *Example:* under rhodopsin 9NNZ, 9NYX is
"dark state" and 9NOZ "photoactivated", not "native bovine rhodopsin, Mb7, dark state".

**4.2 Copy the ligand as the title writes it** (OAA, 2-OG, Glu, α-KG, AZ-GS, itaconic acid): no
"Full name (ABBR)", never a chemical-dictionary or IUPAC name, and common chemical words in lower case
("succinic acid", never "succinic Acid"). In "<X> bound <protein>" titles, X is the ligand.
The title's spelling wins even when it differs slightly from the PDB name (variant spelling, a typo, a
code without its "-b" suffix: title spelling 21 vs PDB name 2), the code goes alone ("RGLS4326", not
"anti-miR 17 oligonucleotide RGLS4326"), and a word from an all-caps title is written in normal case
("bixafen", 6 of 6). Write "vanadate" for the title's VO4 (14 vs 2; PO4 does not follow: PO<sub>4</sub>
3 of 3). *(code)* *Example:* 9L0S "with bound vanadate"; 9VVO "with bound YK01" (PDB: YK01-b).
*Why:* title codes kept bare in 404 of 526 lines; systematic-looking names in 16 of 978 lines whose
ligand has one; Title-case acid names written all lower case 6 of 6. *(code)* *Example:* 9MCS
"with bound OAA"; 9M1S "with bound itaconic acid" (PDB name 2-methylidenebutanedioic acid).

**4.3 Grammar:** "with bound X" (not "X-bound": 95% since 2023), ligand before state ("with bound X,
inward-open state", 85%), the title's order for nanobodies/Fabs ("E6 nanobody", 33 of 35), glued state
labels spaced ("state1" -> "state 1", 79%; not compound codes like "Compound50"). Keep the title's
preposition ("under pmf condition"). For a G-protein partner write "- G<sub>i</sub> complex", not
"in complex with Gi1 hetero trimer" (195 vs 1 since 2020). Join two ligands with "and", three as
"X, Y and Z", even when the title uses commas (after "with bound": "A and B" 107 vs "A, B" 8). Write
temperatures as "37ºC", never "degrees Celsius" (16 vs 0).

**4.4 Never copy depositor strings, codes, species names or a lone letter/number.** "NADH-active-DDM" is
"with bound DDM"; a construct code becomes words ("(del2-25)" -> "N-terminal (2-25) truncated", "(FL)"
-> "full length"; mpstruc: Δ 53, truncated 17, full length 71, "del" codes 0); an antibody is
"in complex with <clone> Fab", never "Mus musculus MAB-18B Fab" (organism names in 0 of 3,860 lines).
Never use a database description ("Mix of ... gamma subunits", "Uncharacterized protein") or a
slash-joined depositor code ("MOR/Gi/Lofentanil") as line text: use the title's own phrase for
partners ("3 TARPs and 1 CNIH"). A line is a phrase in sentence case (a word capitalised only because
the title is in Title Case or ALL CAPS is lower case: 57 of 64), never a single bare word other than an
oligomer or "X-bound" word (64 of 4,060 one-word lines): keep the title's connective ("with bound EGTA",
"in MSP2N2 lipid nanodisc"). *(code)*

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
**5.1a A PDB host that names no species is the cells it stands for.** "Mammalian expression vector
...-pcDNA3.1" and "Mammalia" are HEK293 cells (13 of 15 papers since 2020); "Baculovirus expression
vector pFastBac1", "Insect cell expression vector" and "Spodoptera aff. frugiperda" are S. frugiperda
(27 of 32). A kind is used once it has at least 5 papers with 60% one organism ("Eukaryota": 3 papers
so far, left as the PDB writes it). Learned and refreshed in field_rules.json. *(code)*

**5.2 Resolution with two decimals** ("3.50", 1,091 vs 49 since 2020), the PDB's value. NMR entries say
"NMR structure" in that field (29 of 36 since 2020, 35 ignoring case); the site keeps the draft's
resolution numeric, so the draft leaves it blank and the site handles NMR.

**5.3 Method:** "x-ray structure" (57 vs 3 "X-ray diffraction structure" since 2023), "cryo-EM structure".

**5.4 Species is the target protein's organism**, never a fusion carrier's (BRIL/b562, T4 lysozyme, GFP,
LgBiT, and any soluble enzyme or fluorescent protein fused into the membrane protein: a xylanase,
sialidase, endoglucanase) or "synthetic construct". Take species and host from the structure's own PDB
entry, never from the master you file it under (the PDB is right 95% of the time when they differ). *Why:* matching a chimera's name parts with its source organisms and
skipping tags fixes 48 mpstruc entries and breaks none. *(code)* Carriers recognised from UniProt (a soluble protein fused to a TM one) fix 15 more and break 0 of 334
multi-organism entities. *Example:* MasR 25IK is Homo sapiens, although its first source organism (the
BRIL part) is E. coli; GPR139 9M42 is Homo sapiens, not the xylanase's Niallia circulans.

**5.5 Bibliography as PubMed writes it.** Curators copy the paper's PubMed record, not the PDB's
citation: the NLM journal abbreviation ("Proc Natl Acad Sci U S A", "Nat Struct Mol Biol", "EMBO J";
the PDB's "Proc.Natl.Acad.Sci.USA" matched 582 of 870 papers since 2023, PubMed's 870), PubMed's issue
(the PDB gives none; PubMed matched 754 of 759, the rest are "Pt 2"-style issues written as "2", 5 of 5),
pages ("157-167.e5", 667 vs 644 of 694), volume, year, author list with accents (857 vs 723) and title.
In titles PubMed's sub/superscript marks are dropped: "K(+)" -> "K+", "PIP(2)" -> "PIP2", "Na(V)1.5" ->
"NaV1.5", "A(2A)" -> "A2A" (dropped in 104 of 109 such marks, kept in none; the other titles
differ in other ways); a roman numeral stays ("Fe(II)", 1 of 2 dropped: too few to change).
With no PubMed ID in the PDB yet, look the DOI up in PubMed; with no PubMed record at all, map the PDB's
journal abbreviation with the learned table (28 journals). Curators leave volume, issue and pages blank
when the paper is online-only so far (pages blank for 123 papers where the PDB or PubMed has some): a
filled field there is not an error to chase. *(code: field_rules.py, refreshed with a guard)*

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
- Shared-subunit splits against 2.5: the TRPC5 homomer beside the TRPC1/TRPC5 heteromer (about 1 in 30
  such cases) and GluA2/4 vs GluA1/4 (overlapping sets: one study 207 vs 39). The SK2+SK4 paralogs
  kept in one study against 2.4 (paralogs together 1 in 5). Do not re-split or re-group for these.
- Superset partial matches (the parent's protein plus a partner) as a default daughter: 43 of 72 under
  the parent the rule would name (59.7%, below the 60% bar), 23 new parents (2.15). And no default from
  an overlap through a ligand peptide, G protein, arrestin or antibody only (9 of 21 under that parent).
- SPFH oligomers without a TM (Erlin1/2 listed in r3, HflK/C unlisted in r1) and archaellum or pilus
  filaments (PDB archaellum filaments 1 of 10 listed, "flagellar filament" titles 0 of 46): include
  only below the threshold, i.e. exclude with the reason stated (1.11).
- Head of a new study by "control/DMSO", wild type, composite map or "gated state": none beats the
  lowest ID over 1,459 studies (2.1, 2.2 stand; about 29% of heads stay unpredictable).
- A learned head model (softmax over a study's members: apo / ligand title, lowest / highest ID, ID
  position, best resolution, resolution gap, focused map, G protein, wild type, mutant, shortest title,
  title overlap with the paper, first / last deposit), fitted on 1,407 official studies of 2020+ papers
  (guard and held-out structures left out), 5-fold by study: 71.5% vs 70.6% for rule 2.1 (72 studies won,
  60 lost; not significant). Head choice is still the largest placement error (about 60% of the 2025
  backtest's wrong placements); do not replace 2.1 without a signal outside the PDB entry.
- "Awaiting a paper" structures listed anyway (blind r1-r3: 12 of 102 with membrane likelihood >= 0.41,
  vs 279 of 485 published ones): 1.1 stands; 9WFO-like exceptions are not a rule.
- Paper-only details: mutations named only in the PDB entity record (1 of 10), miniG<sub>x</sub> when
  the title says G<sub>x</sub> (4 of 36), adding "state" after a bare title state word (18 add vs 55
  keep), "full length" in names (24 vs 24), naming a megabody (4 of 10), tissue words (17 of 31),
  bare chelators (7 vs 9).
- Host minority conventions: host from a recombinant partner of a native protein (6 vs 7), blank host
  for human-in-human (14 vs 346 written), host written for yeast-in-yeast (10 vs 93 blank).
- mpstruc ID typos: a line whose PDB entry is unrelated to its study (9ZRT, a Shigella IpaD-Fab entry,
  listed as "KCa3.1_II, with bound SKA31"; the same paper's 9ZPT has that title; 7W14, a Coxsackievirus
  entry under FtsH-HflKC) is a data error: report it, do not learn from it.
- Renamed taxa in species: the PDB's current name vs the older one ("Thermosynechococcus vestitus" /
  "elongatus" 5 vs 7, "Cereibacter" / "Rhodobacter sphaeroides" 5 vs 3, "Thermochaetoides thermophila" /
  "Chaetomium thermophilum" 2 vs 7, "Salmonella enterica" / "typhimurium" 11 vs 3 entries since 2020): curators
  use both and recent entries lean to the PDB's name; keep the PDB's.
- E. coli made in E. coli written as host (7 vs 126 blank since 2020; 5.1 stands), an "XFEL structure"
  method line from the PDB's diffraction source (2024+: 1 XFEL vs 3 "x-ray structure").
- mpstruc typos and study-private notation ("Cagrilitide", "Sphingosine-2-phosphate", "G<sub>0</sub>",
  "MasR1", "aureobasidine", the NTSR1 study's "GDP8s, C1 state" shorthand).
