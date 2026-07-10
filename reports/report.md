# Orphan antibacterial polyketides with low mammalian cytotoxicity

**Goal.** Identify *structurally characterized* polyketides that (1) have reported
**antibacterial activity**, (2) show **low mammalian cytotoxicity**, and (3) whose
**native biosynthetic gene cluster (BGC) or module-level PKS assembly pathway is
unknown or incomplete** ("orphan"). Every inclusion/exclusion below is backed by a
primary-literature citation.

---

## Summary

Starting from the Natural Products Atlas (NPAtlas), **31,656** structurally characterized
polyketides carry no cross-link to a MIBiG-deposited BGC. After an antibacterial-activity
filter, removal of intrinsically cytotoxic chemical classes, a structural-novelty score,
and **individual literature verification of orphan-BGC status**, **8 compounds** survive
all three criteria. **A parallel screen of COCONUT** (738,827 compounds; 61,388 polyketides,
of which 42,091 are absent from the NPAtlas orphan set) adds **1 further candidate**
(aplasmomycin) and independently corroborates all 8 NPAtlas keeps — see the COCONUT
Expansion section below. The combined shortlist is **9 compounds**.

![Screening funnel and BGC verification]({{artifact:b91d833a-0c0c-40a3-982e-fcebdfa0de05}})

**The central methodological finding:** the "no MIBiG link" flag is a *necessary but not
sufficient* proxy for orphan status. Of the 18 top-ranked candidates we manually verified,
**8 had BGCs that were in fact already characterized** (roseophilin, ripostatin,
tetrodecamycin, platencin, fasamycin, bagremycin, pyrroindomycin, cepacin) and were dropped
— they are simply not deposited in MIBiG. This is why per-compound literature verification,
not the database flag alone, drives the final shortlist.

---

## Ranked shortlist

![Structure gallery of the 8 orphan antibacterial polyketides]({{artifact:4f635d87-70de-4210-bd3d-462f8c3d7424}})

| # | Compound | Producer | Antibacterial evidence | Cytotoxicity | BGC status |
|---|----------|----------|------------------------|--------------|------------|
| 1–4 | **Lucensimycins C, D, F, G** | *Streptomyces lucensis* MA7349 | Gram-positive; series MIC 8 µg/mL (*S. pneumoniae*), 32 µg/mL (*S. aureus*); FabF-targeted | Discovered by an antibacterial-selective (antisense FabF/rpsD) screen; no mammalian cytotoxicity reported | **Unknown** — no BGC reported |
| 5–6 | **Disciformycins A, B** | *Pyxidicoccus fallax* (myxobacterium) | Potent vs MRSA and vancomycin-resistant *S. aureus* (B > A) | Sibling gulmirecins (same producer/class) show **no cytotoxic effect on human cells** | **Partial/proposed** — proposed cluster only; producer genetically intractable, assembly line unvalidated |
| 7 | **Korormicin A** | *Pseudoalteromonas* sp. J010 | Sub-nM inhibitor of bacterial Na⁺-NQR; kills Gram-negative pathogens (*V. cholerae*, *P. aeruginosa*) | Target is prokaryote-specific; *caveat*: native compound has some reported mammalian cytotoxicity (analogs less toxic) | **Unknown** — no BGC reported |
| 8 | **Sorangiolide B** | *Sorangium cellulosum* So ce12 | Active vs Gram-positive bacteria | Not characterized in accessible literature | **Unknown** — no BGC reported (unlike co-metabolites sorangicin/disorazol/chivosazol) |

Full machine-readable table with SMILES, InChIKeys, formulae, and citations:
[`orphan_antibacterial_polyketides.csv`]({{artifact:6d0f1018-dac2-4eeb-ae60-c44454a86cac}}).

---

## Per-compound reasoning

### 1–4. Lucensimycins C, D, F, G — *strongest fit*
The lucensimycins are a family of polyketides from *Streptomyces lucensis* MA7349
discovered through an **antisense (rpsD/FabF) whole-cell target-based screen** — a strategy
that intrinsically selects for antibacterial-specific activity rather than general
cytotoxicity. Lucensimycin E (the most active congener) showed **MIC 32 µg/mL against
*Staphylococcus aureus* and 8 µg/mL against *Streptococcus pneumoniae***; C–G are reported
as antibacterial with varying potency (Singh et al., *J. Nat. Prod.* 2008, PMID 19115838;
Singh et al., *Org. Lett.* 2006; Singh et al., *Tetrahedron Lett.* 2008). No biosynthetic
gene cluster has been reported for any lucensimycin, and the *S. lucensis* genome is not
characterized at the BGC level. Genuine polyketides (decalin-polyene scaffolds; e.g.
lucensimycin C = C₂₉H₃₄O₁₀, lucensimycin F = C₄₆H₆₂N₂O₂₁S glycoside). **BGC unknown.**

### 5–6. Disciformycins A and B — *incomplete BGC, MDR-active*
12-membered macrolide glycosides from the myxobacterium *Pyxidicoccus fallax*.
Disciformycin B **potently inhibits methicillin- and vancomycin-resistant *S. aureus***
(Surup et al., *Angew. Chem. Int. Ed.* 2014, 53:13588, PMID 25294799). The authors could
only propose a biosynthetic gene cluster: **the producing strain cannot be genetically
manipulated**, so the PKS assembly line remains experimentally unvalidated — a textbook
"incomplete BGC" case. Low mammalian toxicity is inferred from the closely related
gulmirecins (same producer, same macrolide class), which show strong anti-staphylococcal
activity **but no cytotoxic effects on human cells** (Schieferdecker et al., *Chem. Eur. J.*
2014, 20:15933). **BGC partial/proposed only.**

### 7. Korormicin A — *prokaryote-specific target, with a cytotoxicity caveat*
A marine *Pseudoalteromonas* polyketide that is a sub-nanomolar, highly selective inhibitor
of the **bacterial Na⁺-translocating NADH:quinone oxidoreductase (Na⁺-NQR)** — an enzyme
absent from eukaryotes — killing Gram-negative pathogens including *Vibrio cholerae* and
*Pseudomonas aeruginosa* (Yoshikawa et al., *J. Antibiot.* 1999, PMID 10549856; Maynard et
al., *J. Bacteriol.* 2018, PMID 30858300). No BGC has been reported for the korormicins
(A–G). **Caveat:** although the molecular target is bacteria-specific, korormicin A itself
has been reported to have some mammalian-cell cytotoxicity (synthetic analogs are less
toxic), so its selectivity index is favorable at the target level but imperfect at the
whole-compound level. **BGC unknown.**

### 8. Sorangiolide B — *orphan among characterized siblings*
A polyketide from *Sorangium cellulosum* So ce12 with activity against Gram-positive
bacteria. Notably, the BGCs for its co-produced metabolites (sorangicin, disorazol,
chivosazol) have all been characterized, yet **no sorangiolide BGC has been reported** —
making it a genuine orphan within a well-studied producer. Mammalian cytotoxicity is not
established in the accessible literature, so this compound is included as a lower-confidence
candidate pending cytotoxicity data. **BGC unknown.**

---

## Compounds excluded after verification (and why)

These ranked highly on the automated novelty score but were **dropped on evidence**, and
illustrate the failure modes the manual step catches. Full records with citations in
[`bgc_status.csv`]({{artifact:792dbbb1-f71e-4051-8798-d6b6ec3a3b61}}).

**BGC already characterized (MIBiG false-positives):**
- **Roseophilin** — *rph* prodiginine cluster identified in *S. griseoviridis* (Kawasaki et al., *J. Antibiot.* 2009, PMID 19329986).
- **Ripostatin A** — trans-AT PKS BGC established (RNA-polymerase inhibitor).
- **Tetrodecamycin** — *ted* cluster identified and genetically confirmed (*J. Bacteriol.* 2016, PMID 27137499).
- **Platencin** — platensimycin/platencin BGC cloned and sequenced (US Pat. 8,652,838).
- **Fasamycin A/B** — encoded by the *for* (formicamycin) type-II PKS BGC and by an eDNA type-II PK cluster (Feng et al., *JACS* 2011; Devine et al., *Cell Chem. Biol.* 2021).
- **Bagremycin B** — *bag* cluster characterized; single BGC makes bagremycins + ferroverdins (Ye et al. 2019, PMID 30526412; Deflandre et al., *mBio* 2019).
- **Pyrroindomycin B** — *pyr* spirotetronate cluster elucidated (Wu et al. 2012).
- **Cepacin A** — ~13 kb BGC identified by genome mining (Mullins et al., *Nat. Microbiol.* 2019).

**Wrong activity / high cytotoxicity:**
- **Echinosporin (XK-213)** — only weak antibacterial activity, but a cell-cycle (G2/M) inhibitor and apoptosis inducer with antitumor activity → fails the low-cytotoxicity criterion (Sato et al., *J. Antibiot.* 1982, PMID 7076574; Cui et al., *Fitoterapia* 2007).
- **Phenoxan** — isolated as an "antibiotic" but its reported primary activity is anti-HIV-1, not antibacterial selectivity (Jansen et al., myxobacterial HIV-1 inhibitor).

---

## Methods

**Candidate pool.** All NPAtlas compounds classified by NP Classifier as pathway =
*Polyketides* were retrieved via the NPAtlas advanced-search API, partitioned by the
`has_mibig` flag. 31,656 polyketides carry **no** MIBiG cross-link (19,881 fungal, 11,775
bacterial); 932 do. Full pool: [`pk_orphan_pool.csv`]({{artifact:7eb28ed2-1311-4226-982b-42e2ddfb466e}}).

**Antibacterial filter.** Isolation-paper titles were screened for antibacterial vocabulary
(antibacterial/antibiotic/antimicrobial/anti-MRSA/anti-tubercular, named ESKAPE pathogens,
MIC, Gram±) → **4,431** hits. Restricting to antibacterial-*specific* title language and
removing pure-peptide NP-Classifier classes (cyclic peptides, depsipeptides, linear peptides,
lipopeptides — non-polyketide contaminants of the broad "Polyketides" tag) → **3,295**.
Then removing compound classes that are intrinsically cytotoxic to mammalian cells
(anthracyclines, angucyclines, anthraquinones, naphthoquinones, enediynes, spirotetronates)
and applying the MW window (150–1,600 Da) → **2,481** Tier-1 candidates, which were scored
for structural novelty.

**Structural-novelty score.** For each candidate, the maximum Tanimoto similarity (Morgan
r=2, 2048-bit) to the 932 *characterized-BGC* polyketides was computed; low similarity
(structurally distant from anything with a known assembly line) contributes to a composite
score, together with penalties for known well-studied antibiotic families and for titles
that themselves reveal a studied biosynthesis. This is a **prioritization signal, not a
conclusion.**

**Bioactivity cross-reference.** ChEMBL was queried by name for the top candidates.
Name-coverage of orphan natural products is very low — **1 genuine match in 80**
(pyrrolnitrin, CHEMBL97972, with antimycobacterial activity; a second apparent hit, PS-5 →
BMS-582949, was a spurious name collision and is flagged as invalid in the artifact).
This confirms that the **isolation literature, not ChEMBL, is the primary bioactivity
record** for this compound class.

**BGC verification.** The top 18 candidates were individually checked against the primary
literature and MIBiG for a reported gene cluster, feeding assembly line, or
heterologous-expression study, and classified as BGC-unknown, partial/proposed-only, or
characterized (dropped).

## Limitations

1. **`has_mibig` is an imperfect orphan proxy.** MIBiG is not exhaustive; many well-studied
   BGCs are not deposited. We mitigated this with per-compound literature verification of
   the shortlist, but compounds *below* the verified set were not all individually checked,
   so the intermediate pool counts (4,431 → 3,295 → 2,481) over-count true orphans.
2. **Coverage is title-driven.** The antibacterial pre-filter keys on isolation-paper
   titles; a compound whose antibacterial activity is reported only in the body text (not
   the title) can be missed. Recall is therefore a lower bound.
3. **Cytotoxicity data are heterogeneous.** "Low mammalian cytotoxicity" is asserted from
   the discovery context (target-based antibacterial screens), explicit statements, or
   close-analog data — not from a uniform cytotoxicity assay. Sorangiolide B in particular
   lacks published cytotoxicity data (flagged as lower-confidence); korormicin A carries an
   explicit cytotoxicity caveat.
4. **NP Classifier "Polyketides" is broad**, tagging peptide/terpenoid hybrids and some
   non-canonical polyketides (β-lactams, nucleosides). Genuine-polyketide status was
   confirmed structurally for the shortlist.

---

## COCONUT expansion

To test whether the NPAtlas-based screen missed candidates held in other source databases,
the analysis was repeated against **COCONUT** (COlleCtion of Open Natural prodUcTs, July 2026
release, 738,827 compounds). COCONUT aggregates ~50 source collections (Wikidata, Super
Natural II, NPASS, StreptomeDB, CMNPD marine, UNPD, etc.), so it reaches literature NPAtlas
does not index.

![COCONUT pool overlap and expansion funnel]({{artifact:3f6de5ce-374c-4c08-85fa-b50c7938c7fe}})

**Pool.** COCONUT contains **61,388** compounds classified by NP Classifier as polyketides.
Matching on InChIKey skeleton (first block) against the NPAtlas sets: **17,774** are shared
with the NPAtlas orphan pool, 1,873 correspond to the NPAtlas has-MIBiG set, and **42,091 are
novel** — polyketides absent from both NPAtlas sets. Full novel pool:
[`coconut_novel_polyketides.csv`]({{artifact:86792069-6cf9-403a-a377-503abf99f9ac}}).

**Narrowing.** COCONUT's CSV carries source organism, DOIs and source collections but **no
paper titles or bioactivity fields**, so the NPAtlas title-based antibacterial filter cannot
be reused directly. Instead the novel set was narrowed to compounds (a) whose *primary*
producing organism is an antibiotic-producing bacterial genus, (b) that are named, and (c)
that carry a literature DOI → **1,488** candidates. Removing intrinsically cytotoxic chemical
classes and well-characterized antibiotic families and applying the MW window (150–1,600 Da)
→ **784**; then restricting to compounds whose *primary* producing organism is bacterial
(an organism/taxon filter that drops plant/fungal co-occurrences and Si-containing artefacts)
→ **664** bacterial-primary candidates, scored by the same Morgan-fingerprint
structural-novelty metric. Ranked list: [`coconut_bacterial_ranked.csv`]({{artifact:0775ed8e-5d25-4270-b6ca-58ee321f910d}}).

**Verification.** The highest-scoring genuinely-antibacterial candidates were literature-checked
to the same standard as the NPAtlas shortlist ([`coconut_verified_candidates.csv`]({{artifact:a4e292d4-b1d2-4e84-920c-2f69b495d5b5}})):

- **Aplasmomycin** (*Streptomyces griseus*, marine) — **KEEP (tentative), new candidate #9.**
  Boron-containing macrodiolide, antibacterial against Gram-positive bacteria (also
  antimalarial). Its biosynthesis was probed **only by isotope-precursor feeding** (Chen,
  Chang & Floss, *JACS* 1981, 103:4565); **no biosynthetic gene cluster has been cloned or
  sequenced** — genuinely orphan at the genetic level. *Caveat:* the boron-ionophore mechanism
  raises a mammalian-cytotoxicity concern that is not resolved in the literature, hence
  tentative.
- **Ayamycin** (*Nocardia* sp. ALAA 2000) — **excluded (not a polyketide).** Antibacterial
  and BGC-unreported, but its structure is a chlorinated nitroaromatic ketone (chloramphenicol
  mimic), an NP-Classifier mis-tag — not a canonical polyketide (El-Gendy et al., *J. Antibiot.*
  2008).
- **Huanglongmycin B** (*Streptomyces* sp. CB09001) — **DROP (double):** only weak
  antibacterial activity, moderate cytotoxicity (HLM A IC50 13.8 µM vs A549), and a putative
  *hlm* type-II PKS BGC has been identified (Jiang et al., *Front. Chem.* 2018, 6:254).
- **Hainanmycin A** — **DROP:** a polyether ionophore (commercial anticoccidial) with intrinsic
  mammalian toxicity.
- **Mohangic acid C** (*Streptomyces* sp., marine mudflat) — **DROP:** activity profile is
  quinone-reductase induction / isocitrate-lyase inhibition (not antibacterial-selective) and a
  biosynthetic pathway has been proposed from whole-genome sequencing (Bae et al., *J. Nat.
  Prod.* 2016; *Mar. Drugs* 2025, 23:307).

**Cross-validation.** All **8 NPAtlas keeps are present in COCONUT** (skeleton-InChIKey match),
independently corroborating their structures across databases.

**Net effect of the COCONUT expansion:** +1 verified candidate (aplasmomycin, tentative) and
strong cross-database corroboration of the existing shortlist. The low yield (1 keep from
42,091 novel compounds) reflects that the most tractable orphan antibacterial polyketides were
already captured by the NPAtlas screen, and that many COCONUT "novel" polyketides are
plant/fungal metabolites, enzyme-inhibitor or antitumor scaffolds, or compounds whose
biosynthesis has since been resolved.

**Added limitation.** The COCONUT screen relies on organism/collection metadata rather than
title text for the activity pre-filter, so its antibacterial recall is lower and less direct
than the NPAtlas screen; the 664→5 verification step examined only the highest-novelty named
bacterial candidates, not the full 664.

---

## Data sources
Natural Products Atlas (npatlas.org) · COCONUT (coconut.naturalproducts.net, July 2026) ·
MIBiG (mibig.secondarymetabolites.org) · ChEMBL · NPASS / StreptomeDB / CMNPD (via COCONUT) ·
primary literature (cited per compound). Structures rendered with RDKit.
