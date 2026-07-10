# Orphan antibacterial polyketides — expanded multi-source deep-dive (2026)

A second, wider literature and database pass on the shortlisted candidates, prioritizing 2026
and working backward. This round adds **direct database interrogation** — MIBiG 4.0 (April 2026
build), NPAtlas per-compound MIBiG-linkage, and COCONUT — to the literature sweep across PubMed,
OpenAlex, and bioRxiv, plus targeted `web_search`.

A note on sources: **Google Search and Google Scholar expose no programmatic API and are not on
this environment's data allowlist**, so they cannot be queried or scraped directly. The indexed
scholarly databases below (PubMed, OpenAlex, bioRxiv) and the domain databases (MIBiG, NPAtlas,
COCONUT) are used as the rigorous, reproducible equivalent; each claim resolves to a specific
verified DOI or a database record.

## Bottom line

After this expanded pass, the shortlist stands at **five genuinely orphan antibacterial
polyketides**: disciformycins A and B, korormicin A, sorangiolide B, and aplasmomycin. The four
lucensimycins remain reclassified as no longer orphan, because [Xi et al. 2025 (JACS)](https://doi.org/10.1021/jacs.5c07754)
published the biosynthetic gene cluster and type-I PKS assembly line for lucensimycin **A**, which
builds the shared spirotetronate polyketide core of the whole family: per [Singh et al. 2009](https://doi.org/10.1021/np8005106),
lucensimycins D and E are N-acetyl-cysteine adducts of lucensimycin A and F and G are glycosides of
D and E, so the shortlisted C/D/F/G are all tailored derivatives of that now-characterized A-derived
core rather than independently orphan scaffolds. A **direct MIBiG 4.0 query
returns zero deposited clusters** for all five surviving candidates (and for the lucensimycins,
whose 2025 cluster is not yet deposited — a live illustration of the database-lag caveat). Two
candidates carry sharpened cytotoxicity caveats from 2026 literature.

## Database-level orphan confirmation (new this round)

The strongest test of "orphan" is a direct query of the biosynthesis database itself. MIBiG 4.0alpha1
(build April 2026; 3,015 clusters total) returns **no BGC** whose product is disciformycin,
korormicin, sorangiolide, aplasmomycin, or boromycin, and none for lucensimycin. This is not an
artifact of unsequenced producers; the producer genera are well represented (MIBiG holds 4 clusters
from *Pyxidicoccus fallax*, 12 from *Pseudoalteromonas*, and 21 from *Sorangium cellulosum*), just
for *other* metabolites. Tellingly, MIBiG **does** contain the cluster for **gulmirecin A**
(BGC0000072), the sibling macrolide from the same *P. fallax* producer as the disciformycins,
so the disciformycin cluster's absence is a genuine gap, not a sequencing gap. In parallel, the
NPAtlas records for all four NPAtlas-sourced candidates carry only NP-MRD (NMR-database)
cross-references and **no MIBiG linkage**. The database evidence and the literature agree.

## The five candidates that hold

### Disciformycins A and B — proposed cluster, genetically intractable producer
Disciformycin B potently inhibits methicillin- and vancomycin-resistant *Staphylococcus aureus*
([Surup et al. 2014](https://doi.org/10.1002/anie.201406973)). That paper offered only a *proposed*
biosynthetic gene cluster, and the barrier is explicit and unresolved: the producing *Pyxidicoccus
fallax* strain "cannot be genetically manipulated," so the PKS assembly line has never been
validated. Twelve years on, the follow-up literature is entirely synthetic: total syntheses by
[Kwon et al. 2017 (Chem. Eur. J.)](https://doi.org/10.1002/chem.201705550) and a 2025
stereoselective synthesis of benzoylated gulmirecin A / disciformycin B
([Org. Lett. 2025](https://doi.org/10.1021/acs.orglett.4c03727)) — with no biosynthetic validation. The
low-cytotoxicity inference is well-anchored: the sibling gulmirecins, from the same producer and
class, show strong anti-staphylococcal activity "but no cytotoxic effects on human cells." The
incomplete-BGC status is intact and, via the MIBiG gulmirecin-vs-disciformycin contrast, now
directly documented.

### Korormicin A — no cluster, prokaryote-specific target, explicit cytotoxicity caveat
Korormicin A, from marine *Pseudoalteromonas* sp. J010 ([Yoshikawa et al. 1999](https://doi.org/10.7164/antibiotics.52.182)),
is a potent, specific inhibitor of the bacterial Na⁺-translocating NADH:quinone oxidoreductase
(Na⁺-NQR), an enzyme [reviewed in November 2025](https://doi.org/10.3389/fmicb.2025.1690572) as an ideal
antibiotic target because it is absent from human cells. Mechanistic work continues to accumulate
without touching the BGC. [Maynard et al. 2019 (J. Bacteriol.)](https://doi.org/10.1128/JB.00718-18) showed
korormicin kills via Na⁺-NQR-dependent reactive-oxygen-species production, and
[Ishikawa-Fukuda et al. 2025 (Biochemistry)](https://doi.org/10.1021/acs.biochem.5c00069) dissected the
mechanism of the resistance-conferring NqrB-G141A mutation (which confers ~100-fold korormicin A
resistance). Genome-mining confirms the orphan status
at scale: [Wang et al. 2024 (Eur. J. Med. Chem.)](https://doi.org/10.1016/j.ejmech.2024.116840) found 3,968
biosynthetic gene clusters across 632 *Pseudoalteromonas* genomes, grouped into 995 gene-cluster
families of which only 0.9% (9 families) contained an experimentally characterized MIBiG reference. The cytotoxicity caveat is now explicit rather than inferred: Maynard
et al. record that Dibrov and co-workers found korormicin A itself "can have cytotoxic effects on
mammalian cells whereas some synthetic analogs do not," and the 2025 NQR review notes that synthetic
korormicin analogs were specifically developed to overcome that toxicity. Korormicin A stays on the
list as a target-selective lead whose native form is not yet mammalian-safe.

### Sorangiolide B — weakly antibacterial, no cluster, producer tractability improving
Sorangiolide B remains orphan, and the deep-dive refines its activity claim: the original isolation
(Irschik et al.) describes sorangiolides A and B, recovered from side-fractions of sorangicin
pilot-scale production, as showing **weak** antibiotic activity against Gram-positive bacteria; so
this is a modest-activity, lower-confidence candidate, not a potent one. No sorangiolide BGC has been
reported, even though the clusters for the *Sorangium cellulosum* co-metabolites (sorangicin,
disorazol, chivosazol, soraphen) are all characterized. One structural development is worth flagging:
[Zhong et al. 2025 (Nat. Commun.)](https://doi.org/10.1038/s41467-025-63441-y) report an efficient
genetic-engineering method for multiple *Sorangium* strains (historically the key obstacle to
studying this genus's biosynthesis), which may make the sorangiolide cluster tractable in the near
future. Cytotoxicity for sorangiolide B itself remains uncharacterized, which (given that many
*Sorangium* polyketides (epothilones, sorazolons, spirodienal) are cytotoxic) is why it holds only
its lower-confidence, tentative slot.

### Aplasmomycin — orphan biosynthesis, cytotoxicity caveat reinforced by 2026 review
Aplasmomycin's orphan status is confirmed and its cytotoxicity caveat is now firmly evidenced. The
boron macrodiolide was structurally characterized by [Nakamura et al. 1977 (J. Antibiot.)](https://doi.org/10.7164/antibiotics.30.714),
and its biosynthesis was probed **only** by isotope-precursor feeding and NMR
([Chen, Chang & Floss 1980, J. Antibiot.](https://doi.org/10.7164/antibiotics.33.1316)) — no gene cluster has
ever been cloned, and MIBiG 4.0 contains none. Its activity is bacteria-directed: aplasmomycin is
active against Gram-positive bacteria in vitro and antiplasmodial in vivo, and
[Shimizu et al. 2018 (J. Antibiot.)](https://doi.org/10.1038/s41429-018-0087-2) identify it as a specific
inhibitor of the bacteria-specific futalosine (menaquinone) pathway. The cytotoxicity caveat, flagged
tentatively before, is now explicit in [Dembitsky et al. 2026 (Molecules)](https://doi.org/10.3390/molecules31061021):
the review groups aplasmomycin with the tartrolon boron-polyketide macrodiolides that "exhibit
antibacterial activity against Gram-positive bacteria and display cytotoxic effects toward mammalian
cells," attributing both to boron-mediated cation transport across membranes. Aplasmomycin therefore
stays on the list as a genuine COCONUT-sourced orphan, firmly in the tentative tier: orphan and
bacteria-directed, but not demonstrably mammalian-selective.

## What changed, and what this means

The expanded pass did not overturn the refined shortlist; it hardened it and corrected two details.
It hardened orphan status by confirming, at the database level, that MIBiG 4.0 holds no cluster for
any of the five, while holding the sibling gulmirecin cluster, which rules out "producer never
sequenced" as the explanation. It corrected the sorangiolide B activity claim from "active" to
"weakly active against Gram-positives," and it upgraded the korormicin and aplasmomycin cytotoxicity
notes from inference to explicitly cited findings. The single largest fact remains the lucensimycin
reclassification: a 2025 paper resolved the biosynthesis of lucensimycin A (whose PKS-built core the
shortlisted C/D/F/G congeners share), so they leave the orphan set, and MIBiG's
not-yet-having-that-cluster is the reason a database-only screen would still miscount them,
vindicating literature verification as the deciding step.

*Sources queried: MIBiG 4.0alpha1 (April 2026 build), NPAtlas API, COCONUT (July 2026), PubMed,
OpenAlex, bioRxiv, and web_search, spanning 2026 back to the isolation papers. Google Scholar and
Google Search have no public API and were not directly queryable; the indexed databases above served
as the reproducible equivalent.*
