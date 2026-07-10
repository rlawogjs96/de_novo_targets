# Retrobiosynthesis readiness

This repository ships 5 orphan antibacterial polyketides. **Not all are equally
suitable for PKS retrobiosynthetic analysis.** Read this before using the structures.

Retrobiosynthesis of a polyketide (deconstructing the molecule into PKS module logic —
starter unit, extender units, per-module KR/DH/ER reduction states, tailoring steps)
requires a **fully stereo-defined, neutral, PKS-consistent** structure. The table below
records each compound's status; the machine-readable version is
`data/retrobiosynthesis_readiness_manifest.csv`.

| Compound | Status | Blocking issue |
|----------|--------|----------------|
| Disciformycin A | **READY** | none — fully-defined stereo, neutral macrolide glycoside |
| Disciformycin B | **READY** | none — best-suited; fully-defined stereo |
| Korormicin A | **PARTIAL** | 4 undefined stereocenters in the source SMILES; module stereo-assignment incomplete |
| Sorangiolide B | **PARTIAL** | 1 undefined stereocenter |
| Aplasmomycin | **NOT SUITABLE** | boron-borate diester cage + formal charge; boron is a post-assembly complexation, not PKS-installed, and breaks standard PKS retro / atom-mapping |

## How to use each tier
- **READY (2):** use `structures/*.mol` or `*.smi` directly as retrobiosynthesis input.
- **PARTIAL (2):** resolve the undefined stereocenters first — consult the isolation
  paper / a stereo-complete PubChem or NP-MRD record — then re-run.
- **NOT SUITABLE (1):** aplasmomycin is an excellent *orphan* candidate but a poor *PKS-retro*
  substrate. Analyze the desboroaplasmomycin (boron-free) aglycone if PKS logic is the goal;
  the boron macrodiolide as drawn is not a valid PKS retro input.

## Caveat on "orphan" status
Orphan/incomplete-BGC status is a claim about the literature at the time of the 2026 sweep
(MIBiG 4.0alpha1, NPAtlas, COCONUT, PubMed/OpenAlex). The lucensimycins were dropped from an
earlier 9-compound list precisely because their BGC was published in 2025 — see
`reports/deepdive_report.md`. Verify current literature before committing experimental effort.
