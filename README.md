# de novo targets — orphan antibacterial polyketides

Structurally characterized orphan polyketides with reported antibacterial activity and low
mammalian cytotoxicity whose native biosynthetic gene clusters (BGCs) / module-level PKS
assembly pathways are unknown or incomplete.

**Final set: 5 compounds** — Disciformycin A, Disciformycin B, Korormicin A, Sorangiolide B,
Aplasmomycin. (An earlier 9-compound list included 4 lucensimycins, dropped after their BGC
was published in 2025; they are retained in the data files marked `characterized_2025`.)

## ⚠️ Read first if your goal is retrobiosynthesis
`RETROBIOSYNTHESIS_README.md` — only 2 of 5 structures are fully retro-ready; 2 are partial
(undefined stereo), 1 (aplasmomycin) is unsuitable (boron cage). Do not feed all five into a
PKS retro pipeline blind.

## Layout
- `structures/`  — per-compound `.smi` + `.mol` (stereo as-published) for the 5 finalists
- `data/`        — shortlist CSV, readiness manifest, full screening/verification tables
- `reports/`     — `report.md` (full pipeline) and `deepdive_report.md` (2026 multi-source review)
- `figures/`     — structure galleries, screening funnel, COCONUT integration
- `code/`        — numbered analysis scripts + code README

## Provenance
Screen over NPAtlas (31,656 orphan polyketides) + COCONUT (42,091 novel polyketides),
scored for structural novelty vs characterized-BGC references, verified against isolation
literature and MIBiG 4.0. All report citations resolve to real, non-retracted DOIs.
See `reports/` and `code/README.md`.
