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
literature and MIBiG 4.0.

Citation verification: the DOIs cited in `reports/deepdive_report.md` were checked with
Crossref (`verify_dois`/`crossref_lookup`) during the 2026 deep-dive and each resolved to a
real, non-retracted record at time of check; where a specific claim (not just the DOI) was
load-bearing, the abstract was fetched and the claim confirmed against it. This does not
certify every bibliographic detail (e.g. volume/page) in every file, and literature/database
status is current only as of the mid-2026 sweep — re-verify before committing experimental
effort. See `reports/` and `code/README.md`.
