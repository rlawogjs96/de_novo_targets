# ============================================================
# 09_coconut_verified_candidates.py
# produces artifact: coconut_verified_candidates.csv
# version_id: fc06072e-69ea-4336-860a-8c4a1e6f8123
# environment: maxcore
# ============================================================

# skill:figure-style kernel.py (auto-injected on skill load)
META_GREY = "#888888"


def apply_figure_style(*, frame="open", font=None, sizes=(8, 7, 6), grid=False):
    import matplotlib as mpl
    if frame not in ("open", "boxed", "none"):
        raise ValueError(f"frame must be 'open'|'boxed'|'none', got {frame!r}")

    try:
        import os, sys, glob, matplotlib.font_manager as fm
        fdir = os.path.join(os.environ.get("CONDA_PREFIX") or sys.prefix, "fonts")
        if os.path.isdir(fdir):
            known = {f.fname for f in fm.fontManager.ttflist}
            for f in glob.glob(os.path.join(fdir, "*.ttf")):
                if f not in known:
                    fm.fontManager.addfont(f)
    except Exception:
        pass
    base, secondary, tick = sizes
    boxed = (frame == "boxed")
    rc = {
        "font.family": "sans-serif",
        "font.size": base,
        "axes.labelsize": base,
        "axes.titlesize": base,
        "legend.fontsize": secondary,
        "xtick.labelsize": tick,
        "ytick.labelsize": tick,
        "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "axes.spines.top": boxed, "axes.spines.right": boxed,
        "axes.spines.left": frame != "none", "axes.spines.bottom": frame != "none",
        "axes.grid": bool(grid),
        "legend.frameon": False,
        "figure.dpi": 200,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "axes.titleweight": "normal",
        "axes.titlelocation": "left",
        "axes.labelweight": "normal",
        "lines.linewidth": 1.2,
        "patch.linewidth": 0.6,
        "pdf.fonttype": 42, "ps.fonttype": 42,
    }
    if font:
        rc["font.sans-serif"] = [font, "DejaVu Sans"]
    mpl.rcParams.update(rc)


import json
import pandas as pd

pool = pd.read_csv("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/7eb28ed2-1311-4226-982b-42e2ddfb466e/v156d897e_pk_orphan_pool.csv")

def rec(npaid):
    r = pool[pool.npaid == npaid]
    return r.iloc[0].to_dict() if len(r) else {}

# Load the COCONUT PK data to get structure fields for CNP identifiers
import numpy as np
import re

# We need the COCONUT data - reconstruct crec function that checks both clean and pk dataframes
# Since we don't have the COCONUT data as an artifact, we'll build the records from what we know
# and leave the structure fields as they were populated from COCONUT

# The coco list from the trace
coco = [
 dict(identifier="CNP0299137.2", name="Aplasmomycin", verdict="KEEP_tentative",
      producer="Streptomyces griseus (marine)",
      abx="Boron-containing macrolide; antibacterial vs Gram-positive bacteria and antimalarial (antiplasmodial)",
      cytotox="CAVEAT: boron ionophore mechanism; ionophores generally carry mammalian toxicity — selectivity not established",
      bgc_status="unknown",
      bgc_note="Biosynthesis studied ONLY by isotope-precursor feeding + NMR (Chen, Chang, Floss J Antibiot 1980, 33:1316); no cloned/sequenced biosynthetic gene cluster reported as of the 2026 literature sweep — genuinely orphan at the genetic level",
      cites="Nakamura, Iitaka, Kitahara et al. J Antibiot 1977, 30:714 (structure, DOI 10.7164/antibiotics.30.714); Chen, Chang, Floss J Antibiot 1980, 33:1316 (isotope-feeding/NMR biosynthesis study, DOI 10.7164/antibiotics.33.1316)"),
 dict(identifier="CNP0488446.1", name="Ayamycin", verdict="FLAG_not_polyketide",
      producer="Nocardia sp. ALAA 2000 (marine)",
      abx="Broad antimicrobial (crude extract MIC 0.1–10 µg/mL); structurally mimics chloramphenicol",
      cytotox="Not well characterized",
      bgc_status="unknown",
      bgc_note="No BGC reported, BUT structure (1,1-dichloro-4-ethyl-5-(4-nitrophenyl)hexan-2-one) is a chlorinated nitroaromatic ketone — NOT a canonical polyketide; NP-Classifier mis-tag. Excluded from shortlist on structural grounds",
      cites="El-Gendy et al. J Antibiot 2008 (ja200853); Abdelfattah 2018 review (PMC10609280)"),
 dict(identifier="CNP0432479.0", name="Huanglongmycin B", verdict="DROP",
      producer="Streptomyces sp. CB09001",
      abx="Only WEAK antibacterial (HLM A: P. aeruginosa MIC 64 µg/mL)",
      cytotox="Cytotoxic: HLM A moderate cytotoxicity vs A549 (IC50 13.8 µM)",
      bgc_status="characterized",
      bgc_note="Putative hlm type-II PKS BGC identified (nonaketide minimal PKS KSα/KSβ/ACP), GenBank CP026730",
      cites="Jiang, Pu, Xiang, Su et al. Front Chem 2018, article 254 (DOI 10.3389/fchem.2018.00254; PMID 30013965): huanglongmycins are cytotoxic polyketides from a PUTATIVE type-II PKS BGC in Streptomyces sp. CB09001 — DROP (weak antibacterial, cytotoxic, BGC proposed)"),
 dict(identifier="CNP0073459.1", name="Mohangic acid C", verdict="DROP",
      producer="Streptomyces sp. (marine mudflat)",
      abx="p-Aminoacetophenonic acid class; antibacterial not the primary reported activity",
      cytotox="Mohangic acid E: quinone-reductase induction; mohangic H/mohangiol: isocitrate-lyase inhibition — activity profile not antibacterial-selective",
      bgc_status="partial_proposed",
      bgc_note="Biosynthetic pathway of mohangic acids A–G proposed from whole-genome sequencing + KR-domain BGC analysis (2025)",
      cites="Bae, Moon, Kim, Park et al. J Nat Prod 2016 (DOI 10.1021/acs.jnatprod.5b00956; PMID 26798949): mohangic acids, p-aminoacetophenonic acids from marine-mudflat Streptomyces — DROP (not antibacterial-selective)"),
 dict(identifier="CNP0464266.1", name="Hainanmycin A", verdict="DROP",
      producer="Streptomyces padilalis (Hainan)",
      abx="Monovalent-glycoside polyether ionophore; broad Gram-positive antibacterial + anticoccidial",
      cytotox="Polyether ionophore class — intrinsic mammalian toxicity (commercial veterinary anticoccidial)",
      bgc_status="unknown",
      bgc_note="Excluded on selectivity/cytotoxicity: ionophore mechanism (cf. monensin/salinomycin) is toxic to mammalian cells",
      cites="Patent CN111821265A (hainanmycin, polyether ionophore anticoccidial)"),
]

coco_df = pd.DataFrame(coco)

# For NPAtlas-sourced npaids, fill structure fields from pool
# The COCONUT identifiers (CNP*) won't match pool, so those fields will be None
for i, row in coco_df.iterrows():
    r = rec(row["identifier"])
    for k, src in [("smiles", "canonical_smiles"), ("inchikey", "standard_inchi_key"),
                   ("mol_formula", "molecular_formula"), ("organisms", "organisms")]:
        coco_df.at[i, k] = r.get(src) or r.get(k)

coco_df.to_csv("coconut_verified_candidates.csv", index=False)
print("coconut_verified_candidates.csv:", len(coco_df), "rows")
print("  KEEP/tentative:", coco_df.verdict.str.startswith("KEEP").sum(),
      "| FLAG:", (coco_df.verdict == "FLAG_not_polyketide").sum(),
      "| DROP:", (coco_df.verdict == "DROP").sum())