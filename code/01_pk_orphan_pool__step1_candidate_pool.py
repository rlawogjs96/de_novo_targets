# ============================================================
# 01_pk_orphan_pool__step1_candidate_pool.py
# produces artifact: pk_orphan_pool.csv
# version_id: 156d897e-83e4-44d7-a29a-36cbe392718e
# environment: maxcore
# ============================================================

import json, pandas as pd, numpy as np, re

d = json.load(open("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/37a43818-4a2a-4321-bdeb-0eb223b8993f/v84d5291e_pk_nomibig2.json"))
df = pd.DataFrame(d)
df["mw"] = pd.to_numeric(df["mol_weight"], errors="coerce")

abx_pat = re.compile(r"antibacterial|antibiotic|antimicrobial|anti-?MRSA|anti-?tubercul|antimycobacter|"
                     r"\bMRSA\b|\bMIC\b|Staphylococc|Streptococc|Enterococc|Mycobacter|Pseudomonas|"
                     r"Acinetobacter|Klebsiella|Escherichia|\bESKAPE\b|bacteric|Bacillus|"
                     r"gram-?positive|gram-?negative", re.I)
df["title_abx"] = df["ref_title"].fillna("").str.contains(abx_pat)

cols = ["npaid","name","mol_formula","mol_weight","mw","exact_mass","inchikey","smiles",
        "org_type","genus","species","ref_title","ref_doi","ref_pmid","ref_journal","ref_year",
        "npc_class","npc_superclass","title_abx"]
out = df[cols].copy()
for c in ["npc_class","npc_superclass"]:
    out[c] = out[c].apply(lambda x: "; ".join(x) if isinstance(x,list) else "")
out.to_csv("pk_orphan_pool.csv", index=False)