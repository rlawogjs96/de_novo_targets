# ============================================================
# 07_coconut_novel_pool.py
# produces artifact: coconut_novel_polyketides.csv
# version_id: 86792069-6cf9-403a-a377-503abf99f9ac
# environment: maxcore
# ============================================================

import pandas as pd
import numpy as np
import json
import re
from collections import Counter
from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

# Load NPAtlas orphan pool and has-MIBiG set
pool = pd.read_csv('/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/7eb28ed2-1311-4226-982b-42e2ddfb466e/v156d897e_pk_orphan_pool.csv')
pool_ik = set(pool["inchikey"].dropna())
pool_skel = set(k.split("-")[0] for k in pool_ik)

mibig = json.load(open('/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/5ca8850d-16db-4076-aaaf-59303a08ee17/vda8457c9_pk_mibig.json'))
mibig_ik = set()
for r in (mibig if isinstance(mibig, list) else mibig.get("data", [])):
    ik = r.get("inchikey") or r.get("standard_inchi_key")
    if ik:
        mibig_ik.add(ik)
mibig_skel = set(k.split("-")[0] for k in mibig_ik)

# Read COCONUT CSV keeping only Polyketide-pathway rows
usecols = ["identifier", "canonical_smiles", "standard_inchi_key", "name", "molecular_weight",
           "molecular_formula", "np_classifier_pathway", "np_classifier_class", "np_classifier_superclass",
           "organisms", "collections", "dois", "synonyms", "cas", "annotation_level"]
chunks = []
for ch in pd.read_csv("/tmp/coconut_csv-07-2026.csv", usecols=usecols, chunksize=100000,
                      dtype=str, on_bad_lines="skip", engine="c"):
    m = ch["np_classifier_pathway"].fillna("").str.contains("Polyketide", case=False)
    chunks.append(ch[m])
pk = pd.concat(chunks, ignore_index=True)

pk["ik_full"] = pk["standard_inchi_key"]
pk["ik_skel"] = pk["standard_inchi_key"].str.split("-").str[0]

pk["in_npatlas_orphan"] = pk["ik_skel"].isin(pool_skel)
pk["in_npatlas_mibig"] = pk["ik_skel"].isin(mibig_skel)
pk["from_npatlas_coll"] = pk["collections"].fillna("").str.contains("NPAtlas")

novel = pk[~pk["in_npatlas_orphan"] & ~pk["in_npatlas_mibig"]].copy()

# Antibiotic-producing genera
abx_genera = ["Streptomyces", "Micromonospora", "Actinomadura", "Amycolatopsis", "Saccharopolyspora",
              "Nocardia", "Pseudoalteromonas", "Sorangium", "Myxococcus", "Pyxidicoccus", "Bacillus",
              "Burkholderia", "Pseudomonas", "Salinispora", "Actinoplanes", "Kitasatospora",
              "Streptoalloteichus", "Nonomuraea", "Photorhabdus", "Xenorhabdus", "Corallococcus",
              "Cystobacter", "Chondromyces", "Lysobacter", "Paenibacillus"]
genus_re = re.compile("|".join(abx_genera), re.I)

novel["org_l"] = novel["organisms"].fillna("")
novel["bacterial"] = novel["org_l"].str.contains(genus_re)
novel["in_npass"] = novel["collections"].fillna("").str.contains("NPASS")
novel["in_streptomedb"] = novel["collections"].fillna("").str.contains("StreptomeDB", case=False)
novel["in_cmnpd"] = novel["collections"].fillna("").str.contains("CMNPD", case=False)
novel["named"] = novel["name"].fillna("").str.len() > 0
novel["has_doi"] = novel["dois"].fillna("").str.len() > 3

# Save the novel COCONUT PK pool
novel_out = novel[["identifier", "name", "canonical_smiles", "standard_inchi_key", "molecular_formula",
                   "molecular_weight", "np_classifier_class", "organisms", "collections", "dois",
                   "bacterial", "in_npass", "in_streptomedb", "in_cmnpd"]].copy()
novel_out.to_csv("coconut_novel_polyketides.csv", index=False)
print("coconut_novel_polyketides.csv:", len(novel_out), "rows")