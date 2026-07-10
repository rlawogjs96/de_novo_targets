# ============================================================
# 08_coconut_bacterial_ranked.py
# produces artifact: coconut_bacterial_ranked.csv
# version_id: 0775ed8e-5d25-4270-b6ca-58ee321f910d
# environment: maxcore
# ============================================================

import pandas as pd
import numpy as np
import re
import json
from collections import Counter
from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs
from rdkit import RDLogger

RDLogger.DisableLog('rdApp.*')

# Read COCONUT CSV, keep only Polyketide-pathway rows
usecols = ["identifier", "canonical_smiles", "standard_inchi_key", "name", "molecular_weight",
           "molecular_formula", "np_classifier_pathway", "np_classifier_class", "np_classifier_superclass",
           "organisms", "collections", "dois", "synonyms", "cas", "annotation_level"]
chunks = []
for ch in pd.read_csv("/tmp/coconut_csv-07-2026.csv", usecols=usecols, chunksize=100000,
                      dtype=str, on_bad_lines="skip", engine="c"):
    m = ch["np_classifier_pathway"].fillna("").str.contains("Polyketide", case=False)
    chunks.append(ch[m])
pk = pd.concat(chunks, ignore_index=True)

# Load NPAtlas orphan pool and has-MIBiG sets
pool = pd.read_csv("pk_orphan_pool.csv")
pool_ik = set(pool["inchikey"].dropna())
pool_skel = set(k.split("-")[0] for k in pool_ik)

mibig = json.load(open("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/5ca8850d-16db-4076-aaaf-59303a08ee17/vda8457c9_pk_mibig.json"))
mibig_ik = set()
for r in (mibig if isinstance(mibig, list) else mibig.get("data", [])):
    ik = r.get("inchikey") or r.get("standard_inchi_key")
    if ik:
        mibig_ik.add(ik)
mibig_skel = set(k.split("-")[0] for k in mibig_ik)

pk["ik_skel"] = pk["standard_inchi_key"].str.split("-").str[0]
pk["in_npatlas_orphan"] = pk["ik_skel"].isin(pool_skel)
pk["in_npatlas_mibig"] = pk["ik_skel"].isin(mibig_skel)

novel = pk[~pk["in_npatlas_orphan"] & ~pk["in_npatlas_mibig"]].copy()

# Bacterial genus filter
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

prio = novel[novel["bacterial"] & novel["named"] & novel["has_doi"]].copy()

# Reference fingerprints from has-MIBiG set
ref_smiles = []
for r in (mibig if isinstance(mibig, list) else mibig.get("data", [])):
    s = r.get("smiles")
    if s:
        ref_smiles.append(s)
mfpgen = AllChem.GetMorganGenerator(radius=2, fpSize=2048)
ref_fps = []
for s in ref_smiles:
    m = Chem.MolFromSmiles(s)
    if m:
        ref_fps.append(mfpgen.GetFingerprint(m))

def maxsim(smi):
    m = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
    if m is None:
        return np.nan
    fp = mfpgen.GetFingerprint(m)
    if not ref_fps:
        return np.nan
    return max(DataStructs.BulkTanimotoSimilarity(fp, ref_fps))

prio = prio.reset_index(drop=True)
prio["max_sim"] = prio["canonical_smiles"].apply(maxsim)
prio["novelty"] = 1 - prio["max_sim"]
valid = prio.dropna(subset=["novelty"])

# Cytotoxic and known-family filters
cytotox_pat = re.compile(r"anthracyclin|angucyclin|anthraquinon|naphthoquinon|enediyne|"
                         r"mitomycin|doxorubicin|daunomycin|aclacinomycin|calicheamicin|"
                         r"duocarmycin|maytansin|tubulysin|epothilone|rhizoxin|"
                         r"spirotetronate|resistomycin|prodigios|prodigin", re.I)
known_fam = re.compile(r"erythromycin|tylosin|spiramycin|azithromycin|clarithromycin|roxithromycin|"
                       r"monensin|salinomycin|lasalocid|nigericin|narasin|maduramicin|"
                       r"nystatin|amphotericin|candicidin|pimaricin|natamycin|"
                       r"rifamycin|rifamp, |avermectin|ivermectin|milbemycin|"
                       r"tetracyclin|oxytetracyclin|chlortetracyclin|doxycyclin|"
                       r"rapamycin|sirolimus|tacrolimus|fk506|ascomycin|"
                       r"geldanamycin|herbimycin|oligomycin|nystatin|"
                       r"pikromycin|methymycin|narbomycin|oleandomycin|"
                       r"actinorhodin|daptomycin|bafilomycin|concanamycin|"
                       r"lovastatin|mevastatin|compactin|"
                       r"chalcomycin|niddamycin|carbomycin|josamycin|midecamycin|leucomycin", re.I)

v = valid.copy()
v["cytotox_class"] = v["name"].fillna("").str.contains(cytotox_pat) | \
                     v["np_classifier_class"].fillna("").str.contains(cytotox_pat)
v["known_family"] = v["name"].fillna("").str.contains(known_fam)
v["mw"] = pd.to_numeric(v["molecular_weight"], errors="coerce")
v["mw_ok"] = v["mw"].between(150, 1600)

cand = v[~v["cytotox_class"] & ~v["known_family"] & v["mw_ok"]].copy()
cand["score"] = (3.0 * cand["novelty"]
                 + 0.4 * cand["in_npass"].astype(int)
                 + 0.2 * cand["in_cmnpd"].astype(int)
                 + 0.2 * cand["in_streptomedb"].astype(int))
cand = cand.sort_values("score", ascending=False).reset_index(drop=True)

# Primary bacterial filter
plant_markers = re.compile(r"Aeonium|Aconitum|Astragalus|Aspergillus|Salvia|Aaptos|Discodermia|"
                           r"Andrographis|Agathosma|Acokanthera|Aceriphyllum|Abrus|Alicyclobacillus|"
                           r"precatoria|Cirsium|Rhinacanthus", re.I)

def primary_bacterial(org):
    org = str(org)
    first = re.split(r"[|;,]", org)[0].strip()
    return bool(genus_re.search(first))

cand2 = cand.copy()
cand2["primary_bact"] = cand2["org_l"].apply(primary_bacterial)
cand2["plantish"] = cand2["org_l"].str.contains(plant_markers)
clean = cand2[cand2["primary_bact"] & ~cand2["plantish"]].copy()
clean = clean[~clean["molecular_formula"].fillna("").str.contains("Si")]
clean = clean.sort_values("score", ascending=False).reset_index(drop=True)

clean_out = clean[["identifier", "name", "canonical_smiles", "standard_inchi_key", "molecular_formula",
                   "mw", "np_classifier_class", "org_l", "collections", "dois", "novelty", "score",
                   "in_npass", "in_streptomedb", "in_cmnpd"]].rename(columns={"org_l": "organisms", "mw": "molecular_weight"})
clean_out.to_csv("coconut_bacterial_ranked.csv", index=False)
print("coconut_bacterial_ranked.csv:", len(clean_out), "rows")