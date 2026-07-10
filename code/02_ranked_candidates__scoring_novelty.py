# ============================================================
# 02_ranked_candidates__scoring_novelty.py
# produces artifact: ranked_candidates.csv
# version_id: 5d62e06c-a4f4-4d28-bbcd-269057adde21
# environment: maxcore
# ============================================================

import json, pandas as pd, numpy as np, re
from collections import Counter
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from rdkit import DataStructs

# Load orphan polyketides (no MIBiG)
d = json.load(open("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/37a43818-4a2a-4321-bdeb-0eb223b8993f/v84d5291e_pk_nomibig2.json"))
df = pd.DataFrame(d)
df["mw"] = pd.to_numeric(df["mol_weight"], errors="coerce")

# Antibacterial signal in isolation-paper title
abx_pat = re.compile(r"antibacterial|antibiotic|antimicrobial|anti-?MRSA|anti-?tubercul|antimycobacter|"
                     r"\bMRSA\b|\bMIC\b|Staphylococc|Streptococc|Enterococc|Mycobacter|Pseudomonas|"
                     r"Acinetobacter|Klebsiella|Escherichia|\bESKAPE\b|bacteric|Bacillus|"
                     r"gram-?positive|gram-?negative", re.I)
df["title_abx"] = df["ref_title"].fillna("").str.contains(abx_pat)
hits = df[df["title_abx"]].copy()

# Antibacterial-specific language
abx_specific = re.compile(r"antibacterial|antibiotic|antimicrobial|anti-?MRSA|anti-?tubercul|antimycobacter|bacteric|\bMRSA\b|\bESKAPE\b", re.I)
cytotox = re.compile(r"antitumor|anti-?tumour|anticancer|antiprolifer|cytotox|antineoplastic|\btumor\b|\btumour\b|carcinoma|leukemi|apoptos", re.I)
hits["abx_specific"] = hits["ref_title"].fillna("").str.contains(abx_specific)
hits["cytotox_title"] = hits["ref_title"].fillna("").str.contains(cytotox)

peptide_cls = re.compile(r"peptide|depsipeptide|lipopeptide", re.I)
def is_peptidey(x):
    if not isinstance(x, list): return False
    return all(peptide_cls.search(c or "") for c in x) if x else False
hits["peptide_class"] = hits["npc_class"].apply(is_peptidey)

sel = hits[hits["abx_specific"] & ~hits["peptide_class"]].copy()

# Cytotoxic class filtering
cytotox_classes = re.compile(r"anthracyclin|angucyclin|anthraquinone|naphthoquinone|"
                             r"enediyne|mitomycin|aureolic|spirotetronate|duocarmycin|"
                             r"pluramycin|tetracenomycin|benzoisochromanequinone", re.I)
def has_cytotox_class(x):
    return any(cytotox_classes.search(c or "") for c in x) if isinstance(x, list) else False

s = sel.copy()
s["cytotox_class"] = s["npc_class"].apply(has_cytotox_class) | s["npc_superclass"].apply(has_cytotox_class)
s["mw"] = pd.to_numeric(s["mol_weight"], errors="coerce")
tier1 = s[(~s["cytotox_title"]) & (~s["cytotox_class"]) & (s.mw.between(150, 1600))].copy()

# Compute max Tanimoto similarity to MIBiG-linked compounds
ref = json.load(open("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/5ca8850d-16db-4076-aaaf-59303a08ee17/vda8457c9_pk_mibig.json"))
mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
def fp(smi):
    m = Chem.MolFromSmiles(smi) if smi else None
    return mfpgen.GetFingerprint(m) if m else None

ref_fps = [f for f in (fp(r["smiles"]) for r in ref) if f is not None]

t1 = tier1.reset_index(drop=True).copy()
maxsim = []
for smi in t1["smiles"]:
    f = fp(smi)
    if f is None:
        maxsim.append(np.nan); continue
    sims = DataStructs.BulkTanimotoSimilarity(f, ref_fps)
    maxsim.append(max(sims) if sims else 0.0)
t1["max_sim_to_mibig"] = maxsim

# Known family keyword exclusion
known_family_kw = re.compile(
 r"erythromycin|tylosin|spiramycin|josamycin|midecamycin|rifamycin|rifampin|tetracyclin|"
 r"oxytetracyclin|chlortetracyclin|monensin|lasalocid|salinomycin|nigericin|narasin|avermectin|"
 r"milbemycin|nystatin|amphotericin|candicidin|pimaricin|natamycin|natamycin|geldanamycin|"
 r"herbimycin|ansamitocin|maytansin|actinomycin|novobiocin|clorobiocin|coumermycin|daptomycin|"
 r"vancomycin|teicoplanin|oleandomycin|pikromycin|methymycin|narbomycin|nanchangmycin|"
 r"epothilone|rapamycin|sirolimus|tacrolimus|FK506|ascomycin|nemadectin|"
 r"lovastatin|mevastatin|compactin|monacolin|zearalenone|aflatoxin|fumonisin|"
 r"reveromycin|concanamycin|bafilomycin|elaiophylin|nigericin|tautomycin|"
 r"chalcomycin|niddamycin|carbomycin|leucomycin|maridomycin|rosaramicin|"
 r"kirromycin|mocimycin|elfamycin|thiostrepton|nosiheptide", re.I)
t1["name_known_family"] = t1["name"].fillna("").str.contains(known_family_kw)
t1["is_known_family"] = t1["name_known_family"]

# Scoring
x = t1.copy()
x["novelty"] = 1 - x["max_sim_to_mibig"].fillna(x["max_sim_to_mibig"].median())
x["bact"] = (x.org_type == "Bacterium").astype(int)
x["mw_ok"] = x.mw.between(200, 1200).astype(int)

# LLM columns not available; set to None
for k in ["abx", "cytotox_risk", "known_family", "single_pk", "novel_scaffold"]:
    if k not in x.columns:
        x[k] = None

x["is_known_family"] = x["name_known_family"] | (x["known_family"] == True)

score = (3.0 * x["novelty"]
         - 2.5 * x["is_known_family"].astype(int)
         + 0.5 * x["mw_ok"]
         + 0.3 * x["bact"])
score = score + np.where(x["abx"] == 2, 0.4, 0.0) \
              - np.where(x["cytotox_risk"] == 2, 1.5, 0.0) \
              - np.where(x["single_pk"] == False, 0.8, 0.0)
x["score"] = score
x = x.sort_values("score", ascending=False).reset_index(drop=True)

# BGC/biosynthesis title penalty
biosyn_title = re.compile(r"biosynth|gene cluster|\bBGC\b|assembly line|assembly of|"
                          r"heterologous express|genome min|encoded in|megasynthase|"
                          r"polyketide synthase gene|PKS gene|tailoring enzyme", re.I)
x["title_reveals_bgc"] = x["ref_title"].fillna("").str.contains(biosyn_title)

x["score_final"] = x["score"] - 1.5 * x["title_reveals_bgc"].astype(int)
x = x.sort_values("score_final", ascending=False).reset_index(drop=True)

keep = ["npaid", "name", "score_final", "novelty", "max_sim_to_mibig", "org_type", "genus", "species",
        "mol_formula", "mw", "inchikey", "smiles", "ref_title", "ref_doi", "ref_pmid", "ref_journal", "ref_year",
        "npc_class", "npc_superclass", "is_known_family", "title_reveals_bgc",
        "abx", "cytotox_risk", "single_pk", "novel_scaffold"]
x["npc_class"] = x["npc_class"].apply(lambda v: "; ".join(v) if isinstance(v, list) else "")
x["npc_superclass"] = x["npc_superclass"].apply(lambda v: "; ".join(v) if isinstance(v, list) else "")
ranked = x[keep].copy()
ranked.to_csv("ranked_candidates.csv", index=False)
print("saved ranked_candidates.csv:", len(ranked))