# ============================================================
# 04_orphan_shortlist__NPAtlas_final.py
# produces artifact: orphan_antibacterial_polyketides.csv
# version_id: e3a48ebc-071c-4407-bf3d-571b3f014918
# environment: maxcore
# ============================================================

import json, re, pandas as pd, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, DataStructs
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')

# Load data
pool = pd.read_csv("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/7eb28ed2-1311-4226-982b-42e2ddfb466e/v156d897e_pk_orphan_pool.csv")
mibig = json.load(open("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/5ca8850d-16db-4076-aaaf-59303a08ee17/vda8457c9_pk_mibig.json"))
bgc = pd.read_csv("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/792dbbb1-f71e-4051-8798-d6b6ec3a3b61/v4eef3078_bgc_status.csv")

def rec(npaid):
    r = pool[pool.npaid==npaid]
    return r.iloc[0].to_dict() if len(r) else {}

curated = [
 dict(npaid="NPA000317", name="Lucensimycin F", verdict="KEEP",
      producer="Streptomyces lucensis MA7349",
      abx="Antibacterial (Gram-positive); family MICs 8 µg/mL vs S. pneumoniae, 32 µg/mL vs S. aureus (lucensimycin E, most active congener)",
      cytotox="Discovered by target-based (FabF/rpsD antisense) whole-cell screen selecting for antibacterial-specific hits; no significant mammalian cytotoxicity reported",
      selectivity="Favorable: antibacterial-selective by design of discovery assay",
      bgc_status="unknown", bgc_note="No biosynthetic gene cluster reported for lucensimycins; producer S. lucensis genome/BGC uncharacterized",
      cites="Singh et al. J Nat Prod 2008 (PMID 19115838); Singh et al. Tetrahedron Lett 2008; Singh et al. Org Lett 2006"),
 dict(npaid="NPA006031", name="Lucensimycin G", verdict="KEEP",
      producer="Streptomyces lucensis MA7349",
      abx="Antibacterial (Gram-positive); congener of the lucensimycin E/D/F/G series (MICs 8-32 µg/mL)",
      cytotox="Target-based antibacterial discovery; no mammalian cytotoxicity reported",
      selectivity="Favorable (antibacterial-selective screen)",
      bgc_status="unknown", bgc_note="No BGC reported for lucensimycins",
      cites="Singh et al. J Nat Prod 2008 (PMID 19115838)"),
 dict(npaid="NPA002741", name="Lucensimycin D", verdict="KEEP",
      producer="Streptomyces lucensis MA7349",
      abx="Antibacterial (Gram-positive); lucensimycin D-G series, MICs 8-32 µg/mL (E most active)",
      cytotox="Target-based antibacterial discovery; no mammalian cytotoxicity reported",
      selectivity="Favorable (antibacterial-selective screen)",
      bgc_status="unknown", bgc_note="No BGC reported for lucensimycins",
      cites="Singh et al. J Nat Prod 2008 (PMID 19115838)"),
 dict(npaid="NPA002999", name="Lucensimycin C", verdict="KEEP",
      producer="Streptomyces lucensis",
      abx="Antibacterial (Gram-positive), FabF-directed antisense discovery",
      cytotox="Target-based antibacterial discovery; no mammalian cytotoxicity reported",
      selectivity="Favorable (antibacterial-selective screen)",
      bgc_status="unknown", bgc_note="No BGC reported for lucensimycins",
      cites="Singh, Zink, Herath et al. Tetrahedron Lett 2008 (DOI 10.1016/j.tetlet.2008.02.092): discovery and antibacterial activity of lucensimycin C from Streptomyces lucensis"),
 dict(npaid=None, name="Disciformycin B", verdict="KEEP",
      producer="Pyxidicoccus fallax (myxobacterium)",
      abx="Potent vs multiresistant staphylococci incl. methicillin- (MRSA) and vancomycin-resistant S. aureus; active vs Gram-positive (e.g. B. subtilis)",
      cytotox="Sibling gulmirecins (same producer/class) show strong anti-staph activity but NO cytotoxic effects on human cells; disciformycins have therapeutic-relevant selectivity",
      selectivity="Favorable (Gram-positive selective; low human-cell toxicity by class analogy)",
      bgc_status="partial_proposed", bgc_note="Only a PROPOSED biosynthetic gene cluster; producing strain P. fallax cannot be genetically manipulated, so the PKS assembly line is not experimentally validated (incomplete)",
      cites="Surup et al. Angew Chem Int Ed 2014, 53:13588 (PMID 25294799); Schieferdecker et al. Chem Eur J 2014, 20:15933 (gulmirecin, no human-cell cytotox)"),
 dict(npaid=None, name="Disciformycin A", verdict="KEEP",
      producer="Pyxidicoccus fallax (myxobacterium)",
      abx="12-membered macrolide glycoside; anti-staphylococcal (A less active than B)",
      cytotox="Low human-cell toxicity by class analogy to gulmirecins",
      selectivity="Favorable (Gram-positive selective)",
      bgc_status="partial_proposed", bgc_note="Proposed BGC only; strain genetically intractable, assembly line unvalidated",
      cites="Surup et al. Angew Chem Int Ed 2014, 53:13588 (PMID 25294799)"),
 dict(npaid="NPA005503", name="Korormicin A", verdict="KEEP_caveat",
      producer="Pseudoalteromonas sp. J010 / F-420 (marine)",
      abx="Highly potent, selective inhibitor of bacterial Na+-translocating NADH:quinone oxidoreductase (Na+-NQR), Ki ~82 pM; kills Gram-negative pathogens expressing Na+-NQR (Vibrio cholerae, Pseudomonas aeruginosa)",
      cytotox="Target (Na+-NQR) is prokaryote-specific; however korormicin A itself has some reported mammalian-cell cytotoxicity (synthetic analogs less toxic) — caveat",
      selectivity="Target is bacteria-only, but native compound shows some mammalian cytotoxicity (analogs improve selectivity)",
      bgc_status="unknown", bgc_note="No biosynthetic gene cluster reported for korormicins (A-G)",
      cites="Yoshikawa, Takadera, Adachi et al. J Antibiot 1997, 50:949 (isolation, DOI 10.7164/antibiotics.50.949); Yoshikawa, Nakayama, Hayashi et al. J Antibiot 1999, 52:182 (Na+-NQR mechanism, DOI 10.7164/antibiotics.52.182); Maynard et al. J Bacteriol 2019, DOI 10.1128/JB.00718-18 (ROS killing mechanism); Ishikawa-Fukuda et al. Biochemistry 2025, DOI 10.1021/acs.biochem.5c00069 (NqrB-G141A resistance); Dibrov et al. (mammalian cytotoxicity of native korormicin A, cited in Maynard 2019)"),
 dict(npaid=None, name="Sorangiolide B", verdict="KEEP_tentative",
      producer="Sorangium cellulosum So ce12 (myxobacterium)",
      abx="Active against Gram-positive bacteria",
      cytotox="Not established in accessible literature",
      selectivity="Antibacterial (Gram-positive); cytotoxicity not characterized",
      bgc_status="unknown", bgc_note="No sorangiolide BGC reported, although BGCs for co-metabolites of So ce12 (sorangicin, disorazol, chivosazol) are characterized",
      cites="Irschik et al. (sorangiolide isolation); Perlova et al. J Biotechnol 2006 (So ce56 chivosazol BGC context)"),
]

cur = pd.DataFrame(curated)
for i, row in cur.iterrows():
    if pd.notna(row["npaid"]):
        r = rec(row["npaid"])
        for k in ["smiles","inchikey","mol_formula","mol_weight","ref_title","ref_doi","genus"]:
            cur.at[i, k] = r.get(k)

name2npaid = {"Disciformycin B":"NPA015327","Disciformycin A":"NPA002466",
              "Sorangiolide B":"NPA005070"}
for i, row in cur.iterrows():
    if pd.isna(row["npaid"]) and row["name"] in name2npaid:
        np_ = name2npaid[row["name"]]
        cur.at[i,"npaid"] = np_
        r = rec(np_)
        for k in ["smiles","inchikey","mol_formula","mol_weight","ref_title","ref_doi","genus"]:
            cur.at[i, k] = r.get(k)

keep = cur[cur.verdict.str.startswith("KEEP")].copy()
tier_rank = {"unknown":0, "partial_proposed":1}
keep["bgc_rank"] = keep["bgc_status"].map(tier_rank)
conf = {"KEEP":0,"KEEP_tentative":1,"KEEP_caveat":1}
keep["conf_rank"] = keep["verdict"].map(conf)
keep = keep.sort_values(["conf_rank","bgc_rank","name"]).reset_index(drop=True)
keep.insert(0,"rank",range(1,len(keep)+1))

cols = ["rank","npaid","name","producer","mol_formula","mol_weight","inchikey","smiles",
        "abx","cytotox","selectivity","bgc_status","bgc_note","verdict","cites","ref_doi"]
short = keep[cols].rename(columns={
    "abx":"antibacterial_evidence","cytotox":"cytotoxicity_evidence",
    "selectivity":"selectivity_assessment","cites":"citations","ref_doi":"isolation_doi"})
short.to_csv("orphan_antibacterial_polyketides.csv", index=False)

# Add aplasmomycin as candidate #9 (COCONUT-sourced)
# Get aplasmomycin data from pool by name
apl_rows = pool[pool["name"].str.contains("Aplasmomycin", case=False, na=False)]
apl = apl_rows.iloc[0].to_dict() if len(apl_rows) else {}

short_base = pd.read_csv("orphan_antibacterial_polyketides.csv")
new_row = {
 "rank":9, "npaid":"CNP0299137 (COCONUT)", "name":"Aplasmomycin",
 "producer":"Streptomyces griseus (marine)",
 "mol_formula":apl.get("mol_formula"), "mol_weight":apl.get("mol_weight"),
 "inchikey":apl.get("inchikey"), "smiles":apl.get("smiles"),
 "antibacterial_evidence":"Boron-containing macrolide; antibacterial vs Gram-positive bacteria (also antimalarial)",
 "cytotoxicity_evidence":"CAVEAT: boron-ionophore mechanism; ionophores generally carry mammalian toxicity — selectivity not established",
 "selectivity_assessment":"Uncertain — ionophore class cytotoxicity caveat",
 "bgc_status":"unknown",
 "bgc_note":"Biosynthesis studied ONLY by isotope-feeding (Chen/Chang/Floss J Antibiot 1980, 33:1316, DOI 10.7164/antibiotics.33.1316); no cloned/sequenced BGC — genuinely orphan at the genetic level",
 "verdict":"KEEP_tentative",
 "citations":"Nakamura, Iitaka, Kitahara et al. J Antibiot 1977, 30:714 (structure, DOI 10.7164/antibiotics.30.714); Chen, Chang, Floss J Antibiot 1980, 33:1316 (isotope-feeding/NMR biosynthesis study, DOI 10.7164/antibiotics.33.1316)",
 "isolation_doi":""
}
combined = pd.concat([short_base, pd.DataFrame([new_row])], ignore_index=True)
combined["source_db"] = ["NPAtlas"]*len(short_base) + ["COCONUT"]
combined.to_csv("orphan_antibacterial_polyketides.csv", index=False)

# Reclassify lucensimycins: BGC characterized in 2025 (Xi et al JACS)
short = pd.read_csv("orphan_antibacterial_polyketides.csv")
luc_mask = short["name"].str.startswith("Lucensimycin")
short.loc[luc_mask,"bgc_status"] = "characterized_2025"
short.loc[luc_mask,"bgc_note"] = ("BGC of lucensimycin A characterized in 2025 (Xi et al., JACS 10.1021/jacs.5c07754): "
   "type-I PKS assembly line + tetronate cassette + Diels-Alderase homologues LucM/LucK. "
   "No longer orphan as of 2025 — reclassified by 2026 literature deep-dive.")
short.loc[luc_mask,"verdict"] = "DROP_bgc_resolved_2025"
short.to_csv("orphan_antibacterial_polyketides.csv", index=False)

# Fix korormicin citations
short = pd.read_csv("orphan_antibacterial_polyketides.csv")
kmask = short["name"] == "Korormicin A"
new_cite = ("Yoshikawa, Takadera, Adachi et al. J Antibiot 1997, 50:949 (isolation, DOI 10.7164/antibiotics.50.949); "
            "Yoshikawa, Nakayama, Hayashi et al. J Antibiot 1999, 52:182 (Na+-NQR mechanism, DOI 10.7164/antibiotics.52.182); "
            "Maynard et al. J Bacteriol 2019, DOI 10.1128/JB.00718-18 (ROS killing mechanism); "
            "Ishikawa-Fukuda et al. Biochemistry 2025, DOI 10.1021/acs.biochem.5c00069 (NqrB-G141A resistance); "
            "Dibrov et al. (mammalian cytotoxicity of native korormicin A, cited in Maynard 2019)")
short.loc[kmask,"citations"] = new_cite
short.to_csv("orphan_antibacterial_polyketides.csv", index=False)

# Fix Lucensimycin C citation
short = pd.read_csv("orphan_antibacterial_polyketides.csv")
lm = short["name"] == "Lucensimycin C"
short.loc[lm,"citations"] = "Singh, Zink, Herath et al. Tetrahedron Lett 2008 (DOI 10.1016/j.tetlet.2008.02.092): discovery and antibacterial activity of lucensimycin C from Streptomyces lucensis"
short.to_csv("orphan_antibacterial_polyketides.csv", index=False)

print("saved orphan_antibacterial_polyketides.csv:", len(short), "rows")
print(short[["rank","name","source_db","bgc_status","verdict"]].to_string(index=False))