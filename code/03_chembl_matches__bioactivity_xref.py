# ============================================================
# 03_chembl_matches__bioactivity_xref.py
# produces artifact: chembl_matches.csv
# version_id: 2c3c2b45-65c5-4962-bf6b-3c527ed8461c
# environment: maxcore
# ============================================================

import pandas as pd, json

m = json.load(open("/Users/lukecarlate/.claude-science/orgs/aa806d1d-4792-48d8-b6f9-2776513e2070/artifacts/proj_626471bc5c85/f09fefb6-0c8b-484a-bc3a-eff39c37fa40/v0a4687d6_chembl_matches.json"))
pd.DataFrame(m).to_csv("chembl_matches.csv", index=False)

m = pd.read_csv("chembl_matches.csv")
m["match_valid"] = True
m["match_note"] = ""
mask = (m["name"]=="PS-5")
m.loc[mask, "match_valid"] = False
m.loc[mask, "match_note"] = "SPURIOUS: BMS-582949 is a p38 MAPK inhibitor, unrelated to the PS-5 carbapenem antibiotic; name-collision false positive"
m.loc[m["name"]=="Pyrrolnitrin", "match_note"] = "Genuine: pyrrolnitrin, antimycobacterial activity in ChEMBL"
n_valid = int((m["chembl_hit"] & m["match_valid"]).sum())
n_hit = int(m["chembl_hit"].sum())
m.to_csv("chembl_matches.csv", index=False)
print(f"ChEMBL name-search returned candidates for {n_hit}/80; genuine matches after removing spurious collision: {n_valid}/80")
print(m[m.chembl_hit][["npaid","name","chembl_id","pref_name","match_valid","match_note"]].to_string(index=False))