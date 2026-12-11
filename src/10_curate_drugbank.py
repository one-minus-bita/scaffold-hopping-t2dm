"""Curate the user-supplied DrugBank workbook into data/raw/extra_antidiabetics.csv.
Keep: small-molecule (MW < 1000), RDKit-parsable, glucose-lowering drugs in the benchmark's drug classes. Exclude peptides/insulins/GLP-1 agonists, non-glycaemic drugs
(statins, ARBs, ACE inhibitors, topiramate, finerenone, lipoic acid, colesevelam), bromocriptine (single-member ergot class). Duplicates of existing actives are dropped later by InChIKey in step 08."""
import sys, pandas as pd
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
from rdkit.Chem import Descriptors
src = sys.argv[1]
d = pd.read_excel(src)[["Drug name", "Drug Class", "Smile"]].dropna(subset=["Smile"]); d.columns = ["name", "cls_raw", "smiles"]
d = d[d.name != "Drug name"].drop_duplicates("name")
CLS = {"Acarbose": "Alpha-glucosidase inhibitor", "Miglitol": "Alpha-glucosidase inhibitor", "Voglibose": "Alpha-glucosidase inhibitor", "Metformin": "Biguanide",
       "Chlorpropamide": "Sulfonylurea", "Gliclazide": "Sulfonylurea", "Glipizide": "Sulfonylurea", "Gliquidone": "Sulfonylurea", "Glyburide": "Sulfonylurea", "Tolazamide": "Sulfonylurea", "Tolbutamide": "Sulfonylurea",
       "Mitiglinide": "Meglitinide", "Nateglinide": "Meglitinide", "Repaglinide": "Meglitinide", "Pioglitazone": "Thiazolidinedione", "Rosiglitazone": "Thiazolidinedione",
       "Alogliptin": "DPP-4 inhibitor", "Gemigliptin": "DPP-4 inhibitor", "Linagliptin": "DPP-4 inhibitor", "Saxagliptin": "DPP-4 inhibitor", "Sitagliptin": "DPP-4 inhibitor", "Teneligliptin": "DPP-4 inhibitor", "Trelagliptin": "DPP-4 inhibitor", "Vildagliptin": "DPP-4 inhibitor",
       "Bexagliflozin": "SGLT2 inhibitor", "Canagliflozin": "SGLT2 inhibitor", "Dapagliflozin": "SGLT2 inhibitor", "Empagliflozin": "SGLT2 inhibitor", "Ertugliflozin": "SGLT2 inhibitor", "Luseogliflozin": "SGLT2 inhibitor", "Sotagliflozin": "SGLT2 inhibitor"}
d["drug_class"] = d.name.map(CLS); d["mol"] = [Chem.MolFromSmiles(s) if s != "Not verified" else None for s in d.smiles]
d["MW"] = [Descriptors.MolWt(m) if m else None for m in d.mol]
d["decision"] = ["keep" if (pd.notna(c) and m is not None) else ("exclude: no valid SMILES" if pd.notna(c) else "exclude: peptide/insulin/non-glycaemic/other class") for c, m in zip(d.drug_class, d.mol)]
d[["name", "cls_raw", "drug_class", "MW", "decision", "smiles"]].to_csv("data/processed/drugbank_curation_log.csv", index=False)
k = d[d.decision == "keep"][["name", "drug_class", "smiles"]]
import os
if os.path.exists("data/raw/user_supplied_antidiabetics.csv"):                       # drugs the user added by hand (e.g. phenformin, buformin; SMILES checked against their PubChem SDF)
    k = pd.concat([k, pd.read_csv("data/raw/user_supplied_antidiabetics.csv")[["name", "drug_class", "smiles"]]]).drop_duplicates("name")
k.to_csv("data/raw/extra_antidiabetics.csv", index=False)
print(d.decision.value_counts().to_string()); print(k.groupby("drug_class").name.apply(", ".join).to_string())
