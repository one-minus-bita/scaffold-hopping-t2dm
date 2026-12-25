"""Two summary tables from the label files written by 26_target_survey.py (data/expansion/labels_<TARGET>.csv).

results/expansion/target_survey_final_counts.csv   per candidate target: clean natural-product actives (<= 10 uM and <= 1 uM), measured inactives, total
                                                   (the <= 1 uM column uses the lowest measured value of each compound; counts are per connectivity layer
                                                   of the InChIKey, before the set-building step of 28_build_expansion_sets.py, which also needs a
                                                   successful standardisation and a molecular weight of 150-1000)
results/expansion/np_db_entries_excluded.csv       compounds listed as natural products by NPASS or COCONUT that were measured active (<= 10 uM) on a target
                                                   but removed because they are one of the 35 query drugs (rule E1) or have a ChEMBL clinical phase of 1 or
                                                   higher (rule E2); their number per target is the column np_db_actives_excluded_E1E2 of target_survey.csv.

Usage: python src/26b_survey_summary_tables.py        (after 25b_prepare_reference_lists.py and 26_target_survey.py)
"""
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
D, R = "data/expansion", "results/expansion"
TARGETS = ["PTPN1", "PPARG", "DPP4", "SGLT2", "FFAR1", "AKR1B1", "GSK3B", "HSD11B1", "INSR", "AMY2A", "MGAM", "GCK", "PPARA", "PPARD"]

q = pd.read_csv("data/processed/loco/actives.csv")
QUERY = {Chem.MolToInchiKey(Chem.MolFromSmiles(s))[:14] for s in q.smiles if isinstance(s, str) and Chem.MolFromSmiles(s)}
clin = pd.read_csv(f"{D}/chembl_clinical_compounds.csv").dropna(subset=["ik14"])
clin = clin[clin.ik14 != ""].drop_duplicates("ik14").set_index("ik14")

counts, excl = [], []
for t in TARGETS:
    l = pd.read_csv(f"{D}/labels_{t}.csv", low_memory=False)
    n = l[l.is_np.astype(bool)]
    g = n.groupby("ik14").agg(active=("active", "max"), v=("value_nM", "min"))
    a = g[g.active == 1]
    counts.append(dict(target=t, np_act_10uM=len(a), np_act_1uM=int((a.v <= 1000).sum()), np_inact=int((g.active == 0).sum()), n_np_total=len(g)))
    x = l[l.np_db_excluded.astype(str).eq("True") & (l.active == 1)]
    for k, h in x.groupby("ik14"):
        r = h.sort_values("value_nM").iloc[0]
        excl.append(dict(target=t, molecule_chembl_id=r.molecule_chembl_id, name=clin.pref_name.get(k), max_phase=clin.max_phase.get(k),
                         rule="E1 (query drug)" if k in QUERY else "E2 (ChEMBL max_phase >= 1)", best_value_nM=r.value_nM, ik14=k, smiles=r.smiles))
pd.DataFrame(counts).to_csv(f"{R}/target_survey_final_counts.csv", index=False)
E = pd.DataFrame(excl); E.to_csv(f"{R}/np_db_entries_excluded.csv", index=False)
print(pd.DataFrame(counts).to_string(index=False)); print(E.groupby("target").size().to_dict())
