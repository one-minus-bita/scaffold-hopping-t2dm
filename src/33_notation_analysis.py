"""Step 4: SMILES-notation artefact analysis for ChemBERTa-2 on the experimental benchmark.
Input: exp_chemberta.npz from chemberta_local/run_chemberta_exp.py (notations: iso = canonical pipeline, flat, raw = as delivered by the source database, rand1-3 = randomised atom order).
(1) Source leakage: cross-validated logistic-regression AUC for predicting 'source database = COCONUT' from the embedding alone (chance 0.5; positives come mostly from
    ChEMBL/NPASS, decoys from COCONUT, so a high AUC on raw notation means retrieval can exploit notation instead of chemistry).
(2) Retrieval AUC (maximum-similarity fusion) per target/regime for every notation; the artefact is the gap raw - canonical.
Usage: EMB=path/to/exp_chemberta.npz python3 src/33_notation_analysis.py"""
import os, numpy as np, pandas as pd
from scipy.stats import rankdata
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score
O = "data/processed/exp/"; R = "results/expansion/"; EMB = os.environ.get("EMB", O + "exp_chemberta.npz")
TARGETS = ["PTPN1","PPARG","GSK3B","AKR1B1","HSD11B1","DPP4","PPARA","PPARD","MGAM"]
z = np.load(EMB, allow_pickle=True); ids = list(z["ids"]); ix = {m: i for i, m in enumerate(ids)}
NOT = [k for k in z.files if k.startswith("emb")]; src = pd.read_csv(O + "molecule_sources.csv").set_index("id").raw_source
nrm = lambda E: E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-12)
# (1) source leakage
y_all = src.reindex(ids).map({"COCONUT": 1, "ChEMBL": 0, "NPASS": 0}); k = y_all.notna().values; rows = []
for n in NOT:
    X = z[n][k]; y = y_all[k].astype(int).values
    p = cross_val_predict(LogisticRegression(max_iter=2000, C=1.0), X, y, cv=StratifiedKFold(5, shuffle=True, random_state=42), method="predict_proba")[:, 1]
    rows.append(dict(notation=n, task="COCONUT vs ChEMBL/NPASS", AUC=roc_auc_score(y, p), n=len(y)))
pd.DataFrame(rows).to_csv(R + "notation_source_leakage.csv", index=False); print(pd.DataFrame(rows).round(3).to_string(index=False))
# (2) retrieval per notation
approved = pd.read_csv(O + "molecules.csv").smi.iloc[:35].map(lambda s: None)   # first 35 registry entries are the approved drugs
qa = list(pd.read_csv(O + "molecules.csv").mol_id.iloc[:35]); out = []
for t in TARGETS:
    P, I, D, Q = [pd.read_csv(f"{O}{t}/{f}.csv") for f in ["positives", "inactives", "decoys", "queries_target"]]
    for lib, neg in [("full", list(I.mol_id) + list(D.mol_id)), ("decoy", list(D.mol_id))]:
        L = list(P.mol_id) + neg; y = np.r_[np.ones(len(P), bool), np.zeros(len(neg), bool)]
        for reg, q in [("approved35", qa), ("target", list(Q.mol_id))]:
            for n in NOT:
                E = nrm(z[n]); s = (E[[ix[m] for m in L]] @ E[[ix[m] for m in q]].T).max(1)
                out.append(dict(target=t, library=lib, regime=reg, notation=n, AUC=(rankdata(s)[y].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (~y).sum())))
O2 = pd.DataFrame(out); O2.to_csv(R + "notation_retrieval_per_target.csv", index=False)
M = O2.groupby(["library", "regime", "notation"]).AUC.agg(["mean", "std"]).round(3); M.to_csv(R + "notation_retrieval_macro.csv"); print(M.to_string())
