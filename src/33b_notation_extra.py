"""Two further tables of the SMILES-notation analysis (run after 33_notation_analysis.py).

results/expansion/notation_source_leakage_np_only.csv   the source-leakage classifier of 33 restricted to natural products
                                                        (positives, measured inactives and decoys of the nine targets; the 35 approved drugs and the
                                                        target-ligand queries, which are synthetic ChEMBL molecules, are left out)
results/expansion/notation_raw_minus_canonical.csv      macro-average difference in retrieval AUC between the notation as stored in the source databases
                                                        (emb_raw) and the canonical (emb) or a randomised (emb_rand1) notation, with a 95% interval from a
                                                        family-cluster bootstrap over targets (PPARG, PPARA and PPARD resampled together; 2000 resamples,
                                                        seed 42) and the number of targets with a higher AUC for the stored notation.
Usage: EMB=path/to/exp_chemberta.npz python3 src/33b_notation_extra.py
"""
import os
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.metrics import roc_auc_score
O = "data/processed/exp/"; R = "results/expansion/"; EMB = os.environ.get("EMB", O + "exp_chemberta.npz")
TARGETS = ["PTPN1", "PPARG", "GSK3B", "AKR1B1", "HSD11B1", "DPP4", "PPARA", "PPARD", "MGAM"]
z = np.load(EMB, allow_pickle=True); ids = list(z["ids"])
NOT = [k for k in z.files if k.startswith("emb")]
src = pd.read_csv(O + "molecule_sources.csv").set_index("id").raw_source

# (1) source leakage among natural products only
nat = set()
for t in TARGETS:
    for f in ["positives", "inactives", "decoys"]:
        nat |= set(pd.read_csv(f"{O}{t}/{f}.csv").mol_id)
y_all = src.reindex(ids).map({"COCONUT": 1, "ChEMBL": 0, "NPASS": 0})
k = np.array([(m in nat) and not np.isnan(v) for m, v in zip(ids, y_all)]); y = y_all[k].astype(int).values
rows = []
for n in NOT:
    p = cross_val_predict(LogisticRegression(max_iter=2000, C=1.0), z[n][k], y, cv=StratifiedKFold(5, shuffle=True, random_state=42), method="predict_proba")[:, 1]
    rows.append(dict(notation=n, task="COCONUT vs ChEMBL/NPASS, natural products only", AUC=round(roc_auc_score(y, p), 3), n=len(y)))
pd.DataFrame(rows).to_csv(R + "notation_source_leakage_np_only.csv", index=False); print(pd.DataFrame(rows).to_string(index=False))

# (2) stored notation minus canonical / randomised notation, macro-average over targets
P = pd.read_csv(R + "notation_retrieval_per_target.csv")
fam = {t: ("PPAR" if t.startswith("PPAR") else t) for t in P.target.unique()}
rng = np.random.default_rng(42); out = []
for (lib, reg), g in P.groupby(["library", "regime"]):
    piv = g.pivot(index="target", columns="notation", values="AUC")
    ts = list(piv.index); fams = sorted(set(fam[t] for t in ts)); mem = {f: [t for t in ts if fam[t] == f] for f in fams}
    for c in ["emb", "emb_rand1"]:
        d = piv["emb_raw"] - piv[c]; bs = []
        for _ in range(2000):
            pick = rng.choice(fams, len(fams)); tt = [t for f in pick for t in mem[f]]; bs.append(d.loc[tt].mean())
        out.append(dict(library=lib, regime=reg, contrast="raw - " + c, mean_diff=round(d.mean(), 3), lo=round(np.percentile(bs, 2.5), 3),
                        hi=round(np.percentile(bs, 97.5), 3), targets_raw_higher=int((d > 0).sum())))
pd.DataFrame(out).to_csv(R + "notation_raw_minus_canonical.csv", index=False); print(pd.DataFrame(out).to_string(index=False))
