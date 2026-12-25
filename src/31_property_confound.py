"""Chemotype / property confound check: AUC of single descriptors for positives vs matched decoys and vs measured inactives (per target, macro-average).
A descriptor with AUC far from 0.5 means the library can be separated without any query information."""
import numpy as np, pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors
from scipy.stats import rankdata
O = "data/processed/exp/"; TARGETS = ["PTPN1","PPARG","GSK3B","AKR1B1","HSD11B1","DPP4","PPARA","PPARD","MGAM"]
def props(s):
    m = Chem.MolFromSmiles(s)
    return dict(MW=Descriptors.MolWt(m), logP=Crippen.MolLogP(m), HBD=Lipinski.NumHDonors(m), HBA=Lipinski.NumHAcceptors(m), RotB=rdMolDescriptors.CalcNumRotatableBonds(m),
                AromRings=rdMolDescriptors.CalcNumAromaticRings(m), Fsp3=rdMolDescriptors.CalcFractionCSP3(m), TPSA=rdMolDescriptors.CalcTPSA(m),
                Rings=rdMolDescriptors.CalcNumRings(m), HeavyAtoms=m.GetNumHeavyAtoms(), Stereocentres=len(Chem.FindMolChiralCenters(m, includeUnassigned=True)))
auc = lambda x, y: (rankdata(x)[y].sum() - y.sum() * (y.sum() + 1) / 2) / (y.sum() * (~y).sum())
rows = []
for t in TARGETS:
    P, I, D = [pd.read_csv(f"{O}{t}/{f}.csv") for f in ["positives", "inactives", "decoys"]]
    X = pd.DataFrame([props(s) for s in pd.concat([P.smi, I.smi, D.smi])]); role = np.r_[["P"] * len(P), ["I"] * len(I), ["D"] * len(D)]
    for lib, neg in [("decoy", "D"), ("measured", "I")]:
        if neg == "I" and len(I) < 10: continue
        k = (role == "P") | (role == neg); y = (role[k] == "P")
        for c in X.columns: rows.append(dict(target=t, library=lib, descriptor=c, AUC=auc(X[c].values[k], y)))
R = pd.DataFrame(rows); R.to_csv("results/expansion/property_confound_per_target.csv", index=False)
S = R.groupby(["library", "descriptor"]).AUC.agg(["mean", "min", "max"]).round(3); S["max_dev_from_0.5"] = (S[["min", "max"]] - .5).abs().max(1).round(3)
S.to_csv("results/expansion/property_confound_macro.csv"); print(S.to_string())
