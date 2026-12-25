"""Experiment 4C: multi-target recall. For each docking target, queries = that target's reference ligands (34 DrugBank/ZINC references over 13 targets); library = the target's
docking-positive Sci Rep natural products + their property-matched COCONUT decoys (step 13; NP_VARIANT=arom for the aromaticity-matched decoys). Targets with >= 10 positives are
analysed inferentially (bootstrap CI); the rest are descriptive. Recall@10% = fraction of positives ranked in the top 10% of the target's library (random = 0.10)."""
import os, sys, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial.distance import cdist
from scipy.stats import rankdata
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors as rd
sys.path.insert(0, "src"); import featlib
VAR = os.environ.get("NP_VARIANT", "base"); NP = "data/processed/np4b/" if VAR == "base" else "data/processed/np4b_arom/"; RES = "results/" if VAR == "base" else "results/arom/"; os.makedirs(RES, exist_ok=True)
rng = np.random.default_rng(42)
# ---- references
L = pd.read_csv("data/processed/docking_long.csv"); ok = L[L.dock_status == "ok"]; isref = (ok.source == "DrugBank_reference") | ((ok.target == "ABCC8") & (ok.compound_id == "Z01"))
R = ok[isref].reset_index(drop=True); M = pd.read_csv("data/processed/master_standardized.csv").set_index("compound_id"); R["smiles"] = R.compound_id.map(M.std_smiles)
def usr(s):
    r = featlib.usrcat_ensemble(s)
    if r is None: m = Chem.MolFromSmiles(s); Chem.RemoveStereochemistry(m); r = featlib.usrcat_ensemble(Chem.MolToSmiles(m))
    return r
rm = [Chem.MolFromSmiles(s) for s in R.smiles]; rf, rg = featlib.fp2d(rm); ru = [usr(s) for s in R.smiles]; nQ = len(R); print("references:", nQ, "| USRCAT failed:", sum(u is None for u in ru), flush=True)
# ---- library
P = pd.read_csv(NP + "positives.csv"); D = pd.read_csv(NP + "decoys.csv"); pu, du = np.load(NP + "pos_usrcat.npz"), np.load(NP + "dec_usrcat.npz")
P = P[P.compound_id.isin(pu.files)].reset_index(drop=True); D = D[D.np_decoy_id.isin(du.files)].reset_index(drop=True); pf, df_ = np.load(NP + "pos_fp2d.npz"), np.load(NP + "dec_fp2d.npz")
kP = pd.read_csv(NP + "positives.csv").compound_id.isin(pu.files).values; kD = pd.read_csv(NP + "decoys.csv").np_decoy_id.isin(du.files).values
cat = lambda k: np.vstack([pf[k][kP], df_[k][kD]]); nP, nD = len(P), len(D); N = nP + nD
G = sp.vstack([sp.load_npz(NP + "pos_gobbi.npz").tocsr()[np.where(kP)[0]], sp.load_npz(NP + "dec_gobbi.npz").tocsr()[np.where(kD)[0]]]).astype(float).tocsr()
def tani(X, Y):
    dot = X @ Y.T; dot = dot.toarray() if sp.issparse(dot) else dot; nx = np.asarray(X.sum(1)).ravel(); ny = np.asarray(Y.sum(1)).ravel(); return dot / (nx[:, None] + ny[None, :] - dot + 1e-12)
lb, lc, lm, le = cat("ecfp_bit").astype(float), cat("ecfp_count").astype(float), cat("maccs").astype(float), cat("erg").astype(float)
qb, qc, qm, qe = rf["ecfp_bit"].astype(float), rf["ecfp_count"].astype(float), rf["maccs"].astype(float), rf["erg"].astype(float)
S = {"ECFP4": tani(lb, qb), "MACCS": tani(lm, qm), "Gobbi 2D": tani(G, rg.astype(float))}
S["ECFP4 (count)"] = np.stack([np.minimum(lc, qc[a]).sum(1) / np.maximum(np.maximum(lc, qc[a]).sum(1), 1) for a in range(nQ)], 1)
ln = le / (np.linalg.norm(le, axis=1, keepdims=True) + 1e-12); qn = qe / (np.linalg.norm(qe, axis=1, keepdims=True) + 1e-12); S["ErG"] = ln @ qn.T
U = [pu[c] for c in P.compound_id] + [du[d] for d in D.np_decoy_id]; flat = [np.asarray(u, float) for u in U]; cut = np.cumsum([0] + [len(u) for u in flat]); allc = np.vstack(flat); Mx = np.zeros((N, nQ))
for a in range(nQ):
    if ru[a] is not None: Mx[:, a] = np.maximum.reduceat((1.0 / (1.0 + cdist(allc, np.asarray(ru[a], float), "cityblock") / 12.0)).max(1), cut[:-1])
S["USRCAT"] = Mx
def scores(Q, lib):
    out = {k: S[k][lib][:, Q].max(1) for k in ["ECFP4", "ECFP4 (count)", "MACCS", "Gobbi 2D", "ErG", "USRCAT"]}
    cb = lb[Q].mean(0); dot = lb[lib] @ cb; out["ECFP4 centroid"] = dot / (lb[lib].sum(1) + (cb ** 2).sum() - dot + 1e-12)
    ce = qn[Q].mean(0); ce /= np.linalg.norm(ce) + 1e-12; out["ErG centroid"] = ln[lib] @ ce
    rr = lambda s: 1.0 / (60 + rankdata(-s, method="average")); out["RRF ErG+USRCAT"] = rr(out["ErG"]) + rr(out["USRCAT"]); out["RRF ECFP4+USRCAT"] = rr(out["ECFP4"]) + rr(out["USRCAT"])
    out["Random scores"] = rng.random(len(lib)); return out
def met(score, is_act, nz):
    r = rankdata(-(score + nz), method="ordinal"); n, Nn = int(is_act.sum()), len(score); pos = np.sort(r[is_act]); k = max(1, int(np.ceil(.10 * Nn)))
    return dict(AUC=(rankdata(score + nz)[is_act].sum() - n * (n + 1) / 2) / (n * (Nn - n)), recall10=(pos <= k).sum() / n)
# ---- property baselines inside each target library
allm = [Chem.MolFromSmiles(s) for s in list(P.smiles) + list(D.smiles)]; arom = np.array([rd.CalcNumAromaticRings(m) for m in allm], float); fsp3 = -np.array([rd.CalcFractionCSP3(m) for m in allm])
pairs = pd.read_csv(NP + "positive_pairs.csv"); dm = D.matched_to.map({c: i for i, c in enumerate(P.compound_id)}).values; rows = []; B = 1000
for t, g in pairs.groupby("target"):
    pi = np.array(sorted(set(P.index[P.compound_id.isin(g.compound_id)]))); di = nP + np.where(np.isin(dm, pi))[0]; lib = np.r_[pi, di]; isa = np.r_[np.ones(len(pi), bool), np.zeros(len(di), bool)]; nz = rng.random(len(lib)) * 1e-9
    Q = list(R.index[R.target == t]); ms = scores(Q, lib); ms["[baseline] aromatic rings"] = arom[lib]; ms["[baseline] low Fsp3"] = fsp3[lib]
    for m, s_ in ms.items():
        base = met(s_, isa, nz); row = dict(target=t, n_ref=len(Q), n_pos=len(pi), n_lib=len(lib), method=m, **base)
        if len(pi) >= 10 and m in ("ECFP4 centroid", "ECFP4", "USRCAT", "Gobbi 2D", "ErG", "Random scores", "[baseline] aromatic rings", "[baseline] low Fsp3"):
            ia, idc = np.where(isa)[0], np.where(~isa)[0]; v = []
            for _ in range(B): take = np.r_[rng.choice(ia, len(ia)), rng.choice(idc, len(idc))]; v.append(met(s_[take], isa[take], nz[take])["AUC"])
            row["AUC_lo"], row["AUC_hi"] = np.percentile(v, [2.5, 97.5])
        rows.append(row)
X = pd.DataFrame(rows); X.round(3).to_csv(RES + "4C_per_target.csv", index=False)
big = X[X.n_pos >= 10]; macro = big.groupby("method")[["AUC", "recall10"]].mean().round(3).sort_values("AUC", ascending=False); macro.to_csv(RES + "4C_macro_over_targets_n_ge_10.csv")
print(f"\n4C ({VAR} decoys): targets with >= 10 positives: {sorted(big.target.unique())}"); print(big.pivot(index="method", columns="target", values="AUC").round(3).loc[macro.index].join(macro.add_prefix("macro_")).to_string())
print("\nrecall@10% (random = 0.10):"); print(big.pivot(index="method", columns="target", values="recall10").round(3).loc[macro.index].to_string())
print("\nsmall targets (descriptive, AUC):"); print(X[X.n_pos < 10].pivot_table(index="method", columns=["target", "n_pos"], values="AUC").round(2).to_string())
