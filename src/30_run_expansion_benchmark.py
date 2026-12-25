"""Step 3: per-target retrieval benchmark on experimentally measured natural-product activities.

For each target T and query regime (approved35 = the 35 approved antidiabetics; target = up to 50 potent ChEMBL actives of T):
  methods = 14 (max-similarity fusion: ECFP4 bits, ECFP4 counts, MACCS, Gobbi 2D, ErG, USRCAT, ChemBERTa-2, ChemBERTa-2 centred;
            centroids: ECFP4, ErG, ChemBERTa-2, ChemBERTa-2 centred; reciprocal-rank fusion: ErG+USRCAT, ECFP4+USRCAT) + random
  libraries = full (positives vs measured inactives + matched decoys), decoy (positives vs matched decoys), measured (positives vs measured inactives only)
  metrics   = BEDROC(alpha=20), EF5, AUC
  uncertainty: per-target molecule bootstrap CI; macro-average over targets with a target-FAMILY cluster bootstrap
               (PPARG/PPARA/PPARD resampled together, because they share ligands).
Methods whose features are missing (USRCAT before exp_usrcat.npz exists; ChemBERTa-2 before exp_chemberta.npz exists) are skipped.
Env: POTENCY=10 (positives defined at 10 uM, default) or 1 (positives restricted to measured <= 1 uM; inactives/decoys unchanged).
"""
import os, sys, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial.distance import cdist
from scipy.stats import rankdata

O = "data/processed/exp/"; RES = "results/expansion/"; os.makedirs(RES, exist_ok=True)
TARGETS = ["PTPN1", "PPARG", "GSK3B", "AKR1B1", "HSD11B1", "DPP4", "PPARA", "PPARD", "MGAM"]
FAMILY = {t: ("PPAR" if t.startswith("PPAR") else t) for t in TARGETS}
POT = float(os.environ.get("POTENCY", "10")); TAG = "" if POT == 10 else f"_{int(POT)}uM"
SEED, B_T, B_M = 42, 500, 5000
rng = np.random.default_rng(SEED)


def bedroc(rank_pos, n_act, N, alpha):
    ra = n_act / N; s = np.exp(-alpha * rank_pos / N).sum(); rie = s / (n_act * (1 - np.exp(-alpha)) / (N * (np.exp(alpha / N) - 1)))
    return rie * ra * np.sinh(alpha / 2) / (np.cosh(alpha / 2) - np.cosh(alpha / 2 - alpha * ra)) + 1 / (1 - np.exp(alpha * (1 - ra)))


def metrics(score, is_act, noise):
    r = rankdata(-(score + noise), method="ordinal"); pos = np.sort(r[is_act]); n, N = int(is_act.sum()), len(score)
    k = max(1, int(np.ceil(.05 * N))); ef5 = ((pos <= k).sum() / k) / (n / N)
    auc = (rankdata(score + noise)[is_act].sum() - n * (n + 1) / 2) / (n * (N - n))
    return dict(BEDROC20=bedroc(pos, n, N, 20.), EF5=ef5, AUC=auc)


def tanimoto(X, Y):
    dot = X @ Y.T; dot = dot.toarray() if sp.issparse(dot) else dot
    nx = np.asarray(X.sum(1)).ravel(); ny = np.asarray(Y.sum(1)).ravel(); return dot / (nx[:, None] + ny[None, :] - dot + 1e-12)


def main():
    M = pd.read_csv(O + "molecules.csv"); ix = {m: i for i, m in enumerate(M.mol_id)}
    f2 = np.load(O + "exp_fp2d.npz"); G = sp.load_npz(O + "exp_gobbi.npz").tocsr()
    bit, cnt, mac, erg = f2["ecfp_bit"].astype(float), f2["ecfp_count"].astype(float), f2["maccs"].astype(float), f2["erg"].astype(float)
    ergn = erg / (np.linalg.norm(erg, axis=1, keepdims=True) + 1e-12); Gf = G.astype(float)
    U = None
    if os.path.exists(O + "exp_usrcat.npz"):
        zz = np.load(O + "exp_usrcat.npz"); U = {k: np.asarray(zz[k], float) for k in zz.files}
    CB = None
    if os.path.exists(O + "exp_chemberta.npz"):
        z = np.load(O + "exp_chemberta.npz", allow_pickle=True); cm = dict(zip(z["ids"], z["emb"])); CB = np.vstack([cm[m] for m in M.mol_id]).astype(float)
    approved = pd.read_csv("data/processed/loco/actives.csv"); sm = dict(zip(M.smi, M.mol_id))
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize
    lf, un = rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger()
    qa = [sm[Chem.MolToSmiles(un.uncharge(lf.choose(Chem.MolFromSmiles(s))))] for s in approved.smiles]
    print("3D:", U is not None, "| ChemBERTa-2:", CB is not None, flush=True)

    def usr_sim(lib, q):
        have = [i for i, l in enumerate(lib) if l in U]; flat = [U[lib[i]] for i in have]; cut = np.cumsum([0] + [len(x) for x in flat]); allc = np.vstack(flat)
        out = np.zeros((len(lib), len(q)))
        for j, a in enumerate(q):
            out[have, j] = np.maximum.reduceat((1.0 / (1.0 + cdist(allc, U[a], "cityblock") / 12.0)).max(1), cut[:-1])
        return out

    def score_all(lib, q):
        L, Q = [ix[m] for m in lib], [ix[m] for m in q]; out = {}
        out["ECFP4"] = tanimoto(bit[L], bit[Q]).max(1)
        out["ECFP4 (count)"] = np.stack([np.minimum(cnt[L], cnt[a]).sum(1) / np.maximum(np.maximum(cnt[L], cnt[a]).sum(1), 1) for a in Q], 1).max(1)
        out["MACCS"] = tanimoto(mac[L], mac[Q]).max(1); out["Gobbi 2D"] = tanimoto(Gf[L], Gf[Q]).max(1); out["ErG"] = (ergn[L] @ ergn[Q].T).max(1)
        cb = bit[Q].mean(0); dot = bit[L] @ cb; out["ECFP4 centroid"] = dot / (bit[L].sum(1) + (cb ** 2).sum() - dot + 1e-12)
        ce = ergn[Q].mean(0); ce /= np.linalg.norm(ce) + 1e-12; out["ErG centroid"] = ergn[L] @ ce
        if U is not None: out["USRCAT"] = usr_sim(lib, q).max(1)
        if CB is not None:
            mu = CB[[ix[m] for m in lib] + Q].mean(0)
            for nm, E in [("ChemBERTa-2", CB), ("ChemBERTa-2 (centred)", CB - mu)]:
                En = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-12); out[nm] = (En[L] @ En[Q].T).max(1)
                c = En[Q].mean(0); c /= np.linalg.norm(c) + 1e-12; out[nm + " centroid"] = En[L] @ c
        out["Random"] = rng.random(len(lib)); return out      # single draw only used as a placeholder; replaced by a 100-draw mean below

    def add_rrf(sc):
        if "USRCAT" in sc:
            rr = lambda v: 1.0 / (60 + rankdata(-v, method="average"))
            sc["RRF ErG+USRCAT"] = rr(sc["ErG"]) + rr(sc["USRCAT"]); sc["RRF ECFP4+USRCAT"] = rr(sc["ECFP4"]) + rr(sc["USRCAT"])
        return sc

    rows, libs = [], {}
    for t in TARGETS:
        d = O + t + "/"; P, I, De, Qt = [pd.read_csv(d + f + ".csv") for f in ["positives", "inactives", "decoys", "queries_target"]]
        if POT < 10: P = P[P.v <= POT * 1000]
        libs[t] = dict(P=list(P.mol_id), I=list(I.mol_id), D=list(De.mol_id), Q={"approved35": qa, "target": list(Qt.mol_id)})
    for t in TARGETS:
        s = libs[t]
        for regime, q in s["Q"].items():
            allib = s["P"] + s["I"] + s["D"]; base = score_all(allib, q); nP, nI = len(s["P"]), len(s["I"])
            for libname, parts in [("full", ["I", "D"]), ("decoy", ["D"]), ("measured", ["I"])]:
                neg = [m for p in parts for m in s[p]]
                if libname == "measured" and len(neg) < 10: continue
                lib = s["P"] + neg; y = np.r_[np.ones(len(s["P"]), bool), np.zeros(len(neg), bool)]
                if y.sum() < 5: continue
                sel = np.r_[np.arange(nP), (np.arange(nP, nP + nI) if "I" in parts else []), (np.arange(nP + nI, len(allib)) if "D" in parts else [])].astype(int)
                sc = add_rrf({k: v[sel] for k, v in base.items()}); noise = rng.random(len(lib)) * 1e-9
                for mth, v in sc.items():
                    ia, idc = np.where(y)[0], np.where(~y)[0]; bs = []
                    if mth == "Random":                                        # expectation over 100 random score vectors
                        dd = [metrics(rng.random(len(lib)), y, noise) for _ in range(100)]
                        rows.append(dict(target=t, regime=regime, library=libname, method=mth, n_pos=int(y.sum()), n_lib=len(lib), n_query=len(q),
                                         AUC_lo=np.nan, AUC_hi=np.nan, **{k: float(np.mean([x[k] for x in dd])) for k in dd[0]})); continue
                    mm = metrics(v, y, noise)
                    for _ in range(B_T // 5):                                  # cheap molecule bootstrap (100 draws) for per-target CIs
                        take = np.r_[rng.choice(ia, len(ia)), rng.choice(idc, len(idc))]; bs.append(metrics(v[take], y[take], noise[take])["AUC"])
                    rows.append(dict(target=t, regime=regime, library=libname, method=mth, n_pos=int(y.sum()), n_lib=len(lib), n_query=len(q),
                                     AUC_lo=np.percentile(bs, 2.5), AUC_hi=np.percentile(bs, 97.5), **mm))
        print("done", t, flush=True)
    R = pd.DataFrame(rows); R.to_csv(RES + f"expansion_per_target{TAG}.csv", index=False)
    # ---- macro-average over targets with family-cluster bootstrap
    out = []
    fam = pd.Series(FAMILY)
    for (regime, libname), g in R.groupby(["regime", "library"]):
        piv = {k: g.pivot(index="target", columns="method", values=k) for k in ["BEDROC20", "EF5", "AUC"]}
        ts = list(piv["AUC"].index); fams = sorted(set(fam[ts])); members = {f: [t for t in ts if fam[t] == f] for f in fams}
        for k in ["BEDROC20", "EF5", "AUC"]:
            pm = piv[k]; mean = pm.mean(); boots = []
            for _ in range(B_M // 5):
                pick = rng.choice(fams, len(fams)); tt = [t for f in pick for t in members[f]]; boots.append(pm.loc[tt].mean())
            bb = pd.DataFrame(boots)
            for mth in pm.columns:
                dr = bb[mth] - bb["Random"]
                out.append(dict(regime=regime, library=libname, metric=k, method=mth, macro=mean[mth], lo=bb[mth].quantile(.025), hi=bb[mth].quantile(.975),
                                p_vs_random=(np.nan if mth == "Random" else float(min(1.0, 2 * min((dr <= 0).mean(), (dr >= 0).mean())))), n_targets=len(ts)))
    pd.DataFrame(out).to_csv(RES + f"expansion_macro{TAG}.csv", index=False); print("saved")


if __name__ == "__main__":
    main()
