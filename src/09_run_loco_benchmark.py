"""Experiment 4A: leave-one-class-out (LOCO) scaffold hopping vs random-split (leave-one-active-out) on 24 approved antidiabetics + property-matched ZINC decoys.
Per fold: queries = actives outside the held-out class; library = held-out actives + the 50 decoys matched to each of them; score = MaxSim (or centroid / RRF).
Metrics: BEDROC(alpha=20, 80.5), EF at 1% and 5% (library sizes are small: EF1% rests on 1-3 compounds, read it with care). Stats: 1000x bootstrap CIs; two-sided Wilcoxon vs ECFP4 across folds, Benjamini-Hochberg."""
import os, sys, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial.distance import cdist
from scipy.stats import wilcoxon, rankdata
from rdkit.Chem import rdMolDescriptors
VAR = os.environ.get("DECOY_VARIANT","ecfp_filtered"); L = "data/processed/loco/" if VAR=="ecfp_filtered" else f"data/processed/loco_{VAR}/"; SFX = "" if VAR=="ecfp_filtered" else "_"+VAR; F = "data/processed/features/"; SEED = 42; rng = np.random.default_rng(SEED)
A = pd.read_csv(L + "actives.csv", dtype={"compound_id": str}); D = pd.read_csv(L + "decoys.csv")
idx = pd.read_csv(F + "index.csv", dtype={"compound_id": str}); row = {c: i for i, c in enumerate(idx.compound_id)}
fp = np.load(F + "fp2d.npz"); gob = sp.load_npz(F + "gobbi2d.npz").tocsr(); u_act = np.load(F + "usrcat_etkdg.npz")
dfp = np.load(L + "decoys_fp2d.npz"); dgob = sp.load_npz(L + "decoys_gobbi.npz").tocsr(); u_dec = np.load(L + "decoys_usrcat.npz")
keep = D.decoy_id.isin(u_dec.files).values; D = D[keep].reset_index(drop=True); dsel = np.where(keep)[0]
print(f"{len(A)} actives, {len(D)} decoys with 3D ({(~keep).sum()} dropped)")
ai = list(range(len(A))); fp = np.load(L + "actives_fp2d.npz"); gob = sp.load_npz(L + "actives_gobbi.npz").tocsr(); u_act = np.load(L + "actives_usrcat.npz")
cat = lambda k: np.vstack([fp[k][ai], dfp[k][dsel]])
bit, cnt, maccs, erg = cat("ecfp_bit").astype(float), cat("ecfp_count").astype(float), cat("maccs").astype(float), cat("erg").astype(float)
G = sp.vstack([gob[ai], dgob[dsel]]).astype(float).tocsr()
U = [u_act[c] for c in A.compound_id] + [u_dec[d] for d in D.decoy_id]; nA, N = len(A), len(A) + len(D)
# ---- similarity of every molecule to each of the 24 actives
def tanimoto(X, Y):
    dot = X @ Y.T; dot = dot.toarray() if sp.issparse(dot) else dot
    nx = np.asarray(X.sum(1)).ravel(); ny = np.asarray(Y.sum(1)).ravel(); return dot / (nx[:, None] + ny[None, :] - dot + 1e-12)
S = {"ECFP4": tanimoto(bit, bit[:nA]), "MACCS": tanimoto(maccs, maccs[:nA]), "Gobbi 2D": tanimoto(G, G[:nA])}
S["ECFP4 (count)"] = np.stack([np.minimum(cnt, cnt[a]).sum(1) / np.maximum(np.maximum(cnt, cnt[a]).sum(1), 1) for a in range(nA)], 1)
nrm = erg / (np.linalg.norm(erg, axis=1, keepdims=True) + 1e-12); S["ErG"] = nrm @ nrm[:nA].T
def usr_matrix(U):
    flat = [np.asarray(u, dtype=np.float64) for u in U]; M = np.zeros((len(U), nA)); cut = np.cumsum([0] + [len(u) for u in flat]); allc = np.vstack(flat)
    for a in range(nA):
        d = cdist(allc, flat[a], "cityblock") / 12.0                    # mean over 12 moments, summed over 5 subsets with unit weights
        M[:, a] = np.maximum.reduceat((1.0 / (1.0 + d)).max(1), cut[:-1])
    return M
S["USRCAT"] = usr_matrix(U)
import os as _os                                                          # optional ChemBERTa-2 (embeddings made locally with chemberta_local/run_chemberta.py)
EMB = _os.environ.get("CHEMBERTA_NPZ", "data/processed/chemberta_embeddings.npz"); HAVE_CB = _os.path.exists(EMB)
if HAVE_CB:
    _z = np.load(EMB, allow_pickle=True); _m = dict(zip(_z["ids"], _z[_os.environ.get("CHEMBERTA_KEY", "emb")])); En = np.vstack([_m["A:" + c] for c in A.compound_id] + [_m["Z:" + d] for d in D.decoy_id]).astype(float)
    En /= np.linalg.norm(En, axis=1, keepdims=True) + 1e-12; S["ChemBERTa-2"] = En @ En[:nA].T
    # mean-pooled transformer embeddings are anisotropic (all pairwise cosines ~0.85): also report the standard unsupervised fix, centring on the library mean before cosine (no labels used)
    Ec = np.vstack([_m["A:" + c] for c in A.compound_id] + [_m["Z:" + d] for d in D.decoy_id]).astype(float); Ec -= Ec.mean(0); Ec /= np.linalg.norm(Ec, axis=1, keepdims=True) + 1e-12; S["ChemBERTa-2 (centred)"] = Ec @ Ec[:nA].T; print("ChemBERTa-2 embeddings loaded:", En.shape)
# sanity check of the vectorised USRCAT score against RDKit
a, b = np.asarray(U[0][0], dtype=float), np.asarray(U[5][0], dtype=float); ours = 1 / (1 + np.abs(a - b).sum() / 12.0)
print("USRCAT score check, RDKit vs ours:", round(rdMolDescriptors.GetUSRScore(a, b), 6), round(ours, 6))
# ---- fold definitions
cls = A.drug_class.values; classes = list(dict.fromkeys(cls)); name2i = {n: i for i, n in enumerate(A.name)}
dmatch = D.matched_to.map(name2i).values
n_dec = np.bincount(dmatch, minlength=nA); testable = n_dec >= 20                  # actives with too few matched decoys are queries only
print("actives that cannot be tested (fewer than 20 matched decoys):", list(A.name[~testable]))                                  # which active each decoy was matched to
BED = (20.0, 80.5)
def bedroc(rank_pos, n_act, N, alpha):                                    # rank_pos: 1-based ranks of actives (Truchon & Bayly 2007; perfect ranking = 1.0, checked)
    ra = n_act / N; s = np.exp(-alpha * rank_pos / N).sum()
    rie = s / (n_act * (1 - np.exp(-alpha)) / (N * (np.exp(alpha / N) - 1)))
    return rie * ra * np.sinh(alpha / 2) / (np.cosh(alpha / 2) - np.cosh(alpha / 2 - alpha * ra)) + 1 / (1 - np.exp(alpha * (1 - ra)))
def ef(rank_pos, n_act, N, frac):
    k = max(1, int(np.ceil(frac * N))); return ((rank_pos <= k).sum() / k) / (n_act / N)
def metrics(score, is_act, tie_noise):                                    # random tie-breaking
    r = rankdata(-(score + tie_noise), method="ordinal"); pos = np.sort(r[is_act]); n, Nn = int(is_act.sum()), len(score)
    return dict(BEDROC20=bedroc(pos, n, Nn, 20.0), BEDROC80=bedroc(pos, n, Nn, 80.5), EF1=ef(pos, n, Nn, .01), EF5=ef(pos, n, Nn, .05))
def method_scores(Q, lib):                                                # all methods for library rows `lib` given query actives Q
    out = {}
    for k in ["ECFP4", "ECFP4 (count)", "MACCS", "Gobbi 2D", "ErG", "USRCAT"] + (["ChemBERTa-2", "ChemBERTa-2 (centred)"] if HAVE_CB else []): out[k] = S[k][lib][:, Q].max(1)
    cb = bit[Q].mean(0); dot = bit[lib] @ cb; out["ECFP4 centroid"] = dot / (bit[lib].sum(1) + (cb ** 2).sum() - dot + 1e-12)
    ce = nrm[Q].mean(0); ce /= np.linalg.norm(ce) + 1e-12; out["ErG centroid"] = nrm[lib] @ ce
    if HAVE_CB: cc = En[Q].mean(0); cc /= np.linalg.norm(cc) + 1e-12; out["ChemBERTa-2 centroid"] = En[lib] @ cc; c2 = Ec[Q].mean(0); c2 /= np.linalg.norm(c2) + 1e-12; out["ChemBERTa-2 (centred) centroid"] = Ec[lib] @ c2
    rr = lambda s: 1.0 / (60 + rankdata(-s, method="average"))
    out["RRF ErG+USRCAT"] = rr(out["ErG"]) + rr(out["USRCAT"]); out["RRF ECFP4+USRCAT"] = rr(out["ECFP4"]) + rr(out["USRCAT"])
    out["Random scores"] = rng.random(len(lib)); return out
def fold_data(test_act):                                                  # library = test actives + their matched decoys
    dec = np.where(np.isin(dmatch, test_act))[0] + nA; lib = np.concatenate([test_act, dec]); return lib, np.r_[np.ones(len(test_act), bool), np.zeros(len(dec), bool)]
rows = []; cache = {}
for scen in ["LOCO", "random (leave-one-active-out)"]:
    for c in classes:
        members = np.where((cls == c) & testable)[0]
        if len(members) == 0: continue
        if scen == "LOCO": units = [(members, np.where(cls != c)[0])]            # queries = every active outside the class (untestable ones included)
        else: units = [(np.array([m]), np.setdiff1d(np.arange(nA), [m])) for m in members]
        per_unit = []
        for test, Q in units:
            lib, is_act = fold_data(test); noise = rng.random(len(lib)) * 1e-9; ms = method_scores(Q, lib)
            cache[(scen, c, tuple(test))] = (lib, is_act, ms, noise)
            per_unit.append({m: metrics(s, is_act, noise) for m, s in ms.items()})
        for m in per_unit[0]: rows.append(dict(scenario=scen, drug_class=c, n_actives=len(members), method=m, **{k: np.mean([u[m][k] for u in per_unit]) for k in ["BEDROC20", "BEDROC80", "EF1", "EF5"]}))
R = pd.DataFrame(rows); R.to_csv(f"results/loco_metrics_per_fold{SFX}.csv", index=False)
# ---- bootstrap CIs (1000x, resampling actives and decoys within each fold) and Wilcoxon vs ECFP4
def boot(scen, method, metric, B=1000):
    out = np.empty(B); keys = [k for k in cache if k[0] == scen]
    for b in range(B):
        vals = []
        for (s_, c, t) in keys:
            lib, is_act, ms, noise = cache[(s_, c, t)]; ia, idc = np.where(is_act)[0], np.where(~is_act)[0]
            take = np.r_[rng.choice(ia, len(ia)), rng.choice(idc, len(idc))]; vals.append(metrics(ms[method][take], is_act[take], noise[take])[metric])
        out[b] = np.mean(vals) if scen == "LOCO" else np.nan
    return out
summ = []; methods = list(R.method.unique())
loco = R[R.scenario == "LOCO"].pivot(index="drug_class", columns="method", values="BEDROC20")
for m in methods:
    sub = R[(R.scenario == "LOCO") & (R.method == m)]; row_ = dict(method=m)
    for k in ["BEDROC20", "BEDROC80", "EF1", "EF5"]: row_[k] = sub[k].mean()
    bs = boot("LOCO", m, "BEDROC20", 1000); row_["BEDROC20_CI_lo"], row_["BEDROC20_CI_hi"] = np.percentile(bs, [2.5, 97.5])
    rnd = R[(R.scenario != "LOCO") & (R.method == m)]; row_["BEDROC20_random_split"] = rnd.BEDROC20.mean()
    big = sub[sub.n_actives >= 2]; row_["BEDROC20_classes_n>=2"] = big.BEDROC20.mean(); row_["n_classes_n>=2"] = len(big)
    if m != "ECFP4":
        diff = loco[m] - loco["ECFP4"]; row_["median_diff_vs_ECFP4"] = diff.median(); row_["n_nonzero_pairs"] = int((diff.abs() > 1e-12).sum())
        try: row_["p_vs_ECFP4"] = wilcoxon(loco[m], loco["ECFP4"], zero_method="wilcox").pvalue
        except ValueError: row_["p_vs_ECFP4"] = np.nan
    summ.append(row_)
T = pd.DataFrame(summ)
p = T.p_vs_ECFP4.values; ok = ~np.isnan(p); o = np.argsort(p[ok]); n = ok.sum(); q = np.full(len(p), np.nan); adj = p[ok][o] * n / (np.arange(n) + 1); adj = np.minimum.accumulate(adj[::-1])[::-1]; tmp = np.empty(n); tmp[o] = np.minimum(adj, 1); q[ok] = tmp
T["q_BH"] = q; T = T.sort_values("BEDROC20", ascending=False); T.round(3).to_csv(f"results/loco_summary{SFX}.csv", index=False)
pd.set_option("display.width", 220); print("\nLOCO summary (mean over 7 held-out classes):"); print(T.round(3).to_string(index=False))
print("\nBEDROC20 by held-out class:"); print(loco[["ECFP4", "ErG", "USRCAT", "RRF ErG+USRCAT", "RRF ECFP4+USRCAT"]].round(2).to_string())
