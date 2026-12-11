"""Experiment 4B: synthetic approved antidiabetics (queries) -> natural products (library). Positives = docking-positive Sci Rep NPs; decoys = property-matched COCONUT NPs (step 13).
(A) pooled retrieval of all docking-positive NPs by each drug class and by all query drugs; (B) PPARG same-pocket vs off-pocket: pocket-B drugs (rosiglitazone, pioglitazone) vs pocket-A drug (troglitazone)."""
import sys, numpy as np, pandas as pd, scipy.sparse as sp
from scipy.spatial.distance import cdist
from scipy.stats import rankdata, wilcoxon
sys.path.insert(0, "src"); exec(open("src/09_run_loco_benchmark.py").read().split("def bedroc")[0].split("import")[0])  # (docstring only)
import os as _o; VAR = _o.environ.get("NP_VARIANT", "base"); rng = np.random.default_rng(42); NP = "data/processed/np4b/" if VAR == "base" else "data/processed/np4b_arom/"; L = "data/processed/loco/"; RES = "results/" if VAR == "base" else "results/arom/"; _o.makedirs(RES, exist_ok=True)
def bedroc(rank_pos, n_act, N, alpha):
    ra = n_act / N; s = np.exp(-alpha * rank_pos / N).sum(); rie = s / (n_act * (1 - np.exp(-alpha)) / (N * (np.exp(alpha / N) - 1)))
    return rie * ra * np.sinh(alpha / 2) / (np.cosh(alpha / 2) - np.cosh(alpha / 2 - alpha * ra)) + 1 / (1 - np.exp(alpha * (1 - ra)))
def metrics(score, is_act, noise):
    r = rankdata(-(score + noise), method="ordinal"); pos = np.sort(r[is_act]); n, N = int(is_act.sum()), len(score)
    ef = lambda f: ((pos <= max(1, int(np.ceil(f * N)))).sum() / max(1, int(np.ceil(f * N)))) / (n / N)
    auc = (rankdata(score + noise)[is_act].sum() - n * (n + 1) / 2) / (n * (N - n))
    return dict(BEDROC20=bedroc(pos, n, N, 20.), BEDROC80=bedroc(pos, n, N, 80.5), EF1=ef(.01), EF5=ef(.05), AUC=auc)
A = pd.read_csv(L + "actives.csv"); P = pd.read_csv(NP + "positives.csv"); D = pd.read_csv(NP + "decoys.csv")
pu, du = np.load(NP + "pos_usrcat.npz"), np.load(NP + "dec_usrcat.npz"); P = P[P.compound_id.isin(pu.files)].reset_index(drop=True); D = D[D.np_decoy_id.isin(du.files)].reset_index(drop=True)
pf, df_ = np.load(NP + "pos_fp2d.npz"), np.load(NP + "dec_fp2d.npz"); keepP = pd.read_csv(NP + "positives.csv").compound_id.isin(pu.files).values; keepD = pd.read_csv(NP + "decoys.csv").np_decoy_id.isin(du.files).values
af, ag, au = np.load(L + "actives_fp2d.npz"), sp.load_npz(L + "actives_gobbi.npz").tocsr(), np.load(L + "actives_usrcat.npz")
pg, dg = sp.load_npz(NP + "pos_gobbi.npz").tocsr()[np.where(keepP)[0]], sp.load_npz(NP + "dec_gobbi.npz").tocsr()[np.where(keepD)[0]]
cat = lambda k: np.vstack([pf[k][keepP], df_[k][keepD]]); nQ, nP, nD = len(A), len(P), len(D); N = nP + nD
print(f"{nQ} query drugs; library {nP} positives + {nD} decoys")
def tanimoto(X, Y):
    dot = X @ Y.T; dot = dot.toarray() if sp.issparse(dot) else dot; nx = np.asarray(X.sum(1)).ravel(); ny = np.asarray(Y.sum(1)).ravel(); return dot / (nx[:, None] + ny[None, :] - dot + 1e-12)
qb, qc, qm, qe = af["ecfp_bit"].astype(float), af["ecfp_count"].astype(float), af["maccs"].astype(float), af["erg"].astype(float)
lb, lc, lm, le = cat("ecfp_bit").astype(float), cat("ecfp_count").astype(float), cat("maccs").astype(float), cat("erg").astype(float); lg = sp.vstack([pg, dg]).astype(float).tocsr(); qg = ag.astype(float)
S = {"ECFP4": tanimoto(lb, qb), "MACCS": tanimoto(lm, qm), "Gobbi 2D": tanimoto(lg, qg)}
S["ECFP4 (count)"] = np.stack([np.minimum(lc, qc[a]).sum(1) / np.maximum(np.maximum(lc, qc[a]).sum(1), 1) for a in range(nQ)], 1)
ln = le / (np.linalg.norm(le, axis=1, keepdims=True) + 1e-12); qn = qe / (np.linalg.norm(qe, axis=1, keepdims=True) + 1e-12); S["ErG"] = ln @ qn.T
U = [pu[c] for c in P.compound_id] + [du[d] for d in D.np_decoy_id]; flat = [np.asarray(u, float) for u in U]; cut = np.cumsum([0] + [len(u) for u in flat]); allc = np.vstack(flat); M = np.zeros((N, nQ))
for a in range(nQ): M[:, a] = np.maximum.reduceat((1.0 / (1.0 + cdist(allc, np.asarray(au[A.compound_id[a]], float), "cityblock") / 12.0)).max(1), cut[:-1])
S["USRCAT"] = M
import os as _os                                                          # optional ChemBERTa-2
EMB = _os.environ.get("CHEMBERTA_NPZ", "data/processed/chemberta_embeddings.npz"); HAVE_CB = _os.path.exists(EMB) and VAR == "base"
if HAVE_CB:
    _z = np.load(EMB, allow_pickle=True); _m = dict(zip(_z["ids"], _z[_os.environ.get("CHEMBERTA_KEY", "emb")])); EL = np.vstack([_m["NP:" + c] for c in P.compound_id] + [_m["ND:" + d] for d in D.np_decoy_id]).astype(float); EQ = np.vstack([_m["A:" + c] for c in A.compound_id]).astype(float)
    EL /= np.linalg.norm(EL, axis=1, keepdims=True) + 1e-12; EQ /= np.linalg.norm(EQ, axis=1, keepdims=True) + 1e-12; S["ChemBERTa-2"] = EL @ EQ.T
    _a = np.vstack([_m["NP:" + c] for c in P.compound_id] + [_m["ND:" + d] for d in D.np_decoy_id] + [_m["A:" + c] for c in A.compound_id]).astype(float); _mu = _a.mean(0)   # centred variant (unsupervised; mean over library + queries)
    ELc = EL * 0 + np.vstack([_m["NP:" + c] for c in P.compound_id] + [_m["ND:" + d] for d in D.np_decoy_id]) - _mu; EQc = np.vstack([_m["A:" + c] for c in A.compound_id]) - _mu
    ELc /= np.linalg.norm(ELc, axis=1, keepdims=True) + 1e-12; EQc /= np.linalg.norm(EQc, axis=1, keepdims=True) + 1e-12; S["ChemBERTa-2 (centred)"] = ELc @ EQc.T; print("ChemBERTa-2 embeddings loaded")
def scores(Q, lib):
    out = {k: S[k][lib][:, Q].max(1) for k in ["ECFP4", "ECFP4 (count)", "MACCS", "Gobbi 2D", "ErG", "USRCAT"] + (["ChemBERTa-2", "ChemBERTa-2 (centred)"] if HAVE_CB else [])}
    cb = lb[Q].mean(0); dot = lb[lib] @ cb; out["ECFP4 centroid"] = dot / (lb[lib].sum(1) + (cb ** 2).sum() - dot + 1e-12)
    ce = qn[Q].mean(0); ce /= np.linalg.norm(ce) + 1e-12; out["ErG centroid"] = ln[lib] @ ce
    if HAVE_CB: cc = EQ[Q].mean(0); cc /= np.linalg.norm(cc) + 1e-12; out["ChemBERTa-2 centroid"] = EL[lib] @ cc; c2 = EQc[Q].mean(0); c2 /= np.linalg.norm(c2) + 1e-12; out["ChemBERTa-2 (centred) centroid"] = ELc[lib] @ c2
    rr = lambda s: 1.0 / (60 + rankdata(-s, method="average")); out["RRF ErG+USRCAT"] = rr(out["ErG"]) + rr(out["USRCAT"]); out["RRF ECFP4+USRCAT"] = rr(out["ECFP4"]) + rr(out["USRCAT"])
    out["Random scores"] = rng.random(len(lib)); return out
def boot_ci(ms, is_act, noise, metric, B=1000):
    ia, idc = np.where(is_act)[0], np.where(~is_act)[0]; res = {m: np.empty(B) for m in ms}
    for b in range(B):
        take = np.r_[rng.choice(ia, len(ia)), rng.choice(idc, len(idc))]
        for m in ms: res[m][b] = metrics(ms[m][take], is_act[take], noise[take])[metric]
    return res
isP = np.r_[np.ones(nP, bool), np.zeros(nD, bool)]; noise = rng.random(N) * 1e-9; lib_all = np.arange(N)
# ---- (A) pooled retrieval of all docking-positive NPs
rowsA = []; bootA = {}
sets = {c: np.where(A.drug_class == c)[0] for c in A.drug_class.unique()}; sets["ALL drugs"] = np.arange(nQ)
for name, Q in sets.items():
    ms = scores(Q, lib_all)
    for m, s in ms.items(): rowsA.append(dict(query_set=name, n_query=len(Q), method=m, **metrics(s, isP, noise)))
    if name == "ALL drugs":
        for metric in ["BEDROC20", "AUC"]: bootA[metric] = boot_ci(ms, isP, noise, metric)
RA = pd.DataFrame(rowsA); RA.to_csv(RES + "4B_pooled_by_query_set.csv", index=False)
sumA = RA[RA.query_set == "ALL drugs"].set_index("method")[["BEDROC20", "BEDROC80", "EF1", "EF5", "AUC"]]
for metric in ["BEDROC20", "AUC"]: sumA[metric + "_CI_lo"] = pd.Series({m: np.percentile(v, 2.5) for m, v in bootA[metric].items()}); sumA[metric + "_CI_hi"] = pd.Series({m: np.percentile(v, 97.5) for m, v in bootA[metric].items()})
sumA.round(3).sort_values("AUC", ascending=False).to_csv(RES + "4B_pooled_all_drugs_summary.csv"); print("\n(A) all query drugs -> docking-positive NPs (library %d, positives %d):" % (N, nP)); print(sumA.round(3).sort_values("AUC", ascending=False).to_string())
# ---- (A2) chemotype confound check: property-only baselines (aromatic rings, Fsp3, ...) -- decoys are matched on MW/logP/HBD/HBA/RotB only
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors as rd
mols = [Chem.MolFromSmiles(x) for x in list(P.smiles) + list(D.smiles)]
base = {"Aromatic ring count": [rd.CalcNumAromaticRings(m) for m in mols], "Fraction sp3 (low = positive)": [-rd.CalcFractionCSP3(m) for m in mols],
        "Ring count": [rd.CalcNumRings(m) for m in mols], "Heavy atoms": [m.GetNumHeavyAtoms() for m in mols], "Stereocentres (low = positive)": [-len(Chem.FindMolChiralCenters(m, includeUnassigned=True)) for m in mols]}
RC = pd.DataFrame({k: metrics(np.asarray(v, float), isP, noise) for k, v in base.items()}).T[["BEDROC20", "EF1", "EF5", "AUC"]]; RC.round(3).to_csv(RES + "4B_property_baselines.csv")
print("\n(A2) property-only baselines (no query information used):"); print(RC.round(3).to_string())
# ---- (B) PPARG same-pocket vs off-pocket
pos_lab = P.labels.fillna("").tolist(); ppA = np.array(["PPARG:A" in l for l in pos_lab]); ppB = np.array(["PPARG:B" in l for l in pos_lab]); both = ppA & ppB; ppA &= ~both; ppB &= ~both
dm = D.matched_to.map({c: i for i, c in enumerate(P.compound_id)}).values; print(f"\nPPARG positives: pocket A {ppA.sum()}, pocket B {ppB.sum()}, both {both.sum()}")
qA, qB = [list(A.name).index("Troglitazone")], [list(A.name).index("Rosiglitazone"), list(A.name).index("Pioglitazone")]
def lib_for(mask):
    pi = np.where(mask)[0]; di = nP + np.where(np.isin(dm, pi))[0]; lib = np.r_[pi, di]; return lib, np.r_[np.ones(len(pi), bool), np.zeros(len(di), bool)]
rowsB = []; diffs = {}
for qn_, Q, same, off in [("troglitazone (pocket A)", qA, ppA, ppB), ("rosiglitazone+pioglitazone (pocket B)", qB, ppB, ppA)]:
    for lab, mask in [("same pocket", same), ("off pocket", off)]:
        lib, ia = lib_for(mask); nz = rng.random(len(lib)) * 1e-9; ms = scores(Q, lib)
        for m, s in ms.items(): rowsB.append(dict(queries=qn_, positives=lab, n_pos=int(ia.sum()), n_lib=len(lib), method=m, **metrics(s, ia, nz)))
RB = pd.DataFrame(rowsB); RB.to_csv(RES + "4B_ppar_same_vs_off_pocket.csv", index=False)
piv = RB.pivot_table(index=["queries", "method"], columns="positives", values="AUC"); piv["same-off"] = piv["same pocket"] - piv["off pocket"]; print("\n(B) PPARG AUC, same pocket vs off pocket:"); print(piv.round(3).loc[:, ["same pocket", "off pocket", "same-off"]].to_string())

# ---- (B2) bootstrap CI for the same-minus-off AUC difference (resampling positives and decoys within each library)
rows = []
for qn_, Q, same, off in [("troglitazone (pocket A)", qA, ppA, ppB), ("rosiglitazone+pioglitazone (pocket B)", qB, ppB, ppA)]:
    libs = {}
    for lab, mask in [("same", same), ("off", off)]:
        lib, ia = lib_for(mask); libs[lab] = (lib, ia, scores(Q, lib), rng.random(len(lib)) * 1e-9)
    B = 1000; dd = {m: np.empty(B) for m in libs["same"][2]}
    for b in range(B):
        a_ = {}
        for lab, (lib, ia, ms, nz) in libs.items():
            i1, i0 = np.where(ia)[0], np.where(~ia)[0]; take = np.r_[rng.choice(i1, len(i1)), rng.choice(i0, len(i0))]; a_[lab] = {m: metrics(ms[m][take], ia[take], nz[take])["AUC"] for m in ms}
        for m in dd: dd[m][b] = a_["same"][m] - a_["off"][m]
    for m, v in dd.items(): rows.append(dict(queries=qn_, method=m, diff_mean=v.mean(), ci_lo=np.percentile(v, 2.5), ci_hi=np.percentile(v, 97.5)))
RD = pd.DataFrame(rows); RD["ci_excludes_0"] = (RD.ci_lo > 0) | (RD.ci_hi < 0); RD.round(3).to_csv(RES + "4B_ppar_same_minus_off_bootstrap.csv", index=False)
print("\n(B2) same-minus-off AUC with 95% bootstrap CI; methods whose CI excludes 0:"); print(RD[RD.ci_excludes_0].round(3).to_string(index=False) if RD.ci_excludes_0.any() else "none")
