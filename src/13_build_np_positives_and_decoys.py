"""Experiment 4B inputs. Positives = Sci Rep 2025 natural products that are docking-positive (affinity <= weakest same-pocket reference drug; rule audited in 02).
Decoys = property-matched natural products from COCONUT (data/raw/coconut_or_np_pool_full.csv; MW 150-1000), DUD-E style: |dMW|<=25, |dlogP|<=0.5, |dHBD|<=1, |dHBA|<=1, |dRotB|<=2
(relaxed tiers as in step 08). Decoys with ECFP4 Tanimoto >= 0.7 to any positive are removed (the Sci Rep compounds are themselves in COCONUT). N_PER decoys per positive."""
import os, sys, numpy as np, pandas as pd, scipy.sparse as sp
from multiprocessing import Pool
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors, rdFingerprintGenerator
RDLogger.DisableLog("rdApp.*"); sys.path.insert(0, "src"); import featlib
VAR = os.environ.get("NP_VARIANT", "base"); N_PER, SEED = 12, 42; BASE = "data/processed/np4b/"; OUT = BASE if VAR == "base" else "data/processed/np4b_arom/"; os.makedirs(OUT, exist_ok=True)
# NP_VARIANT=arom: decoys are ALSO matched on aromatic ring count and Fsp3 (control for the chemotype confound found in 4B); positives and cached 3D features are reused from the base run
# ---- positives
d = pd.read_csv("data/processed/docking_long.csv"); ok = d[d.dock_status == "ok"]
isref = (ok.source == "DrugBank_reference") | ((ok.target == "ABCC8") & (ok.compound_id == "Z01")); ref, cand = ok[isref], ok[~isref]
rows = []
for r in cand.itertuples():
    rr = ref[(ref.target == r.target) & (ref.pocket == r.pocket)]
    if len(rr) and r.affinity <= rr.affinity.max(): rows.append((r.compound_id, r.target, r.pocket, r.affinity))
pairs = pd.DataFrame(rows, columns=["compound_id", "target", "pocket", "affinity"]); pairs.to_csv(OUT + "positive_pairs.csv", index=False)
M = pd.read_csv("data/processed/master_standardized.csv").set_index("compound_id")
P = pairs.groupby("compound_id").apply(lambda g: ";".join(sorted(set(g.target + ":" + g.pocket)))).rename("labels").reset_index()
P["name"] = P.compound_id.map(M.name); P["smiles"] = P.compound_id.map(M.std_smiles); P = P.dropna(subset=["smiles"]).reset_index(drop=True)
P["mol"] = [Chem.MolFromSmiles(s) for s in P.smiles]; print("positives:", len(P), "pairs:", len(pairs), flush=True)
# ---- pool properties
def props(s):
    m = Chem.MolFromSmiles(s)
    return (Descriptors.MolWt(m), Crippen.MolLogP(m), Lipinski.NumHDonors(m), Lipinski.NumHAcceptors(m), rdMolDescriptors.CalcNumRotatableBonds(m)) if m else (np.nan,) * 5
cache = BASE + "pool_props.csv"
Z = pd.read_csv("data/raw/coconut_or_np_pool_full.csv"); Z = Z[Z.molecular_weight.between(150, 700)].reset_index(drop=True)
if os.path.exists(cache): PP = pd.read_csv(cache)
else:
    with Pool(2) as p: PP = pd.DataFrame(p.map(props, Z.canonical_smiles, chunksize=2000), columns=["MW", "logP", "HBD", "HBA", "RotB"])
    PP.to_csv(cache, index=False)
if VAR == "arom":
    def extra(s):
        m = Chem.MolFromSmiles(s); return (rdMolDescriptors.CalcNumAromaticRings(m), rdMolDescriptors.CalcFractionCSP3(m)) if m else (np.nan,) * 2
    ec = BASE + "pool_props_extra.csv"
    if os.path.exists(ec): EX = pd.read_csv(ec)
    else:
        with Pool(2) as p: EX = pd.DataFrame(p.map(extra, Z.canonical_smiles, chunksize=2000), columns=["Arom", "Fsp3"])
        EX.to_csv(ec, index=False)
    PP = pd.concat([PP, EX], axis=1)
Z = pd.concat([Z[["identifier", "canonical_smiles"]].rename(columns={"identifier": "decoy_id", "canonical_smiles": "smiles"}), PP], axis=1).dropna().reset_index(drop=True); print("pool:", len(Z), flush=True)
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048); pfp = [gen.GetFingerprint(m) for m in P.mol]
TIERS = [(25, .5, 1, 1, 2), (50, 1.0, 2, 2, 4), (100, 2.0, 3, 3, 6)]
if VAR == "arom": TIERS = [t + e for t, e in zip(TIERS, [(0, .1), (1, .2), (2, .3)])]       # tier 1 = exact aromatic ring count, |dFsp3| <= 0.1
rng = np.random.default_rng(SEED); used = set(); dec = []; short = []
for i, a in P.iterrows():
    ar, fs = rdMolDescriptors.CalcNumAromaticRings(a.mol), rdMolDescriptors.CalcFractionCSP3(a.mol)
    mw, lp, hd, ha, rb = Descriptors.MolWt(a.mol), Crippen.MolLogP(a.mol), Lipinski.NumHDonors(a.mol), Lipinski.NumHAcceptors(a.mol), rdMolDescriptors.CalcNumRotatableBonds(a.mol); got = 0
    for tier, tt in enumerate(TIERS, 1):
        tm, tl, th, tha, tr = tt[:5]; msk = (Z.MW.sub(mw).abs() <= tm) & (Z.logP.sub(lp).abs() <= tl) & (Z.HBD.sub(hd).abs() <= th) & (Z.HBA.sub(ha).abs() <= tha) & (Z.RotB.sub(rb).abs() <= tr)
        if VAR == "arom": msk &= (Z.Arom.sub(ar).abs() <= tt[5]) & (Z.Fsp3.sub(fs).abs() <= tt[6])
        c = Z[msk].index.values.copy(); rng.shuffle(c)
        for j in c:
            if got >= N_PER: break
            if j in used: continue
            m = Chem.MolFromSmiles(Z.smiles[j])
            if max(DataStructs.BulkTanimotoSimilarity(gen.GetFingerprint(m), pfp)) >= 0.7: continue
            used.add(j); dec.append(dict(Z.loc[j], matched_to=a.compound_id, tier=tier)); got += 1
        if got >= N_PER: break
    if got < N_PER: short.append((a["name"], got))
D = pd.DataFrame(dec).rename(columns={"MW": "MW", "logP": "logP"}); D.insert(0, "np_decoy_id", [("ND" if VAR == "base" else "NA") + f"{i:05d}" for i in range(len(D))])
D.to_csv(OUT + "decoys.csv", index=False); P.drop(columns=["mol"]).to_csv(OUT + "positives.csv", index=False)
print(len(D), "decoys; tiers:", D.tier.value_counts().to_dict(), "| positives with <", N_PER, ":", short, flush=True)
pm = np.array([Descriptors.MolWt(m) for m in P.mol]); print("dMW(decoy-active) mean", round(float(np.mean(D.MW.values - pm[D.matched_to.map({c: i for i, c in enumerate(P.compound_id)}).values])), 2), flush=True)
# ---- features
def feats(smiles, tag):
    mols = [Chem.MolFromSmiles(s) for s in smiles]; f, g = featlib.fp2d(mols); np.savez_compressed(OUT + f"{tag}_fp2d.npz", **f); sp.save_npz(OUT + f"{tag}_gobbi.npz", g)
if VAR == "base": feats(P.smiles, "pos")
else:
    import shutil
    for f in ["pos_fp2d.npz", "pos_gobbi.npz", "pos_usrcat.npz", "positive_pairs.csv"]: shutil.copy(BASE + f, OUT + f)
feats(D.smiles, "dec"); print("2D features done", flush=True)
def u(s):
    r = featlib.usrcat_ensemble(s)
    if r is None:
        m = Chem.MolFromSmiles(s); Chem.RemoveStereochemistry(m); r = featlib.usrcat_ensemble(Chem.MolToSmiles(m))
    return r
if VAR == "base":
    with Pool(2) as p: ur = p.map(u, list(P.smiles), chunksize=4)
    np.savez_compressed(OUT + "pos_usrcat.npz", **{c: x for c, x in zip(P.compound_id, ur) if x is not None})
cached = {}
if VAR != "base":                                                          # reuse conformer-based USRCAT of molecules already embedded in the base run (keyed by COCONUT identifier)
    _bd = pd.read_csv(BASE + "decoys.csv"); _bu = np.load(BASE + "dec_usrcat.npz"); cached = {r.decoy_id: _bu[r.np_decoy_id] for r in _bd.itertuples() if r.np_decoy_id in _bu.files}
todo = [i for i in range(len(D)) if D.decoy_id[i] not in cached]; print("USRCAT: reused", len(D) - len(todo), "computing", len(todo), flush=True)
with Pool(2) as p: new = p.map(u, [D.smiles[i] for i in todo], chunksize=8)
res = {D.decoy_id[i]: x for i, x in zip(todo, new)}; ur = [cached[d] if d in cached else res[d] for d in D.decoy_id]
np.savez_compressed(OUT + "dec_usrcat.npz", **{c: x for c, x in zip(D.np_decoy_id, ur) if x is not None}); print("USRCAT done; failed:", sum(x is None for x in ur), flush=True)
