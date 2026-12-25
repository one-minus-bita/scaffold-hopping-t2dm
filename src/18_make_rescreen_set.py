"""ZINC re-screen design (PPARG, pocket B). Deterministic (seed 42), chunked so it fits in memory.
Arm S: top-50 ZINC250k compounds by ECFP4-centroid similarity to the pocket-B reference drugs (rosiglitazone, pioglitazone) -- the best method in 4B/4C.
Arm C: 50 controls, one per Arm-S compound, drawn at random from ZINC250k with the same property profile INCLUDING aromatic ring count
       (MW +-25, cLogP +-0.5, HBD/HBA +-1, RotB +-2, aromatic rings equal, |dFsp3| <= 0.1), outside the top 1% by similarity.
Calibration: rosiglitazone, pioglitazone, troglitazone (Sci Rep docking reference values -6.9, -8.5, -7.9).
Outputs: coded blind list (CSV + 3D SDF) for the user; the unblinding key is written outside the project folder."""
import os, numpy as np, pandas as pd
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
from rdkit.Chem import AllChem, rdMolDescriptors, rdFingerprintGenerator
rng = np.random.default_rng(42); gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
A = pd.read_csv("data/processed/loco/actives.csv").set_index("name"); refs = {n: A.loc[n, "smiles"] for n in ["Rosiglitazone", "Pioglitazone", "Troglitazone"]}
Z = pd.read_csv("data/raw/zinc250k.csv"); Z["smiles"] = Z.smiles.str.strip(); P = pd.read_csv("data/processed/loco/zinc_props.csv")
Z = pd.concat([Z[["smiles"]], P], axis=1).dropna().reset_index(drop=True)
q = np.vstack([gen.GetFingerprintAsNumPy(Chem.MolFromSmiles(refs[n])) for n in ["Rosiglitazone", "Pioglitazone"]]).astype(np.float32); cb = q.mean(0); cb2 = float((cb ** 2).sum())
cache = "data/processed/loco/zinc_rescreen_cache.npz"
if os.path.exists(cache): d = np.load(cache); score, arom, fsp3 = d["score"], d["arom"], d["fsp3"]
else:
    score = np.zeros(len(Z), np.float32); arom = np.zeros(len(Z), np.int16); fsp3 = np.zeros(len(Z), np.float32)
    for s in range(0, len(Z), 5000):
        sm = Z.smiles.values[s:s + 5000]; X = np.zeros((len(sm), 2048), np.float32)
        for k, smi in enumerate(sm):
            m = Chem.MolFromSmiles(smi); X[k] = gen.GetFingerprintAsNumPy(m); arom[s + k] = rdMolDescriptors.CalcNumAromaticRings(m); fsp3[s + k] = rdMolDescriptors.CalcFractionCSP3(m)
        dot = X @ cb; score[s:s + 5000] = dot / (X.sum(1) + cb2 - dot + 1e-12)
    np.savez_compressed(cache, score=score, arom=arom, fsp3=fsp3)
Z["score"], Z["arom"], Z["fsp3"] = score, arom, fsp3
refkeys = {Chem.MolToInchiKey(Chem.MolFromSmiles(s)).split("-")[0] for s in refs.values()}
top = Z.sort_values("score", ascending=False).head(200); keep = [i for i in top.index if Chem.MolToInchiKey(Chem.MolFromSmiles(Z.smiles[i])).split("-")[0] not in refkeys]
S = Z.loc[keep[:50]].copy(); S["arm"] = "similarity"
cut = Z.score.quantile(0.99); pool = Z[(Z.score < cut) & ~Z.index.isin(S.index)]
used, rows = set(), []
for i, a in S.iterrows():
    m = pool[(pool.MW.sub(a.MW).abs() <= 25) & (pool.logP.sub(a.logP).abs() <= .5) & (pool.HBD.sub(a.HBD).abs() <= 1) & (pool.HBA.sub(a.HBA).abs() <= 1) & (pool.RotB.sub(a.RotB).abs() <= 2) & (pool.arom == a.arom) & (pool.fsp3.sub(a.fsp3).abs() <= .1)]
    c = [j for j in m.index if j not in used]
    if not c: raise SystemExit(f"no control for {i}")
    j = int(rng.choice(c)); used.add(j); rows.append(j)
C = Z.loc[rows].copy(); C["arm"] = "control"
cal = pd.DataFrame([dict(smiles=refs[n], arm="calibration:" + n) for n in refs])
allc = pd.concat([S, C, cal], ignore_index=True).sample(frac=1, random_state=42).reset_index(drop=True); allc["code"] = [f"RS{i + 1:03d}" for i in range(len(allc))]
os.makedirs("rescreen", exist_ok=True); os.makedirs("rescreen/key", exist_ok=True)
allc[["code", "smiles"]].to_csv("rescreen/rescreen_compounds_blind.csv", index=False); allc.to_csv("rescreen/key/rescreen_key.csv", index=False)
w = Chem.SDWriter("rescreen/rescreen_compounds_blind.sdf"); bad = []
for r in allc.itertuples():
    m = Chem.AddHs(Chem.MolFromSmiles(r.smiles)); ps = AllChem.ETKDGv3(); ps.randomSeed = 42
    if AllChem.EmbedMolecule(m, ps) != 0: bad.append(r.code); continue
    AllChem.MMFFOptimizeMolecule(m, maxIters=2000); m.SetProp("_Name", r.code); w.write(m)
w.close(); print("compounds:", len(allc), "| arms:", allc.arm.value_counts().to_dict(), "| embedding failures:", bad)
print("similarity arm: MW %.0f (%.0f-%.0f), aromatic rings %.2f | control arm: MW %.0f, aromatic rings %.2f" % (S.MW.mean(), S.MW.min(), S.MW.max(), S.arom.mean(), C.MW.mean(), C.arom.mean()))
print("similarity scores: top-50 %.3f-%.3f | controls %.3f-%.3f" % (S.score.min(), S.score.max(), C.score.min(), C.score.max()))
