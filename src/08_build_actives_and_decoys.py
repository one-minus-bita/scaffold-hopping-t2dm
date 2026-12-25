"""Build the LOCO benchmark inputs: merged approved-antidiabetic actives with class labels, and property-matched ZINC decoys (50 per active).
Decoy rules (plan 2.2): |dMW|<=25 Da, |dcLogP|<=0.5, |dHBD|<=1, |dHBA|<=1, |dRotB|<=2, ECFP4 Tanimoto < 0.35 to ALL actives, never an active itself, no decoy reused."""
import os, sys, time, numpy as np, pandas as pd, scipy.sparse as sp
from multiprocessing import Pool
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors, rdFingerprintGenerator
sys.path.insert(0, "src"); import featlib
RDLogger.DisableLog("rdApp.*"); SEED, N_PER = 42, 50; VAR = os.environ.get("DECOY_VARIANT","ecfp_filtered"); OUT = "data/processed/loco/" if VAR=="ecfp_filtered" else f"data/processed/loco_{VAR}/"; os.makedirs(OUT, exist_ok=True)
idx = pd.read_csv("data/processed/features/index.csv", dtype={"compound_id": str}); dr = pd.read_csv("data/raw/t2dm_reference_drugs_notebook.csv")
ik = lambda m: Chem.MolToInchiKey(m).split("-")[0]
# ---- actives: the 21 notebook drugs + approved antidiabetics found among the DrugBank/NPASS references
act = [dict(compound_id="N_" + n, name=n, drug_class=c, origin="notebook") for n, c in zip(dr.name, dr.drug_class)]
extra = {"PPARG:D01": ("Troglitazone", "Thiazolidinedione"), "ABCC8:D04": ("Gliquidone", "Sulfonylurea"), "C459": ("Acarbose", "Alpha-glucosidase inhibitor")}
for cid, (n, c) in extra.items(): act.append(dict(compound_id=cid, name=n, drug_class=c, origin="Sci Rep 2025 supplementary"))
# optional user-supplied additions: data/raw/extra_antidiabetics.csv (name, drug_class, smiles)
if os.path.exists("data/raw/extra_antidiabetics.csv"):
    ex = pd.read_csv("data/raw/extra_antidiabetics.csv"); ex = ex[ex.smiles.notna() & (ex.smiles.astype(str).str.len() > 3)]
    for _, r in ex.iterrows(): act.append(dict(compound_id="X_" + r["name"], name=r["name"], drug_class=r.drug_class, origin="user-supplied", smiles=r.smiles))
A = pd.DataFrame(act); smi = dict(zip(idx.compound_id, idx.std_smiles))
A["smiles"] = [r.get("smiles") if isinstance(r.get("smiles"), str) else smi.get(r.compound_id) for _, r in A.iterrows()] if "smiles" in A else [smi.get(c) for c in A.compound_id]
A["mol"] = [Chem.MolFromSmiles(s) for s in A.smiles]; A["ik"] = [ik(m) for m in A.mol]
A = A.drop_duplicates("ik"); A = A[~A.name.str.lower().duplicated()].reset_index(drop=True)   # same drug can differ in ring-chain form (DrugBank acarbose is open-chain): keep first = notebook / Sci Rep PubChem form
print(f"{len(A)} unique actives"); print(A.groupby("drug_class").name.apply(lambda s: f"{len(s)}: " + ", ".join(s)).to_string())
A.drop(columns=["mol"]).to_csv(OUT + "actives.csv", index=False)
import featlib
_f2, _g = featlib.fp2d(list(A.mol)); np.savez_compressed(OUT + "actives_fp2d.npz", **_f2); sp.save_npz(OUT + "actives_gobbi.npz", _g)
def _u(s):
    r = featlib.usrcat_ensemble(s)
    if r is None:                                                      # e.g. ertugliflozin: embedding fails with stereo, retry without (as in step 06)
        m = Chem.MolFromSmiles(s); Chem.RemoveStereochemistry(m); r = featlib.usrcat_ensemble(Chem.MolToSmiles(m))
    return r
np.savez_compressed(OUT + "actives_usrcat.npz", **{c: _u(s) for c, s in zip(A.compound_id, A.smiles)})
# ---- ZINC pool properties
Z = pd.read_csv("data/raw/zinc250k.csv"); Z["smiles"] = Z.smiles.str.strip()
cache = "data/processed/loco/zinc_props.csv"
if os.path.exists(cache): P = pd.read_csv(cache)
else:
    rows = []
    for s in Z.smiles:
        m = Chem.MolFromSmiles(s)
        rows.append((Descriptors.MolWt(m), Crippen.MolLogP(m), Lipinski.NumHDonors(m), Lipinski.NumHAcceptors(m), rdMolDescriptors.CalcNumRotatableBonds(m)) if m else (np.nan,) * 5)
    P = pd.DataFrame(rows, columns=["MW", "logP", "HBD", "HBA", "RotB"]); P.to_csv(cache, index=False)
Z = pd.concat([Z[["smiles"]], P], axis=1).dropna().reset_index(drop=True); print("ZINC pool:", len(Z))
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048); afp = [gen.GetFingerprint(m) for m in A.mol]; aik = set(A.ik)
rng = np.random.default_rng(SEED); used = set(); decoys = []; short = []
TIERS = [(25, .5, 1, 1, 2), (50, 1.0, 2, 2, 4), (100, 2.0, 3, 3, 6)]          # tier 1 = plan tolerances; 2 and 3 are documented relaxations for drugs outside ZINC250k's property space
for i, a in A.iterrows():
    mw, lp, hd, ha, rb = Descriptors.MolWt(a.mol), Crippen.MolLogP(a.mol), Lipinski.NumHDonors(a.mol), Lipinski.NumHAcceptors(a.mol), rdMolDescriptors.CalcNumRotatableBonds(a.mol)
    got = 0; avail = []
    for tier, (tm, tl, th, tha, tr) in enumerate(TIERS, 1):
        ok = Z[(Z.MW.sub(mw).abs() <= tm) & (Z.logP.sub(lp).abs() <= tl) & (Z.HBD.sub(hd).abs() <= th) & (Z.HBA.sub(ha).abs() <= tha) & (Z.RotB.sub(rb).abs() <= tr)]
        cand = ok.index.values.copy(); rng.shuffle(cand); avail.append(len(ok))
        for j in cand:
            if j in used: continue
            m = Chem.MolFromSmiles(Z.smiles[j])
            if ik(m) in aik: continue
            if VAR == "ecfp_filtered" and max(DataStructs.BulkTanimotoSimilarity(gen.GetFingerprint(m), afp)) >= 0.35: continue
            used.add(j); decoys.append(dict(decoy_id=f"ZD{len(decoys):05d}", smiles=Z.smiles[j], matched_to=a["name"], matched_class=a.drug_class, match_tier=tier, MW=Z.MW[j], logP=Z.logP[j], HBD=Z.HBD[j], HBA=Z.HBA[j], RotB=Z.RotB[j])); got += 1
            if got == N_PER: break
        if got == N_PER: break
    if got < N_PER: short.append((a["name"], got, avail))
D = pd.DataFrame(decoys); D.to_csv(OUT + "decoys.csv", index=False)
print(D.groupby("match_tier").size().to_dict(), "decoys per tier"); print(f"{len(D)} decoys; actives with fewer than {N_PER} decoys (name, n, candidates per tier): {short}")
# matching quality
a_prop = pd.DataFrame([dict(name=a["name"], MW=Descriptors.MolWt(a.mol), logP=Crippen.MolLogP(a.mol)) for _, a in A.iterrows()]).set_index("name")
D["dMW"] = D.MW - D.matched_to.map(a_prop.MW); D["dlogP"] = D.logP - D.matched_to.map(a_prop.logP); print("decoy-active property offsets: mean dMW %.1f, mean dlogP %.2f" % (D.dMW.mean(), D.dlogP.mean()))
# ---- decoy features (2D now; 3D in parallel)
dm = [Chem.MolFromSmiles(s) for s in D.smiles]; f2, gob = featlib.fp2d(dm); np.savez_compressed(OUT + "decoys_fp2d.npz", **f2); sp.save_npz(OUT + "decoys_gobbi.npz", gob)
t0 = time.time()
with Pool(2) as p: res = p.map(featlib.usrcat_ensemble, list(D.smiles), chunksize=20)
ok3 = {did: r for did, r in zip(D.decoy_id, res) if r is not None}; np.savez_compressed(OUT + "decoys_usrcat.npz", **ok3)
print(f"decoy 3D done in {time.time()-t0:.0f}s: {len(ok3)}/{len(D)} embedded")
