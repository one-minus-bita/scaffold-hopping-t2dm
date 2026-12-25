"""Phase 3: 2D and 3D representations for every audited compound.
2D : ECFP4 (bit + count, 2048), MACCS, ErG (rdReducedGraphs), Gobbi 2D pharmacophore (sparse)
3D : up to 25 ETKDGv3 conformers, MMFF94s minimised, USRCAT (60-d) per conformer; PubChem conformer USRCAT kept as a sampling check
Run from the project root:  python src/06_featurize_representations.py [max_conf=25]
"""
import sys, time, os, numpy as np, pandas as pd, scipy.sparse as sp
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import AllChem, MACCSkeys, rdMolDescriptors, rdReducedGraphs, rdFingerprintGenerator
from rdkit.Chem.Pharm2D import Generate, Gobbi_Pharm2D
RDLogger.DisableLog("rdApp.*")
NCONF = int(sys.argv[1]) if len(sys.argv) > 1 else 25; SEED = 42; OUT = "data/processed/features/"

# ---- compound list (same 523 compounds as the Phase 2 audit)
aud = pd.read_csv("results/audit_compound_level.csv", dtype={"compound_id": str})[["compound_id", "name", "group"]]
M = pd.read_csv("data/processed/master_standardized.csv", dtype={"compound_id": str})[["compound_id", "std_smiles", "pubchem_cid"]]
dr = pd.read_csv("data/raw/t2dm_reference_drugs_notebook.csv")
A = pd.DataFrame(dict(compound_id=["N_" + n for n in dr.name], std_smiles=dr.smiles, pubchem_cid=np.nan))
C = aud.merge(pd.concat([M, A]).drop_duplicates("compound_id"), on="compound_id", how="left")
C["mol"] = [Chem.MolFromSmiles(s) for s in C.std_smiles]; C = C[C.mol.notna()].drop_duplicates("compound_id").reset_index(drop=True)
print(len(C), "compounds"); C.drop(columns="mol").to_csv(OUT + "index.csv", index=False)

# ---- 2D
t0 = time.time(); gb = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
ecfp_bit = np.vstack([gb.GetFingerprintAsNumPy(m) for m in C.mol]).astype(np.uint8)
ecfp_cnt = np.vstack([gb.GetCountFingerprintAsNumPy(m) for m in C.mol]).astype(np.uint16)
maccs = np.vstack([np.array(list(MACCSkeys.GenMACCSKeys(m)), dtype=np.uint8) for m in C.mol])
erg = np.vstack([rdReducedGraphs.GetErGFingerprint(m) for m in C.mol]).astype(np.float32)
fac = Gobbi_Pharm2D.factory; rows, cols = [], []
for i, m in enumerate(C.mol):
    on = list(Generate.Gen2DFingerprint(m, fac).GetOnBits()); rows += [i] * len(on); cols += on
gobbi = sp.csr_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)), shape=(len(C), fac.GetSigSize()))
np.savez_compressed(OUT + "fp2d.npz", ecfp_bit=ecfp_bit, ecfp_count=ecfp_cnt, maccs=maccs, erg=erg); sp.save_npz(OUT + "gobbi2d.npz", gobbi)
print(f"2D done in {time.time()-t0:.0f}s | ErG dim {erg.shape[1]} | Gobbi signature size {fac.GetSigSize()}")

# ---- 3D: ETKDGv3 + MMFF94s, USRCAT per conformer
def conformers(m):
    mh = Chem.AddHs(m); ps = AllChem.ETKDGv3(); ps.randomSeed = SEED; ps.pruneRmsThresh = 0.5; ps.numThreads = 0
    try: ps.timeout = 40      # seconds per embedding call (RDKit >= 2023.09); very flexible molecules otherwise stall
    except Exception: pass
    ids = list(AllChem.EmbedMultipleConfs(mh, NCONF, ps))
    if not ids:
        ps.useRandomCoords = True; ids = list(AllChem.EmbedMultipleConfs(mh, NCONF, ps))
    if not ids: return None, []
    res = AllChem.MMFFOptimizeMoleculeConfs(mh, numThreads=0, maxIters=1000, mmffVariant="MMFF94s")
    return mh, [(cid, e) for cid, (flag, e) in zip(ids, res)]
usr, nconf, status, t_s = {}, [], [], []
t0 = time.time()
for i, (cid, m) in enumerate(zip(C.compound_id, C.mol)):
    t1 = time.time()
    try: mh, ce = conformers(m)
    except Exception as e: mh, ce = None, []
    if mh is None or not ce: status.append("failed"); nconf.append(0); t_s.append(time.time() - t1); continue
    heavy = Chem.RemoveHs(mh)
    if heavy.GetNumHeavyAtoms() < 3:                     # USRCAT needs >= 3 heavy atoms
        status.append("too_small"); nconf.append(len(ce)); t_s.append(time.time() - t1); continue
    ordered = sorted(ce, key=lambda x: x[1])
    try:
        usr[cid] = np.vstack([rdMolDescriptors.GetUSRCAT(heavy, confId=c) for c, _ in ordered]).astype(np.float32)
        status.append("ok")
    except Exception as e:
        status.append("usrcat_failed"); nconf.append(0); t_s.append(time.time() - t1); continue
    nconf.append(len(ordered)); t_s.append(time.time() - t1)
    if i % 10 == 0 or t_s[-1] > 30: print(f"  {i}/{len(C)}  {time.time()-t0:.0f}s  last={cid} {t_s[-1]:.0f}s", flush=True)
np.savez_compressed(OUT + "usrcat_etkdg.npz", **usr)
S = C[["compound_id", "name", "group"]].assign(n_conformers=nconf, status=status, seconds=np.round(t_s, 2)); S.to_csv("results/featurization_conformers.csv", index=False)
print(f"3D done in {time.time()-t0:.0f}s | failed: {S[S.status!='ok'].compound_id.tolist()} | conformers median {S.n_conformers.median():.0f}")

# ---- conformer-sampling check against the PubChem 3D conformer (single conformer, from AllMoleculesSDFCombined.sdf)
sdf = os.environ.get("ALLMOLECULES_SDF", "data/raw/AllMoleculesSDFCombined.sdf")   # optional: PubChem 3D conformers of the earlier study; the check is skipped if the file is absent (results/conformer_sampling_check.csv is included)
if os.path.exists(sdf):
    cid2mol = {}
    for r in Chem.SDMolSupplier(sdf, removeHs=False, sanitize=False):
        if r is not None and r.HasProp("PUBCHEM_COMPOUND_CID"):
            try: Chem.SanitizeMol(r); cid2mol.setdefault(r.GetProp("PUBCHEM_COMPOUND_CID"), r)
            except Exception: pass
    ovr = {"C98": "2353", "C62": "8778"}; rows = []
    for cid, pc in zip(C.compound_id, C.pubchem_cid):
        key = ovr.get(cid, str(pc).split(".")[0] if pd.notna(pc) else None)
        if cid in usr and key in cid2mol:
            m3 = Chem.RemoveHs(cid2mol[key])
            if m3.GetNumConformers() == 0: continue
            v = np.array(rdMolDescriptors.GetUSRCAT(m3), dtype=np.float64)
            sims = [rdMolDescriptors.GetUSRScore(v, u.astype(np.float64)) for u in usr[cid]]
            rows.append(dict(compound_id=cid, n_conf=len(sims), best_sim_to_pubchem_conf=max(sims), first_conf_sim=sims[0], n_heavy_pubchem=m3.GetNumHeavyAtoms()))
    pd.DataFrame(rows).round(3).to_csv("results/conformer_sampling_check.csv", index=False); r = pd.DataFrame(rows)
    print(f"PubChem-conformer check on {len(r)} compounds: median best-of-ensemble USRCAT similarity {r.best_sim_to_pubchem_conf.median():.2f}, lowest-energy conformer {r.first_conf_sim.median():.2f}")
