"""Features for every molecule in data/processed/exp/molecules.csv (indexed by mol_id):
2D (ECFP4 bit/count, MACCS, ErG, Gobbi 2D pharmacophore) -> exp_fp2d.npz / exp_gobbi.npz ; 3D USRCAT ensembles (25 ETKDGv3 conformers, MMFF94s) -> exp_usrcat.npz (resumable, run with: python 29_expansion_features.py usrcat)."""
import sys, os, numpy as np, pandas as pd, scipy.sparse as sp
from multiprocessing import Pool
from rdkit import Chem
sys.path.insert(0, "src"); import featlib
O = "data/processed/exp/"; M = pd.read_csv(O + "molecules.csv")

def u(s):
    r = featlib.usrcat_ensemble(s)
    if r is None:
        m = Chem.MolFromSmiles(s); Chem.RemoveStereochemistry(m); r = featlib.usrcat_ensemble(Chem.MolToSmiles(m))
    return r

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "usrcat":
        f = O + "exp_usrcat_partial"; os.makedirs(f, exist_ok=True); CH = 200
        for i in range(0, len(M), CH):
            fn = f"{f}/{i:05d}.npz"
            if os.path.exists(fn): continue
            sub = M.iloc[i:i + CH]
            with Pool(2) as p: r = p.map(u, list(sub.smi), chunksize=4)
            np.savez_compressed(fn, **{k: x for k, x in zip(sub.mol_id, r) if x is not None}); print("usrcat", i + CH, flush=True)
        allr = {}
        for fn in sorted(os.listdir(f)): z = np.load(f"{f}/{fn}"); allr.update({k: z[k] for k in z.files})
        np.savez_compressed(O + "exp_usrcat.npz", **allr); print("USRCAT done; failed:", len(M) - len(allr), flush=True)
    else:
        mols = [Chem.MolFromSmiles(s) for s in M.smi]; f, g = featlib.fp2d(mols)
        np.savez_compressed(O + "exp_fp2d.npz", **f); sp.save_npz(O + "exp_gobbi.npz", g); print("2D done", len(M))
