"""Shared featurisation helpers (same settings as 06_featurize_representations.py)."""
import numpy as np, scipy.sparse as sp
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, MACCSkeys, rdMolDescriptors, rdReducedGraphs, rdFingerprintGenerator
from rdkit.Chem.Pharm2D import Generate, Gobbi_Pharm2D
RDLogger.DisableLog("rdApp.*")
_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048); _fac = Gobbi_Pharm2D.factory
def fp2d(mols):
    bit = np.vstack([_gen.GetFingerprintAsNumPy(m) for m in mols]).astype(np.uint8)
    cnt = np.vstack([_gen.GetCountFingerprintAsNumPy(m) for m in mols]).astype(np.uint16)
    maccs = np.vstack([np.array(list(MACCSkeys.GenMACCSKeys(m)), dtype=np.uint8) for m in mols])
    erg = np.vstack([rdReducedGraphs.GetErGFingerprint(m) for m in mols]).astype(np.float32)
    r, c = [], []
    for i, m in enumerate(mols):
        on = list(Generate.Gen2DFingerprint(m, _fac).GetOnBits()); r += [i] * len(on); c += on
    gob = sp.csr_matrix((np.ones(len(r), dtype=np.uint8), (r, c)), shape=(len(mols), _fac.GetSigSize()))
    return dict(ecfp_bit=bit, ecfp_count=cnt, maccs=maccs, erg=erg), gob
def usrcat_ensemble(smi, nconf=25, seed=42, timeout=20):
    m = Chem.MolFromSmiles(smi)
    if m is None or m.GetNumHeavyAtoms() < 3: return None
    mh = Chem.AddHs(m); ps = AllChem.ETKDGv3(); ps.randomSeed = seed; ps.pruneRmsThresh = 0.5; ps.numThreads = 1; ps.timeout = timeout
    AllChem.EmbedMultipleConfs(mh, nconf, ps); ids = [c.GetId() for c in mh.GetConformers()]
    if not ids:
        ps.useRandomCoords = True; AllChem.EmbedMultipleConfs(mh, nconf, ps); ids = [c.GetId() for c in mh.GetConformers()]
    if not ids: return None
    res = AllChem.MMFFOptimizeMoleculeConfs(mh, numThreads=1, maxIters=1000, mmffVariant="MMFF94s")
    order = [c for c, _ in sorted(zip(ids, [e for _, e in res]), key=lambda x: x[1])]; heavy = Chem.RemoveHs(mh)
    return np.vstack([rdMolDescriptors.GetUSRCAT(heavy, confId=c) for c in order]).astype(np.float32)
