"""Writes data/processed/exp/chemberta_input_exp.csv for run_chemberta_exp.py (run on a computer with huggingface.co access) and molecule_sources.csv.
Columns: id (mol_id), smiles_iso (one RDKit canonical pipeline), smiles_flat (no stereo), smiles_raw (notation exactly as delivered by the source database),
raw_source (ChEMBL / NPASS / COCONUT / approved-drug list), smiles_rand1..3 (RDKit randomised atom orderings, seed 42)."""
import numpy as np, pandas as pd
from rdkit import Chem, rdBase
rdBase.SeedRandomNumberGenerator(42)
O = "data/processed/exp/"; D = "data/expansion/"; T = ["PTPN1","PPARG","GSK3B","AKR1B1","HSD11B1","DPP4","PPARA","PPARD","MGAM"]
M = pd.read_csv(O + "molecules.csv"); raw = {}; src = {}
a = pd.read_csv("data/processed/loco/actives.csv")
from rdkit.Chem.MolStandardize import rdMolStandardize
lf, un = rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger(); sid = dict(zip(M.smi, M.mol_id))
for s in a.smiles:
    k = sid.get(Chem.MolToSmiles(un.uncharge(lf.choose(Chem.MolFromSmiles(s)))))
    if k: raw.setdefault(k, s); src.setdefault(k, "approved-drug list")
Z = pd.read_csv(D + "coconut_pool_props.csv").set_index("identifier").canonical_smiles
for t in T:
    L = pd.read_csv(f"{D}labels_{t}.csv", low_memory=False)
    first = L.dropna(subset=["smiles"]).sort_values("source").groupby("ik14").agg(smiles=("smiles", "first"), source=("source", "first"))   # ChEMBL sorts before NPASS
    for f in ["positives", "inactives", "queries_target"]:
        df = pd.read_csv(f"{O}{t}/{f}.csv")
        for r in df.itertuples():
            if r.ik14 in first.index and r.mol_id not in raw: raw[r.mol_id] = first.smiles[r.ik14]; src[r.mol_id] = first.source[r.ik14]
    de = pd.read_csv(f"{O}{t}/decoys.csv")
    for r in de.itertuples():
        if r.mol_id not in raw and r.decoy_id in Z.index: raw[r.mol_id] = Z[r.decoy_id]; src[r.mol_id] = "COCONUT"
rows = []
for r in M.itertuples():
    m = Chem.MolFromSmiles(r.smi); f = Chem.Mol(m); Chem.RemoveStereochemistry(f)
    rand = [Chem.MolToSmiles(m, doRandom=True, canonical=False) for _ in range(3)]
    rows.append(dict(id=r.mol_id, smiles_iso=Chem.MolToSmiles(m), smiles_flat=Chem.MolToSmiles(f), smiles_raw=raw.get(r.mol_id), raw_source=src.get(r.mol_id),
                     smiles_rand1=rand[0], smiles_rand2=rand[1], smiles_rand3=rand[2]))
X = pd.DataFrame(rows); X.to_csv(O + "chemberta_input_exp.csv", index=False); X[["id", "raw_source"]].to_csv(O + "molecule_sources.csv", index=False)
print(len(X), X.raw_source.value_counts(dropna=False).to_dict(), "| raw!=canonical:", int((X.smiles_raw != X.smiles_iso).sum()))
