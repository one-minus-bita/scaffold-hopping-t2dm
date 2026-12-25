"""Step 2 of the expanded benchmark: per-target query, positive, inactive and decoy sets.

For each target T (9 targets, see TARGETS):
  positives  = natural products (NPASS/COCONUT-with-organism, minus query drugs and ChEMBL max_phase>=1) with a measured
               IC50/Ki/Kd/EC50 <= 10 uM on T (ChEMBL 37 + NPASS 3.0, merged on the InChIKey connectivity layer)
  inactives  = natural products measured > 10 uM on T (same filters)
  decoys     = property-matched COCONUT natural products (organism-annotated, E1/E2-filtered), N_PER per positive:
               |dMW|<=25, |dlogP|<=0.5, |dHBD|<=1, |dHBA|<=1, |dRotB|<=2 and aromatic rings equal, |dFsp3|<=0.1 (relaxed in
               two further tiers); ECFP4 Tanimoto < 0.7 to every positive; never a measured active of T (any source); no reuse in T
  queries    = (a) the 35 approved antidiabetic drugs; (b) up to N_Q potent (pChEMBL >= 7) non-NP ChEMBL actives of T chosen
               by MaxMin diversity picking on ECFP4 (seed 42)
Every molecule is standardised (largest fragment, neutralised); query and library sets are disjoint on the connectivity layer.
Outputs: data/processed/exp/<T>/{positives,inactives,decoys,queries_target}.csv, data/processed/exp/molecules.csv
"""
import os, sys, numpy as np, pandas as pd
from multiprocessing import Pool
from rdkit import Chem, RDLogger, DataStructs
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.SimDivFilters import rdSimDivPickers
RDLogger.DisableLog("rdApp.*")
D, OUT = "data/expansion", "data/processed/exp"; os.makedirs(OUT, exist_ok=True)
TARGETS = ["PTPN1", "PPARG", "GSK3B", "AKR1B1", "HSD11B1", "DPP4", "PPARA", "PPARD", "MGAM"]
N_PER, N_Q, SEED = 12, 50, 42
_lf, _un = rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger()
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def std(smi):
    m = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
    if m is None: return None
    try: m = _un.uncharge(_lf.choose(m)); return Chem.MolToSmiles(m)
    except Exception: return None


def ik14(smi):
    m = Chem.MolFromSmiles(smi); return Chem.MolToInchiKey(m)[:14] if m else None


def props(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return (np.nan,) * 7
    return (Descriptors.MolWt(m), Crippen.MolLogP(m), Lipinski.NumHDonors(m), Lipinski.NumHAcceptors(m),
            rdMolDescriptors.CalcNumRotatableBonds(m), rdMolDescriptors.CalcNumAromaticRings(m), rdMolDescriptors.CalcFractionCSP3(m))


def main():
    rng = np.random.default_rng(SEED)
    q = pd.read_csv("data/processed/loco/actives.csv")
    QK = {ik14(s) for s in q.smiles}
    CLIN = set(pd.read_csv(f"{D}/chembl_clinical_compounds.csv").ik14.dropna()) - {""}
    EXCL = QK | CLIN
    # ---- decoy pool
    cp = f"{D}/coconut_pool_props.csv"
    if os.path.exists(cp): Z = pd.read_csv(cp)
    else:
        c = pd.read_pickle(f"{D}/coconut/coconut_slim.pkl"); c = c[c.has_org & ~c.ik14.isin(EXCL) & c.molecular_weight.between(140, 1010)]
        c = c.drop_duplicates("ik14").reset_index(drop=True); print("COCONUT pool before props:", len(c), flush=True)
        with Pool(2) as p: pr = p.map(props, c.canonical_smiles, chunksize=2000)
        Z = pd.concat([c[["identifier", "canonical_smiles", "ik14"]], pd.DataFrame(pr, columns=["MW", "logP", "HBD", "HBA", "RotB", "Arom", "Fsp3"])], axis=1).dropna()
        Z = Z[Z.MW.between(150, 1000)].reset_index(drop=True); Z.to_csv(cp, index=False)
    print("decoy pool:", len(Z), flush=True)
    ZP = {k: Z[k].values for k in ["MW", "logP", "HBD", "HBA", "RotB", "Arom", "Fsp3"]}
    TIERS = [(25, .5, 1, 1, 2, 0, .1), (50, 1.0, 2, 2, 4, 1, .2), (100, 2.0, 3, 3, 6, 2, .3)]
    reg = {}   # std smiles -> molecule id (global registry of every molecule used anywhere)
    def mid(s):
        if s not in reg: reg[s] = f"M{len(reg):06d}"
        return reg[s]
    for n, s in zip(q.name, q.smiles):
        mid(std(s))
    summary = []
    for t in TARGETS:
        l = pd.read_csv(f"{D}/labels_{t}.csv", low_memory=False)
        all_act_ik = set(l[l.active == 1].ik14.dropna())                    # any measured active of T, NP or not, excluded or not
        npl = l[l.is_np.astype(bool)].copy(); npl["smi"] = npl.smiles.map(std); npl = npl.dropna(subset=["smi"])
        npl["MW"] = npl.smi.map(lambda s: Descriptors.MolWt(Chem.MolFromSmiles(s))); npl = npl[npl.MW.between(150, 1000)]
        u = npl.groupby("ik14").agg(active=("active", "max"), v=("value_nM", "min"), smi=("smi", "first"), n_docs=("n_docs", "sum")).reset_index()
        pos, ina = u[u.active == 1].reset_index(drop=True), u[u.active == 0].reset_index(drop=True)
        used_ik = set(pos.ik14) | set(ina.ik14)
        # queries (b): potent non-NP ChEMBL actives
        qs = l[(l.source == "ChEMBL") & (~l.is_np.astype(bool)) & (l.active == 1) & (l.best_pchembl.fillna(0) >= 7)].copy()
        qs["smi"] = qs.smiles.map(std); qs = qs.dropna(subset=["smi"]); qs["ik14"] = qs.smi.map(ik14)
        qs = qs[~qs.ik14.isin(used_ik) & ~qs.ik14.isin(QK)].drop_duplicates("ik14").reset_index(drop=True)
        qs = qs[qs.smi.map(lambda s: 100 <= Descriptors.MolWt(Chem.MolFromSmiles(s)) <= 1000)].reset_index(drop=True)
        if len(qs) > N_Q:
            fps = [gen.GetFingerprint(Chem.MolFromSmiles(s)) for s in qs.smi]
            pick = list(rdSimDivPickers.MaxMinPicker().LazyBitVectorPick(fps, len(fps), N_Q, seed=SEED)); qs = qs.iloc[sorted(pick)].reset_index(drop=True)
        qs = qs[["molecule_chembl_id", "ik14", "smi", "value_nM", "best_pchembl"]]
        # decoys
        pm = [Chem.MolFromSmiles(s) for s in pos.smi]; pfp = [gen.GetFingerprint(m) for m in pm]; P = [props(s) for s in pos.smi]
        block = (Z.ik14.isin(all_act_ik | used_ik | set(qs.ik14))).values
        usedz = np.zeros(len(Z), bool); dec = []; short = []
        for i, pr in enumerate(P):
            got = 0
            for tier, tt in enumerate(TIERS, 1):
                msk = (~block) & (~usedz)
                for k, (name, tol) in enumerate(zip(["MW", "logP", "HBD", "HBA", "RotB", "Arom", "Fsp3"], tt)):
                    msk &= np.abs(ZP[name] - pr[k]) <= tol
                c = np.where(msk)[0]; rng.shuffle(c)
                for j in c:
                    if got >= N_PER: break
                    m = Chem.MolFromSmiles(Z.canonical_smiles[j])
                    if m is None or max(DataStructs.BulkTanimotoSimilarity(gen.GetFingerprint(m), pfp)) >= 0.7: continue
                    usedz[j] = True; dec.append(dict(decoy_id=Z.identifier[j], ik14=Z.ik14[j], smi=std(Z.canonical_smiles[j]) or Z.canonical_smiles[j],
                                                     matched_to=pos.ik14[i], tier=tier)); got += 1
                if got >= N_PER: break
            if got < N_PER: short.append((pos.ik14[i], got))
        dec = pd.DataFrame(dec)
        d = f"{OUT}/{t}"; os.makedirs(d, exist_ok=True)
        for nm, df in [("positives", pos), ("inactives", ina), ("decoys", dec), ("queries_target", qs)]:
            df = df.copy(); col = "smi"
            df.insert(0, "mol_id", [mid(s) for s in df[col]]); df.to_csv(f"{d}/{nm}.csv", index=False)
        summary.append(dict(target=t, positives=len(pos), pos_1uM=int((pos.v <= 1000).sum()), inactives=len(ina), decoys=len(dec),
                            decoy_tier_counts=str(dec.tier.value_counts().sort_index().to_dict()), positives_short_of_decoys=len(short),
                            queries_target=len(qs), potent_pool=int(((l.source == "ChEMBL") & (~l.is_np.astype(bool)) & (l.active == 1) & (l.best_pchembl.fillna(0) >= 7)).sum())))
        print(summary[-1], flush=True)
    pd.DataFrame(summary).to_csv("results/expansion/benchmark_set_summary.csv", index=False)
    mol = pd.DataFrame([(v, k) for k, v in reg.items()], columns=["mol_id", "smi"]); mol.to_csv(f"{OUT}/molecules.csv", index=False)
    print("unique molecules:", len(mol), flush=True)


if __name__ == "__main__":
    main()
