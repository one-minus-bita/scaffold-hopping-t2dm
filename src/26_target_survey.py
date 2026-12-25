"""Survey candidate T2DM targets: how many measured natural-product (NP) actives and inactives?

Active   = IC50/Ki/Kd/EC50 <= 10 uM (relation '=', '<' or '<=').
Inactive = measured > 10 uM (relation '=' with value > 10 uM, or '>' / '>=' with value >= 10 uM).
Compounds with both active and inactive records are labelled by the median of '=' values
(censored values only if no '=' value exists). Records with a ChEMBL data_validity_comment
are dropped. NP definition (strict): the compound's InChIKey connectivity layer (first 14 characters)
occurs in a curated natural-product database that records source organisms: NPASS 3.0 and, when
data/expansion/coconut_ik14.txt exists, COCONUT. The ChEMBL natural_product flag is NOT used: it also
marks synthetic drugs (e.g. dapagliflozin, saxagliptin) and NP-derived compounds. NPASS records on the
same human target (UniProt accession) are added; sources are merged on the InChIKey connectivity layer.

Exclusion cascade (applied after the NP-database test, because organism-annotated NPASS/COCONUT entries still contain
synthetic drugs such as rosiglitazone, pioglitazone and metformin):
  E1  the 35 approved antidiabetic query drugs (data/processed/loco/actives.csv) are never positives or decoys;
  E2  every ChEMBL compound with max_phase >= 1 (data/expansion/chembl_clinical_compounds.csv) is excluded
      (conservative: also removes a few genuine NPs that reached clinical trials, e.g. resveratrol, curcumin).

Output: results/expansion/target_survey.csv, data/expansion/labels_<TARGET>.csv
"""
import os, glob
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
D = "data/expansion"
os.makedirs("results/expansion", exist_ok=True)
CUT = 10000.0  # nM (10 uM)

UNIPROT = {"PTPN1": "P18031", "PPARG": "P37231", "DPP4": "P27487", "SGLT2": "P31639",
           "FFAR1": "O14842", "AKR1B1": "P15121", "GSK3B": "P49841", "HSD11B1": "P28845",
           "INSR": "P06213", "AMY2A": "P04746", "MGAM": "O43451", "GCK": "P35557",
           "PPARA": "Q07869", "PPARD": "Q03181"}
UNITS = {"nM": 1.0, "uM": 1e3, "µM": 1e3, "mM": 1e6, "M": 1e9, "pM": 1e-3}


def ik14(ik):
    return ik[:14] if isinstance(ik, str) and len(ik) >= 14 else None


def label_table(df):
    """df: molecule_key, value_nM, relation  ->  one row per molecule with label active/inactive."""
    rows = []
    for key, g in df.groupby("molecule_key"):
        eq = g[g.relation == "="].value_nM
        if len(eq):
            v = float(np.median(eq)); lab = int(v <= CUT)
        else:
            lt = g[g.relation.isin(["<", "<="])].value_nM
            gt = g[g.relation.isin([">", ">="])].value_nM
            if len(lt) and lt.min() <= CUT:
                v, lab = float(lt.min()), 1
            elif len(gt) and gt.max() >= CUT:
                v, lab = float(gt.max()), 0
            else:
                continue
        rows.append((key, v, lab))
    return pd.DataFrame(rows, columns=["molecule_key", "value_nM", "active"])


def main():
    np_mol = pd.read_csv(f"{D}/chembl_np_molecules.csv")
    np_mol["ik14"] = np_mol.inchikey.map(ik14)
    np_ids = set(np_mol.molecule_chembl_id)

    nps = pd.read_csv(f"{D}/npass/NPASS3.0_naturalproducts_structure.txt", sep="\t", low_memory=False)
    nps["ik14"] = nps.InChIKey.map(ik14)
    NPDB = set(nps.ik14.dropna())
    if os.path.exists(f"{D}/coconut_ik14.txt"):
        NPDB |= set(open(f"{D}/coconut_ik14.txt").read().split())
    print("curated NP structures (ik14):", len(NPDB), flush=True)
    q = pd.read_csv("data/processed/loco/actives.csv")
    QUERY = {ik14(Chem.MolToInchiKey(Chem.MolFromSmiles(x))) for x in q.smiles if isinstance(x, str) and Chem.MolFromSmiles(x)}
    CLIN = set(pd.read_csv(f"{D}/chembl_clinical_compounds.csv").ik14.dropna()) - {""}
    EXCL = QUERY | CLIN
    print("excluded structures: query", len(QUERY), "| clinical (max_phase>=1)", len(CLIN), flush=True)
    cache = f"{D}/chembl_ik14_cache.csv"
    ikmap = dict(pd.read_csv(cache).values) if os.path.exists(cache) else {}
    npa = pd.read_csv(f"{D}/npass/NPASS3.0_activities.txt", sep="\t", low_memory=False)
    npt = pd.read_csv(f"{D}/npass/NPASS3.0_target.txt", sep="\t", low_memory=False)
    npa = npa[npa.activity_type.isin(["IC50", "Ki", "Kd", "EC50"]) & npa.activity_units.isin(UNITS)].copy()
    npa["value_nM"] = pd.to_numeric(npa.activity_value, errors="coerce") * npa.activity_units.map(UNITS)
    npa = npa.dropna(subset=["value_nM"]).merge(npt[["target_id", "uniprot_id"]], on="target_id")
    npa = npa.merge(nps[["np_id", "ik14", "SMILES"]], on="np_id")
    npa["relation"] = npa.activity_relation.replace({"n.a.": "="})

    out = []
    for tgt, uni in UNIPROT.items():
        f = f"{D}/activities_{tgt}.csv"
        if not os.path.exists(f):
            continue
        a = pd.read_csv(f, low_memory=False)
        a = a[a.validity.isna() & (a.duplicate.fillna(0) == 0) & a.value_nM.notna()].copy()
        a["relation"] = a.relation.fillna("=")
        new = [m for m in a.molecule_chembl_id.unique() if m not in ikmap]
        smi = a.drop_duplicates("molecule_chembl_id").set_index("molecule_chembl_id").smiles
        for m in new:
            mol = Chem.MolFromSmiles(smi[m]) if isinstance(smi[m], str) else None
            ikmap[m] = ik14(Chem.MolToInchiKey(mol)) if mol is not None else None
        pd.DataFrame(list(ikmap.items()), columns=["molecule_chembl_id", "ik14"]).to_csv(cache, index=False)
        a["ik14"] = a.molecule_chembl_id.map(ikmap)
        a["is_np"] = a.ik14.isin(NPDB) & ~a.ik14.isin(EXCL)
        a["np_db_excluded"] = a.ik14.isin(NPDB) & a.ik14.isin(EXCL)
        a["flag_only"] = a.molecule_chembl_id.isin(np_ids) & ~a.is_np

        # ChEMBL labels, keyed by molecule id; NP ik14 attached
        a["molecule_key"] = a.molecule_chembl_id
        lab = label_table(a)
        meta = a.groupby("molecule_chembl_id").agg(smiles=("smiles", "first"), is_np=("is_np", "first"),
                                                   ik14=("ik14", "first"), n_docs=("doc", "nunique"), np_db_excluded=("np_db_excluded", "first"),
                                                   best_pchembl=("pchembl", "max")).reset_index()
        lab = lab.merge(meta, left_on="molecule_key", right_on="molecule_chembl_id")
        lab["source"] = "ChEMBL"

        # NPASS labels on the same human target
        b = npa[(npa.uniprot_id == uni) & ~npa.ik14.isin(EXCL)].copy()
        b["molecule_key"] = b.np_id
        blab = label_table(b) if len(b) else pd.DataFrame(columns=["molecule_key", "value_nM", "active"])
        if len(blab):
            bm = b.groupby("np_id").agg(smiles=("SMILES", "first"), ik14=("ik14", "first"),
                                        n_docs=("ref_id", "nunique")).reset_index()
            blab = blab.merge(bm, left_on="molecule_key", right_on="np_id")
            blab["is_np"] = True; blab["source"] = "NPASS"; blab["molecule_chembl_id"] = None
        allv = pd.concat([lab, blab], ignore_index=True, sort=False)
        allv["ik14"] = allv.ik14.fillna(allv.smiles.map(
            lambda s: ik14(Chem.MolToInchiKey(Chem.MolFromSmiles(s))) if isinstance(s, str) and Chem.MolFromSmiles(s) else None))
        allv.to_csv(f"{D}/labels_{tgt}.csv", index=False)

        npv = allv[allv.is_np]
        # merge across sources on ik14: active in either source counts as active
        npu = npv.groupby("ik14").agg(active=("active", "max"), n_docs=("n_docs", "sum"), smiles=("smiles", "first"))
        syn = lab[(~lab.is_np) & (lab.active == 1) & (lab.best_pchembl.fillna(0) >= 7)]
        n_flag_only = int(lab[lab.active == 1].molecule_chembl_id.isin(a[a.flag_only].molecule_chembl_id).sum())

        def scaf(s):
            m = Chem.MolFromSmiles(s) if isinstance(s, str) else None
            if m is None: return None
            try: return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))
            except Exception: return None
        act_np = npu[npu.active == 1]
        out.append(dict(target=tgt, uniprot=uni,
                        chembl_actives=int(lab.active.sum()), chembl_np_actives=int(lab[lab.is_np].active.sum()),
                        flag_only_actives_dropped=n_flag_only,
                        np_db_actives_excluded_E1E2=int(lab[lab.np_db_excluded & (lab.active == 1)].ik14.nunique()),
                        npass_np_actives=int(blab.active.sum()) if len(blab) else 0,
                        np_actives_union=len(act_np), np_inactives_union=int((npu.active == 0).sum()),
                        np_active_scaffolds=act_np.smiles.map(scaf).nunique(),
                        np_active_documents=int(act_np.n_docs.sum()),
                        synthetic_queries_pchembl_ge7=len(syn)))
        print(out[-1], flush=True)
    pd.DataFrame(out).to_csv("results/expansion/target_survey.csv", index=False)


if __name__ == "__main__":
    main()
