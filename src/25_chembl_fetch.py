"""Download ChEMBL natural-product molecules and potency data for candidate T2DM targets.

Outputs (data/expansion/):
  chembl_np_molecules.csv         all ChEMBL molecules flagged natural_product=1
  activities_<TARGET>.csv         IC50/Ki/Kd/EC50 records (nM) for the target
  chembl_release.txt              ChEMBL version used

Resumable: finished files are skipped. Usage: python src/25_chembl_fetch.py [TARGET ...]
"""
import os, sys, time, json
import requests
import pandas as pd

B = "https://www.ebi.ac.uk/chembl/api/data"
OUT = "data/expansion"
os.makedirs(OUT, exist_ok=True)

TARGETS = {
    "PTPN1": "CHEMBL335", "PPARG": "CHEMBL235", "DPP4": "CHEMBL284",
    "SGLT2": "CHEMBL3884", "FFAR1": "CHEMBL4422", "AKR1B1": "CHEMBL1900",
    "GSK3B": "CHEMBL262", "HSD11B1": "CHEMBL4235", "INSR": "CHEMBL1981",
    "AMY2A": "CHEMBL2045", "MGAM": "CHEMBL2074", "GCK": "CHEMBL3820",
    "PPARA": "CHEMBL239", "PPARD": "CHEMBL3979",
}
TYPES = "IC50,Ki,Kd,EC50"

S = requests.Session()


def get(url, params=None, tries=6):
    for i in range(tries):
        try:
            r = S.get(url, params=params, timeout=120)
            if r.status_code == 200:
                return r.json()
            time.sleep(2 * (i + 1))
        except requests.RequestException:
            time.sleep(2 * (i + 1))
    raise RuntimeError(f"failed: {url} {params}")


def paged(path, params, key, log=""):
    params = dict(params, limit=1000, offset=0)
    rows, n = [], None
    while True:
        d = get(f"{B}/{path}.json", params)
        rows += d[key]
        n = d["page_meta"]["total_count"]
        print(f"  {log} {len(rows)}/{n}", flush=True)
        if d["page_meta"]["next"] is None:
            break
        params["offset"] += 1000
    return rows


def fetch_np():
    f = f"{OUT}/chembl_np_molecules.csv"
    if os.path.exists(f):
        return
    print("NP molecules", flush=True)
    rows = paged("molecule", {"natural_product": 1}, "molecules", "NP")
    recs = []
    for m in rows:
        st = m.get("molecule_structures") or {}
        recs.append(dict(molecule_chembl_id=m["molecule_chembl_id"], pref_name=m.get("pref_name"),
                         smiles=st.get("canonical_smiles"), inchikey=st.get("standard_inchi_key"),
                         max_phase=m.get("max_phase")))
    pd.DataFrame(recs).to_csv(f, index=False)


def fetch_target(name, tid):
    f = f"{OUT}/activities_{name}.csv"
    if os.path.exists(f):
        return
    print("target", name, tid, flush=True)
    rows = paged("activity", {"target_chembl_id": tid, "standard_type__in": TYPES,
                              "standard_units": "nM"}, "activities", name)
    recs = [dict(molecule_chembl_id=a["molecule_chembl_id"], smiles=a.get("canonical_smiles"),
                 standard_type=a["standard_type"], relation=a.get("standard_relation"),
                 value_nM=a.get("standard_value"), pchembl=a.get("pchembl_value"),
                 assay=a["assay_chembl_id"], assay_type=a.get("assay_type"),
                 doc=a.get("document_chembl_id"), validity=a.get("data_validity_comment"),
                 duplicate=a.get("potential_duplicate"), organism=a.get("target_organism"))
            for a in rows]
    pd.DataFrame(recs).to_csv(f, index=False)


if __name__ == "__main__":
    st = get("https://www.ebi.ac.uk/chembl/api/data/status.json")
    open(f"{OUT}/chembl_release.txt", "w").write(f"{st.get('chembl_db_version')} {st.get('chembl_release_date')}\n")
    sel = sys.argv[1:] or list(TARGETS)
    for t in sel:
        fetch_target(t, TARGETS[t])
    fetch_np()
    print("DONE", flush=True)
