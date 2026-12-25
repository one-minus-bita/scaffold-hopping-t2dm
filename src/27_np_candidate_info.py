"""Fetch ChEMBL max_phase / name / molecule type for every molecule labelled as natural product in data/expansion/labels_*.csv
-> data/expansion/np_candidate_chembl_info.csv  (used to audit and exclude synthetic drugs mis-annotated as NPs)."""
import glob, time, requests, pandas as pd
B = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
ids = set()
for f in glob.glob("data/expansion/labels_*.csv"):
    d = pd.read_csv(f)
    d = d[d.is_np.astype(bool) & d.molecule_chembl_id.notna()]
    ids |= set(d.molecule_chembl_id)
ids = sorted(ids); print(len(ids), "molecules", flush=True)
rows = []
for i in range(0, len(ids), 50):
    chunk = ids[i:i + 50]
    for t in range(5):
        try:
            r = requests.get(B, params={"molecule_chembl_id__in": ",".join(chunk), "limit": 100}, timeout=120)
            if r.ok: break
        except requests.RequestException: pass
        time.sleep(3 * (t + 1))
    for m in r.json()["molecules"]:
        rows.append(dict(molecule_chembl_id=m["molecule_chembl_id"], pref_name=m.get("pref_name"),
                         max_phase=m.get("max_phase"), molecule_type=m.get("molecule_type"),
                         first_approval=m.get("first_approval"), chembl_np_flag=m.get("natural_product")))
    if (i // 50) % 10 == 0: print(i, len(rows), flush=True)
pd.DataFrame(rows).to_csv("data/expansion/np_candidate_chembl_info.csv", index=False)
print("done", len(rows))
