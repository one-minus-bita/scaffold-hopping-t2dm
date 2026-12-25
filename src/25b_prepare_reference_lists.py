"""Reference lists that the Experiment 6 scripts need besides the ChEMBL downloads of 25_chembl_fetch.py.

(1) COCONUT: reads data/expansion/coconut/coconut_csv-12-2026.csv (download the CSV export of the 12-2026 release from
    https://coconut.naturalproducts.net/download) and writes
      data/expansion/coconut/coconut_slim.pkl  the columns used later, plus ik14 (first 14 characters of the InChIKey),
                                               has_org (an organism is annotated) and has_doi
      data/expansion/coconut_ik14.txt          the unique ik14 of the entries that have an organism annotation
                                               (this is the "natural product in COCONUT" test of 26_target_survey.py)
(2) ChEMBL: every molecule with max_phase >= 1 (rule E2 of the manuscript) -> data/expansion/chembl_clinical_compounds.csv
    (molecule_chembl_id, pref_name, max_phase, ik14), fetched from the ChEMBL web service (about 17 requests).

Usage: python src/25b_prepare_reference_lists.py [OUTPUT_DIR]      (default OUTPUT_DIR = data/expansion)
Run after 25_chembl_fetch.py and before 26_target_survey.py. Steps already finished are not repeated unless their output is deleted.
"""
import os, sys, time
import pandas as pd
import requests

OUT = sys.argv[1] if len(sys.argv) > 1 else "data/expansion"
os.makedirs(f"{OUT}/coconut", exist_ok=True)
SRC = "data/expansion/coconut/coconut_csv-12-2026.csv"

# ------------------------------------------------------------------ (1) COCONUT
slim = f"{OUT}/coconut/coconut_slim.pkl"
if not os.path.exists(slim):
    cols = ["identifier", "canonical_smiles", "standard_inchi_key", "annotation_level", "molecular_weight", "alogp",
            "aromatic_rings_count", "fractioncsp3", "np_likeness", "organisms", "collections", "dois"]
    c = pd.read_csv(SRC, usecols=cols, low_memory=False)
    c["ik14"] = c.standard_inchi_key.str[:14]
    c["has_org"] = c.organisms.notna()
    c["has_doi"] = c.dois.notna()
    c.to_pickle(slim)
    print("COCONUT entries:", len(c), "| with organism:", int(c.has_org.sum()), flush=True)
else:
    c = pd.read_pickle(slim)
ik = f"{OUT}/coconut_ik14.txt"
if not os.path.exists(ik):
    u = sorted(set(c.loc[c.has_org, "ik14"].dropna()))
    open(ik, "w").write("\n".join(u) + "\n")
    print("unique ik14 with organism:", len(u))

# ------------------------------------------------------------------ (2) ChEMBL molecules with max_phase >= 1
cl = f"{OUT}/chembl_clinical_compounds.csv"
if not os.path.exists(cl):
    url = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
    params = {"max_phase__gte": 1, "limit": 1000, "only": "molecule_chembl_id,pref_name,max_phase,molecule_structures"}
    rows, nxt = [], None
    while True:
        for attempt in range(5):
            try:
                r = requests.get(nxt or url, params=None if nxt else params, timeout=120); r.raise_for_status(); break
            except requests.RequestException as e:
                print("retry", attempt, e, flush=True); time.sleep(5 * (attempt + 1))
        else:
            raise SystemExit("ChEMBL service not reachable")
        j = r.json()
        for m in j["molecules"]:
            key = (m.get("molecule_structures") or {}).get("standard_inchi_key") or ""
            rows.append((m["molecule_chembl_id"], m.get("pref_name"), m.get("max_phase"), key[:14]))
        print(len(rows), "molecules", flush=True)
        nxt = j["page_meta"]["next"]
        if not nxt: break
        nxt = "https://www.ebi.ac.uk" + nxt
        time.sleep(0.5)
    d = pd.DataFrame(rows, columns=["molecule_chembl_id", "pref_name", "max_phase", "ik14"]).drop_duplicates("molecule_chembl_id")
    d.to_csv(cl, index=False)
    print("ChEMBL molecules with max_phase >= 1:", len(d))
