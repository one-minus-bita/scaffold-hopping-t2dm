# data/expansion: downloads and intermediates of Experiment 6

Only three small provenance files are kept in the repository: `chembl_release.txt` (ChEMBL release used: ChEMBL_37, 2026-05-01),
`target_candidates_raw.json` (ChEMBL target identifiers of the candidate targets) and this file. Everything else in this folder
is downloaded or recreated by the scripts and is excluded by `.gitignore`.

## Files to download

| What | Where to put it | Source |
|---|---|---|
| ChEMBL activities and natural-product flags | written by `python src/25_chembl_fetch.py` | ChEMBL web service, https://www.ebi.ac.uk/chembl/ (the service serves the latest release; the manuscript used release 37) |
| NPASS 3.0: `NPASS3.0_activities.txt`, `NPASS3.0_naturalproducts_structure.txt`, `NPASS3.0_target.txt` | `data/expansion/npass/` | https://bidd.group/NPASS/downloadnpass.html |
| COCONUT, 12-2026 release, CSV export: `coconut_csv-12-2026.csv` | `data/expansion/coconut/` | https://coconut.naturalproducts.net/download |

After the downloads, `python src/25b_prepare_reference_lists.py` builds `coconut/coconut_slim.pkl`, `coconut_ik14.txt` and
`chembl_clinical_compounds.csv` (ChEMBL molecules with max_phase >= 1, rule E2 of the manuscript). The remaining steps are listed in the
main README (section *Experiment 6*).

## Files this folder holds after the full run

`activities_<target>.csv`, `chembl_np_molecules.csv`, `chembl_ik14_cache.csv`, `chembl_clinical_compounds.csv`, `labels_<target>.csv` (one row per
compound with its label and source), `np_candidate_chembl_info.csv`, `coconut_pool_props.csv`, `coconut_ik14.txt`, `npass/`, `coconut/`.
