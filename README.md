# Benchmarking molecular representations for scaffold hopping from approved antidiabetic drugs to natural products
Code, derived data and docking files for the manuscript submitted to the Journal of Cheminformatics (authors: B. Rahmani, H. Moein, M. R. Shiri-Shahsavar). Earlier docking data: Rahmani et al., Sci Rep 2025;15:43205, https://doi.org/10.1038/s41598-025-27173-9.

**Layout.** `src/` scripts (numbered in run order), `data/raw` inputs, `data/processed` intermediate tables, `results/` every table behind the manuscript tables and figures, `figures/` Figs 1-5 (rebuilt by the scripts listed under *Manuscript figures*), `rescreen/` the PPARG test (blind compound set, locked analysis plan, Vina 1.2.5 inputs and outputs, arm key, unblinded tables), `chemberta_local/` the script that produced the ChemBERTa-2 embeddings.
**Environment.** Python 3.13; `pip install -r requirements.txt`. All random seeds are 42. Large public sources (ZINC250k, COCONUT) and the DrugBank workbook are not included; see *Before publishing this repository* and the commands below for where they go.
**Quick checks that need no large download:** `python src/24_make_fig2_hires.py` (and the other figure scripts), `python src/22_analyse_rescreen_vina.py` (reproduces the PPARG test result: 30/50 vs 28/50 hits, Fisher p = 0.84).

---
# T2DM scaffold-hopping benchmark - data skeleton
Run order: `00_extract_supp.py` (docx -> CSV) , `01_build_master.py`, `02_selection_rule_audit.py`, then locally `03_fetch_smiles.py`, `04_standardize_and_properties.py`.
`python src/00_extract_supp.py <folder with Supplementary_File_*.docx> data/raw`
Key outputs: `data/processed/master_compounds.csv` (506 molecules, SMILES filled from AllMoleculesSDFCombined.sdf (505 of 506)), `docking_long.csv` (528 docking records), `docking_with_pocket_flag.csv`, `table2_72pairs_with_S6.csv`. Read `RECONCILIATION_REPORT.md` first.
Run 04_standardize_and_properties.py to get master_standardized.csv (RDKit Ro5, QED, Murcko, PAINS, NP_Score).
Step 04 writes master_standardized.csv (RDKit Ro5, QED, Murcko, PAINS, NP_Score).
Phase 2: `python src/05_filter_and_esol_audit.py` -> results/audit_*.csv, figures/fig2_filter_rejection_heatmap.png
Phase 3: `python src/06_featurize_representations.py` (about 9 min on 2 cores) -> data/processed/features/; ChemBERTa: run `src/07_chemberta_embeddings.py` locally (untested).
Phase 4A: `python src/08_build_actives_and_decoys.py && python src/09_run_loco_benchmark.py` (USRCAT conformers for decoys take ~15 min; set `DECOY_VARIANT=property_only` for the no-ECFP4-filter sensitivity set) -> results/loco_*.csv, figures/fig3_loco_vs_random.png. Add drugs via data/raw/extra_antidiabetics.csv (name,drug_class,smiles).
DrugBank curation: `python src/10_curate_drugbank.py <workbook.xlsx>` writes data/raw/extra_antidiabetics.csv before step 08. Fig. 3: `python src/11_make_fig3.py`. BEDROC bug (0-based ranks) fixed on 2026-11-29; results from earlier zips are superseded.

Phase 4B: `python src/12_extract_coconut_pool.py <coconut_csv.xlsx> data/raw/coconut_or_np_pool_full.csv` (or the CSV version via pandas), then `python src/13_build_np_positives_and_decoys.py` (about 1.5 h for 3D features), `python src/14_run_4B_benchmark.py`, `python src/15_make_fig4.py` -> results/4B_*.csv, figures/fig4_synthetic_to_np.png.
ChemBERTa-2: run chemberta_local/run_chemberta.py on a computer with internet (see its docstring), put chemberta_embeddings.npz in data/processed/, then rerun 09 and 14; both pick it up automatically.

ChemBERTa-2 done: `chemberta_local/run_chemberta.py` (local run) -> data/processed/chemberta_embeddings.npz; results in report section 14. `CHEMBERTA_KEY=emb_flat` switches to the stereo-free embeddings. results/no_query_separability.csv = leak check.

Aromaticity-matched 4B/4C: `NP_VARIANT=arom python src/13_build_np_positives_and_decoys.py` (about 1 h, reuses cached conformers), then `NP_VARIANT=arom python src/14_run_4B_benchmark.py`, `python src/16_run_4C.py` (base) and `NP_VARIANT=arom python src/16_run_4C.py`, `python src/17_make_fig5.py` -> results/arom/*, figures/fig5_aromatic_control_and_4C.png.

## ZINC re-screen (PPARG, pocket B)
    python3 src/18_make_rescreen_set.py        # writes rescreen/rescreen_compounds_blind.{csv,sdf}; the arm key goes to rescreen/key/ (it was kept apart from the docking files until the analysis plan was locked; the study is finished, so the key is published here)
    python3 src/19_analyse_rescreen.py rescreen/rescreen_results.csv /path/to/rescreen_key.csv   # after the user returns docking results
    # PyRx left no pose files, so docking was redone with the Vina 1.2.5 binary (github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64 -> /tmp/vinabin/vina)
    bash src/21_dock_rescreen.sh 540            # resumable, repeat until 106/106; inputs in rescreen/ligands_in, poses in rescreen/dock_out
    python3 src/20_assign_pockets.py --poses rescreen/dock_out --out rescreen/pose_descriptors.csv
    python3 src/22_analyse_rescreen_vina.py     # needs the arm key; plan fixed in rescreen/ANALYSIS_PLAN_LOCKED.md

## Manuscript figures (Figs 1-5)
The five figures in the manuscript are drawn from the CSV files in `results/` (nothing is typed in by hand except the Fig. 1 box texts) and written to `figures/` as 300 dpi PNG plus vector PDF:

| Figure | Script | Reads |
|---|---|---|
| Fig. 1 study workflow | `python src/23_make_fig1_workflow.py` | none (counts are written in the script: 523 audited compounds = 21 + 34 + 54 + 12 + 198 + 204; 7 Ro5 exceptions lie inside these groups) |
| Fig. 2 cascade failure heat map | `python src/24_make_fig2_hires.py` | `results/audit_filter_pass_rates.csv` |
| Fig. 3 random split vs LOCO | `python src/11_make_fig3.py` | `results/loco_summary.csv` |
| Fig. 4 pooled retrieval and PPARG pockets | `python src/15_make_fig4.py` | `results/4B_pooled_all_drugs_summary.csv`, `results/4B_property_baselines.csv`, `results/4B_ppar_same_minus_off_bootstrap.csv` |
| Fig. 5 aromaticity control and per-target AUC | `python src/17_make_fig5.py` | `results/4B_pooled_all_drugs_summary.csv`, `results/arom/4B_pooled_all_drugs_summary.csv`, `results/arom/4C_per_target.csv` |

All five use the shared style in `src/figstyle.py` (Inter font if installed, otherwise DejaVu Sans). `src/05_filter_and_esol_audit.py` also writes a first-draft Fig. 2 to the same file name; run `src/24_make_fig2_hires.py` afterwards to get the manuscript version. The older mid-project workflow drawing (`T2DM_benchmark_workflow.png`) was removed.

## Before publishing this repository
- Licence: add an OSI-approved licence file for the code (and a Creative Commons licence for the data). The authors choose these; none is set here.
- DrugBank: the full DrugBank workbook export (`data/raw/drugbank_diabetes_raw.csv`) is not included in the archive because DrugBank's licence governs redistribution. The derived table of the nine added drugs (`data/raw/extra_antidiabetics.csv`) and the curation log are included; check that DrugBank's terms allow this. To rerun `src/10_curate_drugbank.py` from the raw file, export it again from DrugBank.
- ZINC250k and COCONUT are not included (size); the README commands show where to download them.
- The archive DOI (Zenodo) and the repository URL go into the "Availability of data and materials" section of the manuscript.
