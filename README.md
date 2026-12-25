# Benchmarking molecular representations for scaffold hopping from approved antidiabetic drugs to natural products

Code, derived data and docking files for the manuscript *Benchmarking molecular representations for scaffold hopping from approved antidiabetic drugs to natural products* (B. Rahmani, H. Moein, M. R. Shiri-Shahsavar), submitted to the Journal of Cheminformatics. The docking data of the earlier study are from Rahmani et al., Sci Rep 2025;15:43205, https://doi.org/10.1038/s41598-025-27173-9.

The manuscript reports six experiments (Fig. 1). Experiments 1-5 use docking-derived labels; Experiment 6 uses measured activities from ChEMBL and NPASS.

| Manuscript | What it does | Scripts (run order) | Results | Figures |
|---|---|---|---|---|
| Source data, Exp. 1 | Master table, reconciliation, drug-likeness cascade | `00`-`05`, `10`, `24` | `results/audit_*.csv`, `results/reconciliation.json` | Fig. 2 |
| Exp. 2 | Leave-one-class-out (LOCO) benchmark of the 35 approved drugs | `06`, `08`, `09`, `11` | `results/loco_*.csv` | Fig. 3 |
| Exp. 3 | Retrieval of docking-positive natural products (called 4B and 4C in the code) | `12`-`17` | `results/4B_*.csv`, `results/4C_*.csv`, `results/arom/` | Figs. 4, 5 |
| Exp. 4 | Notation control for ChemBERTa-2 embeddings | `07`, `chemberta_local/run_chemberta.py` | `results/no_query_separability*.csv` | |
| Exp. 5 | Prospective PPARG docking test | `18`-`22` | `rescreen/` | |
| Exp. 6 | Benchmark from measured natural-product activities (9 targets) | `25`-`33b` | `results/expansion/` | Figs. 1, 6, 7 |

## Layout

- `src/` scripts, numbered in run order (see the table above and the commands below).
- `data/raw/` inputs taken from the earlier study and small reference tables (ESOL, added drugs).
- `data/processed/` intermediate tables and feature files of Experiments 1-5; `data/processed/exp/` the sets and feature files of Experiment 6.
- `data/expansion/` the download folder of Experiment 6; only provenance files are kept in the repository (see `data/expansion/README.md`).
- `results/` every table behind the manuscript tables and figures (`results/expansion/` for Experiment 6).
- `figures/` Figs. 1-7 as 300 dpi PNG and vector PDF.
- `rescreen/` the PPARG test: blind compound set, locked analysis plan, arm key, Vina 1.2.5 inputs and outputs, unblinded tables.
- `chemberta_local/` the scripts that produced the ChemBERTa-2 embeddings (run on a computer with internet access).
- `RECONCILIATION_REPORT.md` how the earlier study's supplementary data were reconciled (Supplementary File 1 of the manuscript).

## Environment

Python 3.13, `pip install -r requirements.txt`. All random seeds are 42. The ChemBERTa-2 embeddings need `torch` and `transformers` (`chemberta_local/requirements-chemberta.txt`). AutoDock Vina 1.2.5 is needed only to repeat the docking of Experiment 5.

ZINC250k, the COCONUT files, the ChEMBL and NPASS downloads and the full DrugBank workbook are not part of this repository (size and licences). The derived sets, features and embeddings that the analyses read are included, so every analysis after the set-building steps can be rerun from the repository.

## Quick checks without any download

    python src/22_analyse_rescreen_vina.py      # PPARG test: 30/50 vs 28/50 hits, Fisher p = 0.84
    python src/24_make_fig2_hires.py            # Fig. 2 (the other figure scripts work the same way, see below)
    python src/34_make_fig1_v2.py               # Fig. 1
    python src/35_make_fig6_fig7.py             # Figs. 6 and 7 from results/expansion/
    python src/31_property_confound.py          # single-descriptor check of the Experiment 6 libraries
    python src/33_notation_analysis.py && python src/33b_notation_extra.py   # notation tables of Experiment 6

## Experiments 1-5

Run order: `00_extract_supp.py` (docx -> CSV), `01_build_master.py`, `02_selection_rule_audit.py`, then `03_fetch_smiles.py` and `04_standardize_and_properties.py` (RDKit Ro5, QED, Murcko, PAINS, NP score).
`python src/00_extract_supp.py <folder with Supplementary_File_*.docx> data/raw`.
Key outputs: `data/processed/master_compounds.csv` (506 molecules, SMILES from AllMoleculesSDFCombined.sdf for 505 of 506), `docking_long.csv` (528 docking records), `docking_with_pocket_flag.csv`, `table2_72pairs_with_S6.csv`, `master_standardized.csv`. Read `RECONCILIATION_REPORT.md` first.

1. Drug-likeness cascade: `python src/05_filter_and_esol_audit.py` writes `results/audit_*.csv` (and a first-draft Fig. 2; run `src/24_make_fig2_hires.py` afterwards for the manuscript version).
2. LOCO benchmark: `python src/06_featurize_representations.py` (about 9 min on 2 cores) -> `data/processed/features/`; `python src/08_build_actives_and_decoys.py && python src/09_run_loco_benchmark.py` (USRCAT conformers for the decoys take about 15 min; `DECOY_VARIANT=property_only` gives the no-ECFP4-filter sensitivity set) -> `results/loco_*.csv`; `python src/11_make_fig3.py`. Extra drugs go in `data/raw/extra_antidiabetics.csv` (name, drug_class, smiles); `python src/10_curate_drugbank.py <workbook.xlsx>` writes it from a DrugBank export before step 08.
3. Natural-product retrieval: `python src/12_extract_coconut_pool.py <coconut_csv.xlsx> data/raw/coconut_or_np_pool_full.csv`, then `python src/13_build_np_positives_and_decoys.py` (about 1.5 h for the 3D features), `python src/14_run_4B_benchmark.py`, `python src/15_make_fig4.py` -> `results/4B_*.csv`. Aromaticity- and Fsp3-matched decoys: `NP_VARIANT=arom python src/13_build_np_positives_and_decoys.py` (about 1 h, reuses cached conformers), `NP_VARIANT=arom python src/14_run_4B_benchmark.py`, `python src/16_run_4C.py` (and again with `NP_VARIANT=arom`), `python src/17_make_fig5.py` -> `results/arom/`, `figures/fig5_aromatic_control_and_4C.png`.
4. ChemBERTa-2: run `chemberta_local/run_chemberta.py` on a computer with internet access (see its docstring), put `chemberta_embeddings.npz` in `data/processed/`, then rerun steps 09 and 14; both pick it up automatically. `CHEMBERTA_KEY=emb_flat` switches to the stereo-free embeddings. `results/no_query_separability.csv` is the no-query leak check. The embeddings are included.
5. PPARG re-screen (pocket B):

        python3 src/18_make_rescreen_set.py        # writes rescreen/rescreen_compounds_blind.{csv,sdf}; the arm key goes to rescreen/key/ (kept apart from the docking files until the analysis plan was locked; the study is finished, so the key is published here)
        python3 src/19_analyse_rescreen.py rescreen/rescreen_results.csv /path/to/rescreen_key.csv
        # PyRx left no pose files, so docking was redone with the Vina 1.2.5 binary (https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/vina_1.2.5_linux_x86_64), saved as /tmp/vinabin/vina
        bash src/21_dock_rescreen.sh 540            # resumable, repeat until 106/106; inputs in rescreen/ligands_in, poses in rescreen/dock_out
        python3 src/20_assign_pockets.py --poses rescreen/dock_out --out rescreen/pose_descriptors.csv
        python3 src/22_analyse_rescreen_vina.py     # needs the arm key; the plan is fixed in rescreen/ANALYSIS_PLAN_LOCKED.md

## Experiment 6: measured-activity benchmark

Sources: ChEMBL release 37, NPASS 3.0 and the 12-2026 release of COCONUT. Download instructions and the expected file names are in `data/expansion/README.md`. All commands run from the repository root.

| Step | Command | Writes |
|---|---|---|
| 1 | `python src/25_chembl_fetch.py` | `data/expansion/activities_<target>.csv`, `chembl_np_molecules.csv` |
| 2 | `python src/25b_prepare_reference_lists.py` | `coconut_slim.pkl`, `coconut_ik14.txt`, `chembl_clinical_compounds.csv` |
| 3 | `python src/26_target_survey.py` | `data/expansion/labels_<target>.csv`, `results/expansion/target_survey.csv` |
| 4 | `python src/26b_survey_summary_tables.py` | `results/expansion/target_survey_final_counts.csv`, `np_db_entries_excluded.csv` |
| 5 | `python src/27_np_candidate_info.py` | `data/expansion/np_candidate_chembl_info.csv` |
| 6 | `python src/28_build_expansion_sets.py` | `data/processed/exp/<target>/{positives,inactives,decoys,queries_target}.csv`, `molecules.csv`, `results/expansion/benchmark_set_summary.csv` |
| 7 | `python src/29_expansion_features.py` and `python src/29_expansion_features.py usrcat` | `exp_fp2d.npz`, `exp_gobbi.npz`, `exp_usrcat.npz` (the USRCAT step is long and resumable) |
| 8 | `python src/32_make_chemberta_input.py` | `chemberta_input_exp.csv`, `molecule_sources.csv` |
| 9 | on a computer with internet access: copy `data/processed/exp/chemberta_input_exp.csv` next to `chemberta_local/run_chemberta_exp.py`, run it, and put the resulting `exp_chemberta.npz` into `data/processed/exp/` | `exp_chemberta.npz` |
| 10 | `python src/30_run_expansion_benchmark.py` and `POTENCY=1 python src/30_run_expansion_benchmark.py` | `results/expansion/expansion_per_target*.csv`, `expansion_macro*.csv` (10 uM and 1 uM positives) |
| 11 | `python src/31_property_confound.py` | `results/expansion/property_confound_*.csv` |
| 12 | `python src/33_notation_analysis.py` and `python src/33b_notation_extra.py` | `results/expansion/notation_*.csv` |
| 13 | `python src/34_make_fig1_v2.py` and `python src/35_make_fig6_fig7.py` | `figures/fig1_workflow_v2.*`, `fig6_*`, `fig7_*` |

Steps 1-6 need the downloads and network access. The repository already holds the outputs of step 6 and later (the sets, the features of steps 7-9 and all results), so steps 10-13 can be run directly. Do not pipe step 10 into `head` or similar: it is a long job and a closed pipe stops it. ChEMBL's web service always serves its latest release; the counts in the manuscript are for release 37 (`data/expansion/chembl_release.txt`).

What the sets contain (all in `data/processed/exp/`): `<target>/positives.csv` (natural products with a measured potency of 10 uM or better), `inactives.csv` (measured above 10 uM), `decoys.csv` (12 property-matched COCONUT natural products per positive), `queries_target.csv` (up to 50 potent non-natural-product ChEMBL ligands of the target). The 35 approved drugs, the other query set, are the first 35 entries of `molecules.csv`. The same sets, with source identifiers, are in Supplementary File 4 of the manuscript.

## Manuscript figures (Figs. 1-7)

All figures are drawn from the CSV files in `results/` (nothing is typed in by hand except the Fig. 1 box texts) and written to `figures/` as 300 dpi PNG plus vector PDF. They share the style in `src/figstyle.py` (Inter font if installed, otherwise DejaVu Sans).

| Figure | Script | Reads |
|---|---|---|
| Fig. 1 study workflow | `python src/34_make_fig1_v2.py` | none (counts are written in the script) |
| Fig. 2 cascade failure heat map | `python src/24_make_fig2_hires.py` | `results/audit_filter_pass_rates.csv` |
| Fig. 3 random split vs LOCO | `python src/11_make_fig3.py` | `results/loco_summary.csv` |
| Fig. 4 pooled retrieval and PPARG pockets | `python src/15_make_fig4.py` | `results/4B_pooled_all_drugs_summary.csv`, `results/4B_property_baselines.csv`, `results/4B_ppar_same_minus_off_bootstrap.csv` |
| Fig. 5 aromaticity control and per-target AUC | `python src/17_make_fig5.py` | `results/4B_pooled_all_drugs_summary.csv`, `results/arom/4B_pooled_all_drugs_summary.csv`, `results/arom/4C_per_target.csv` |
| Figs. 6, 7 measured-activity benchmark | `python src/35_make_fig6_fig7.py` | `results/expansion/*.csv` |

## Licence, data sources and citation

- **Code** (`src/`, `chemberta_local/`): MIT licence, see `LICENSE`.
- **Data and results produced in this study** (`results/`, `data/processed/`, `rescreen/`, `figures/`): Creative Commons Attribution 4.0 (CC BY 4.0), see `LICENSE-data.md`.
- **Third-party material keeps its own terms.** The docking tables in `data/raw` come from Rahmani et al., Sci Rep 2025;15:43205; the ESOL solubility data are from Delaney, J Chem Inf Comput Sci 2004;44:1000-5; `data/raw/extra_antidiabetics.csv` (nine added drugs) is derived from DrugBank and is subject to DrugBank's licence terms. The potency values and identifiers in the Experiment 6 sets come from ChEMBL (CC BY-SA 3.0) and NPASS; the natural-product structures of the decoys and some positives come from COCONUT. Check the licence of each source before reusing those columns.
- **Not included:** ZINC250k, the COCONUT, NPASS and ChEMBL downloads, and the full DrugBank workbook. `src/10_curate_drugbank.py` needs a fresh DrugBank export.
- **How to cite:** Rahmani B, Moein H, Shiri-Shahsavar MR. Benchmarking molecular representations for scaffold hopping from approved antidiabetic drugs to natural products. J Cheminform (submitted), together with the URL of this repository and the commit you used.
