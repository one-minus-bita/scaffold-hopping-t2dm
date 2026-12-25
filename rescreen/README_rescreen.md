# ZINC re-screen (PPARG) – protocol for Bita

**Question.** Do ZINC compounds picked by similarity to the PPARG pocket-B reference drugs (rosiglitazone, pioglitazone) dock better, in that pocket, than property-matched random ZINC compounds? This is the prospective version of Experiments 4B/4C, and it runs with your own pipeline.

**What you get:** `rescreen_compounds_blind.sdf` (103 compounds, 3D, MMFF-optimised) and `rescreen_compounds_blind.csv` (code + SMILES). Codes RS001-RS103 are shuffled. Two arms (50 + 50) and three calibration drugs are mixed together. Only I hold the key.

## Steps (same settings as the Sci Rep methods)
1. **Receptor.** Use the same PPARG file as before: PDB 3U9Q, chain A, prepared in UCSF Chimera 1.17.3 exactly as for the paper. Do not re-prepare it differently.
2. **Ligands.** Import `rescreen_compounds_blind.sdf` into PyRx (Open Babel panel). Minimise and convert to PDBQT with the same defaults you used for the paper's libraries.
3. **Docking.** PyRx 1.1, Vina Wizard, the Maximize grid box, exhaustiveness 32. Dock all 103 against PPARG in one batch.
4. **Triplicate.** Repeat the whole batch 3 times. Keep the best-pose affinity (kcal/mol) from each run: columns run1, run2, run3.
5. **Pocket assignment (blind).** For every compound, open its best pose and decide whether it sits in pocket **B** (where rosiglitazone and pioglitazone sit) or elsewhere (`other`). Use PyMOL and PockDrug as in the paper. Fill the `pocket` column with `B`, `other` or `none` (no sensible pose). Do this before you try to guess which compound belongs to which arm. Do not look up the structures in any ranking.
6. **Calibration check.** Three compounds are the paper's drugs: rosiglitazone (paper -6.9, pocket B), pioglitazone (-8.5, B) and troglitazone (-7.9, pocket **A**). They should come out within about 0.3 kcal/mol, and troglitazone should be assigned to A. If they don't, tell me before anything else: it means the pipeline differs from the paper, and the screen can't be read until that is sorted out.
7. **Send back** `rescreen_results_template.csv` filled in (columns: code, run1, run2, run3, pocket, notes).

## What I do with it
* Positive = mean affinity at or below the re-docked rosiglitazone value AND pocket B. (Sensitivity versions: the paper's -6.9; affinity only; pocket only.)
* Hit rate of the similarity arm versus the control arm: difference with bootstrap CI and a Fisher exact test. Mean affinity compared with a Mann-Whitney test.
* Pre-specified, so it can't be tuned after seeing the data: 50 vs 50, one target, one pocket, one similarity method (ECFP4 centroid).
* With 50 per arm, only a large effect is detectable (roughly a 30-point gap in hit rate). A null result is reported as a negative control, not as proof of no effect.

## Notes
* Both arms are matched on MW, cLogP, HBD/HBA, rotatable bonds, aromatic ring count and Fsp3, so differences in docking score can't be explained by size or aromaticity alone.
* The similarity arm is rich in thiazolidinedione-like fragments (the top hit is a small TZD). That is the method working as intended, but small fragments may dock weakly: this is exactly what the screen tests.
