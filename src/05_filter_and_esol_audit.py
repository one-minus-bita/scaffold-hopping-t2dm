"""Phase 2: audit of the 7-criteria binary cascade (notebook Part C) and its ESOL solubility model on the T2DM benchmark.

Reuses the notebook's definitions: descriptors (RDKit descList + AromaticProportion), DescriptorCleaner, tuned Ridge/SVR/ExtraTrees
ensemble (random-split hyper-parameters), and the seven criteria (Lipinski 0 violations, Veber, Egan, PAINS-free, QED>=0.5, SAS<=4, logS>=-5).
Run from the project root:  python src/05_filter_and_esol_audit.py
Inputs : data/raw/delaney.csv, data/raw/t2dm_reference_drugs_notebook.csv, data/processed/{master_standardized,docking_long,admet_rule_check}.csv
Outputs: results/audit_*.csv, figures/fig2_filter_rejection_heatmap.png
"""
import os, sys, warnings
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from rdkit import Chem, DataStructs, RDLogger, RDConfig
from rdkit.Chem import Descriptors, Crippen, Lipinski, QED, rdMolDescriptors, rdFingerprintGenerator
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams
from sklearn.base import BaseEstimator, TransformerMixin, clone
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.svm import SVR
from sklearn.ensemble import ExtraTreesRegressor, VotingRegressor
warnings.filterwarnings("ignore"); RDLogger.DisableLog("rdApp.*")
sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score")); import sascorer
SEED = 42; QED_MIN, SAS_MAX, LOGS_MIN = 0.5, 4.0, -5.0
os.makedirs("results", exist_ok=True); os.makedirs("figures", exist_ok=True)

# ---------------------------------------------------------------- notebook components (copied unchanged)
def featurize(mols):
    names = [n for n, _ in Descriptors.descList]; rows = []
    for m in mols:
        row = []
        for _, f in Descriptors.descList:
            try: row.append(f(m))
            except Exception: row.append(np.nan)
        rows.append(row)
    X = pd.DataFrame(rows, columns=names, dtype=float)
    heavy = np.array([m.GetNumHeavyAtoms() for m in mols]); arom = np.array([sum(a.GetIsAromatic() for a in m.GetAtoms()) for m in mols])
    X["AromaticProportion"] = arom / np.maximum(heavy, 1); return X

class DescriptorCleaner(BaseEstimator, TransformerMixin):
    def __init__(self, clip_q=0.001): self.clip_q = clip_q
    def fit(self, X, y=None):
        A = np.asarray(X, dtype=float); A = np.where(np.isfinite(A), A, np.nan)
        med = np.nanmedian(A, axis=0); self.median_ = np.where(np.isfinite(med), med, 0.0)
        A = np.where(np.isnan(A), self.median_, A); self.keep_ = A.std(axis=0) > 0; A = A[:, self.keep_]
        self.lo_, self.hi_ = np.quantile(A, [self.clip_q, 1 - self.clip_q], axis=0); return self
    def transform(self, X):
        A = np.asarray(X, dtype=float); A = np.where(np.isfinite(A), A, np.nan); A = np.where(np.isnan(A), self.median_, A)
        return np.clip(A[:, self.keep_], self.lo_, self.hi_)

def desc_pipe(model): return Pipeline([("clean", DescriptorCleaner()), ("scale", StandardScaler()), ("model", model)])

TUNED = {"Ridge": dict(alpha=45.7056), "SVR": dict(C=5.6524, epsilon=0.2762, gamma=0.0026), "ExtraTrees": dict(max_features=0.4705, min_samples_leaf=2)}
def build_ensemble():
    base = {"Ridge": desc_pipe(Ridge()), "SVR": desc_pipe(SVR()), "ExtraTrees": desc_pipe(ExtraTreesRegressor(500, random_state=SEED, n_jobs=2))}
    models = {n: clone(m).set_params(**{f"model__{k}": v for k, v in TUNED[n].items()}) for n, m in base.items()}
    return VotingRegressor([(n, m) for n, m in models.items()]), models

def esol_equation(X):
    return (0.16 - 0.63 * X["MolLogP"] - 0.0062 * X["MolWt"] + 0.066 * X["NumRotatableBonds"] - 0.74 * X["AromaticProportion"]).values

pains_p = FilterCatalogParams(); pains_p.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS); PAINS = FilterCatalog(pains_p)
ecfp = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)

def profile(m):
    return dict(MW=Descriptors.MolWt(m), logP=Crippen.MolLogP(m), HBD=Lipinski.NumHDonors(m), HBA=Lipinski.NumHAcceptors(m),
                TPSA=rdMolDescriptors.CalcTPSA(m), RotB=rdMolDescriptors.CalcNumRotatableBonds(m), QED=QED.qed(m),
                PAINS=PAINS.HasMatch(m), SAS=sascorer.calculateScore(m), heavy=m.GetNumHeavyAtoms())

CRIT = ["Lipinski (0 violations)", "Veber", "Egan", "PAINS-free", "QED >= 0.5", "SAS <= 4", "pred. logS >= -5"]
def criteria(d, lipinski_max_viol=0):
    viol = (d.MW > 500).astype(int) + (d.logP > 5) + (d.HBD > 5) + (d.HBA > 10)
    return pd.DataFrame({CRIT[0]: viol <= lipinski_max_viol, CRIT[1]: (d.TPSA <= 140) & (d.RotB <= 10), CRIT[2]: (d.logP <= 5.88) & (d.TPSA <= 131.6),
                         CRIT[3]: ~d.PAINS.astype(bool), CRIT[4]: d.QED >= QED_MIN, CRIT[5]: d.SAS <= SAS_MAX, CRIT[6]: d.pred_logS >= LOGS_MIN}), viol

# ---------------------------------------------------------------- 1. ESOL training data and final model
esol = pd.read_csv("data/raw/delaney.csv"); esol["mol"] = [Chem.MolFromSmiles(s) for s in esol["smiles"]]
for iso in (False, True):                                    # the notebook reports 1,117 molecules after removing 11 duplicates
    key = [Chem.MolToSmiles(m, isomericSmiles=iso) for m in esol["mol"]]
    if (~pd.Series(key).duplicated()).sum() == 1117: break
esol = esol[~pd.Series(key, index=esol.index).duplicated()].reset_index(drop=True)
print(f"ESOL: {len(esol)} molecules after de-duplication (isomeric={iso})")
y = esol["measured log solubility in mols per litre"].values
X_esol = featurize(list(esol["mol"]))
ens, parts = build_ensemble(); ens.fit(X_esol.values, y)
esol_mw = X_esol["MolWt"]; esol_fps = [ecfp.GetFingerprint(m) for m in esol["mol"]]
mw_p99, mw_max = esol_mw.quantile(.99), esol_mw.max()
print(f"ESOL domain: MW median {esol_mw.median():.0f}, 99th pct {mw_p99:.0f}, max {mw_max:.0f}")

# ---------------------------------------------------------------- 2. compounds to audit
M = pd.read_csv("data/processed/master_standardized.csv", dtype={"compound_id": str})
t2 = pd.read_csv("data/raw/sciRep2025_table2_72pairs.csv", dtype=str); short_ids = set(t2.compound_id)
exc_ids = {"C11", "C27", "C87", "C320", "C353", "C354", "C459"}          # corrected IDs (see RECONCILIATION_REPORT.md section 4)
dk = pd.read_csv("data/processed/docking_long.csv", dtype={"compound_id": str})
ok = dk[dk.dock_status == "ok"]
isref = (ok.source == "DrugBank_reference") | ((ok.target == "ABCC8") & (ok.compound_id == "Z01"))
ref, cand = ok[isref], ok[~isref]
rows = []
for t, g in cand.groupby("target"):
    r = ref[ref.target == t]
    for c, a, p in zip(g.compound_id, g.affinity, g.pocket):
        rr = r[r.pocket == p]
        if len(rr) and a <= rr.affinity.max(): rows.append(c)
dock_pos = set(rows)                                                      # docking-positive rule (see 02_selection_rule_audit.py)
npass_docked = set(cand[cand.compound_id.str.startswith("C")].compound_id)

B = M[M.std_smiles.notna()].copy()
B["group"] = ""
B.loc[B.source == "DrugBank_reference", "group"] = "DrugBank reference ligands"
npm = B.compound_id.isin(npass_docked) | B.compound_id.str.startswith("Z")
B.loc[npm & B.compound_id.isin(dock_pos), "group"] = "Docked, docking-positive, not shortlisted"
B.loc[npm & ~B.compound_id.isin(dock_pos), "group"] = "Docked, not docking-positive"
B.loc[B.compound_id.isin(short_ids) & B.provenance_flag_manual.isna(), "group"] = "Shortlist: plant-derived"
B.loc[B.compound_id.isin(short_ids) & B.provenance_flag_manual.notna(), "group"] = "Shortlist: synthetic / non-plant"
B["ro5_exception"] = B.compound_id.isin(exc_ids)
B = B[B.group != ""]
dr = pd.read_csv("data/raw/t2dm_reference_drugs_notebook.csv")
A = pd.DataFrame(dict(compound_id=["N_" + n for n in dr.name], name=dr.name, std_smiles=dr.smiles, group="Approved antidiabetics (notebook)", drug_class=dr.drug_class))
A["ro5_exception"] = False
ALL = pd.concat([A, B[["compound_id", "name", "std_smiles", "group", "ro5_exception", "source"]]], ignore_index=True)
ALL["mol"] = [Chem.MolFromSmiles(s) for s in ALL.std_smiles]; ALL = ALL[ALL.mol.notna()].reset_index(drop=True)
print("compounds audited:", len(ALL)); print(ALL.group.value_counts().to_string())

# ---------------------------------------------------------------- 3. profiles, solubility, domain
P = pd.DataFrame([profile(m) for m in ALL.mol]); XB = featurize(list(ALL.mol))
preds = {n: m.fit(X_esol.values, y).predict(XB.values) for n, m in parts.items()}
ens.fit(X_esol.values, y)
P["pred_logS"] = ens.predict(XB.values); P["logS_spread"] = np.std(np.vstack(list(preds.values())), axis=0)
P["logS_delaney_eq"] = esol_equation(XB); P["ens_minus_delaney"] = P.pred_logS - P.logS_delaney_eq
P["max_sim_to_ESOL"] = [max(DataStructs.BulkTanimotoSimilarity(ecfp.GetFingerprint(m), esol_fps)) for m in ALL.mol]
P["MW_above_ESOL_p99"] = P.MW > mw_p99
D = pd.concat([ALL.drop(columns="mol"), P], axis=1)
D["borderline_logS"] = (D.pred_logS - LOGS_MIN).abs() < 0.82         # 0.82 = scaffold-split RMSE of the ensemble (notebook)
cv, viol = criteria(D); cv2, _ = criteria(D, 1)
D["lipinski_violations"] = viol
for c in CRIT: D["pass_" + c] = cv[c]
D["pass_cascade_7"] = cv.all(axis=1); D["pass_cascade_7_lipinski_le1"] = cv2.all(axis=1)
D["pass_QED_only"] = D.QED >= QED_MIN
D["first_failing"] = cv.apply(lambda r: next((c for c in CRIT if not r[c]), "none"), axis=1)

# toxicity alert (File 8, shortlist only): carcinogenicity or mutagenicity "Active" with confidence >= 0.7
S8 = pd.read_csv("data/processed/admet_rule_check.csv", dtype={"compound_id": str})
S8["tox_alert"] = ((S8.carcinogenicity == "Active") & (S8.carc_conf >= .7)) | ((S8.mutagenicity == "Active") & (S8.mut_conf >= .7))
D = D.merge(S8[["compound_id", "tox_alert", "carcinogenicity", "carc_conf", "mutagenicity", "mut_conf", "violations"]].rename(columns={"violations": "paper_rule_violations"}), on="compound_id", how="left")

# ---------------------------------------------------------------- 4. pass/fail tables
order = ["Approved antidiabetics (notebook)", "DrugBank reference ligands", "Shortlist: plant-derived", "Shortlist: synthetic / non-plant",
         "Docked, docking-positive, not shortlisted", "Docked, not docking-positive"]
def summarise(df, label):
    r = {"group": label, "n": len(df)}
    for c in CRIT: r["fail % " + c] = round(100 * (~df["pass_" + c]).mean(), 1)
    r["pass all 7 (n)"] = int(df.pass_cascade_7.sum()); r["pass all 7 %"] = round(100 * df.pass_cascade_7.mean(), 1)
    r["pass with Lipinski<=1 viol %"] = round(100 * df.pass_cascade_7_lipinski_le1.mean(), 1)
    r["QED>=0.5 only %"] = round(100 * df.pass_QED_only.mean(), 1); return r
tab = pd.DataFrame([summarise(D[D.group == g], g) for g in order] + [summarise(D[D.ro5_exception], "Ro5 exceptions (File 5, n=7)")])
tab.to_csv("results/audit_filter_pass_rates.csv", index=False)
cls = pd.DataFrame([summarise(D[D.drug_class.eq(c)], c) for c in A.drug_class.unique()]); cls.to_csv("results/audit_filter_pass_rates_by_drug_class.csv", index=False)
D.drop(columns=["std_smiles"]).round(3).to_csv("results/audit_compound_level.csv", index=False)

# ---------------------------------------------------------------- 5. alternatives at an equal budget
# Desirability (decoupled): geometric mean of QED, logS ramp (-8..-4), Lipinski penalty (0.25 per violation), PAINS penalty (0.5); hard reject only on tox alert.
d_logS = ((D.pred_logS + 8) / 4).clip(0.01, 1); d_ro5 = (1 - 0.25 * D.lipinski_violations).clip(0.01, 1); d_pains = np.where(D.PAINS, 0.5, 1.0)
D["desirability"] = (D.QED.clip(0.01, 1) * d_logS * d_ro5 * d_pains) ** 0.25
D["hard_reject_tox"] = D.tox_alert.fillna(False).astype(bool)
pool = D[~D.group.eq("DrugBank reference ligands")].copy()                # one pool: approved + shortlist + docked compounds
budget = pool.pass_cascade_7.mean()                                       # keep the same fraction as the binary cascade
thr = pool[~pool.hard_reject_tox].desirability.quantile(1 - budget)
pool["keep_desirability"] = (pool.desirability >= thr) & ~pool.hard_reject_tox
qthr = pool.QED.quantile(1 - budget); pool["keep_QED_rank"] = pool.QED >= qthr
sets = {"Approved antidiabetics": pool.group.eq("Approved antidiabetics (notebook)"), "Shortlist (all 66)": pool.group.str.startswith("Shortlist"),
        "Ro5 exceptions (7)": pool.ro5_exception, "Docking-positive (shortlisted or not)": pool.compound_id.isin(dock_pos), "Docked, not docking-positive": pool.group.eq("Docked, not docking-positive"),
        "Pyrene (tox control)": pool.compound_id.eq("C54")}
res = []
for k, msk in sets.items():
    sub = pool[msk]
    res.append({"set": k, "n": len(sub), "binary cascade (7) %": round(100 * sub.pass_cascade_7.mean(), 1), "binary, Lipinski<=1 %": round(100 * sub.pass_cascade_7_lipinski_le1.mean(), 1),
                "QED rank (same budget) %": round(100 * sub.keep_QED_rank.mean(), 1), "decoupled desirability (same budget) %": round(100 * sub.keep_desirability.mean(), 1),
                "alerts-only, no property filter % (tox data exist for the 66 shortlisted only)": round(100 * (~sub.hard_reject_tox).mean(), 1)})
alt = pd.DataFrame(res); alt.attrs["budget"] = budget; alt.to_csv("results/audit_filter_alternatives.csv", index=False)
print(f"\nequal-budget comparison (keep {100*budget:.1f}% of pool of {len(pool)}):"); print(alt.to_string(index=False))
print("tox hard-reject:", pool[pool.hard_reject_tox][["compound_id", "name"]].values.tolist())

# ---------------------------------------------------------------- 6. ESOL audit
dom = D.groupby("group").agg(n=("MW", "size"), MW_median=("MW", "median"), MW_max=("MW", "max"), pct_MW_above_ESOL_p99=("MW_above_ESOL_p99", lambda s: round(100 * s.mean(), 1)),
                            median_maxsim_to_ESOL=("max_sim_to_ESOL", "median"), median_logS_spread=("logS_spread", "median"), median_abs_ens_minus_delaney=("ens_minus_delaney", lambda s: s.abs().median()),
                            pct_borderline_logS=("borderline_logS", lambda s: round(100 * s.mean(), 1)), pct_fail_logS=("pass_pred. logS >= -5", lambda s: round(100 * (~s).mean(), 1))).reindex(order).round(2)
dom.to_csv("results/audit_esol_domain.csv"); print("\nESOL applicability by group:"); print(dom.to_string())
rho = spearmanr(D.MW, D.logS_spread); print(f"\nspearman(MW, ensemble spread) = {rho.statistic:.2f}; spearman(MW, pred logS) = {spearmanr(D.MW, D.pred_logS).statistic:.2f}")

# leave-out validation on benchmark compounds that are in ESOL (true residuals)
ik = lambda m: Chem.MolToInchiKey(m).split("-")[0]
esol_ik = [ik(m) for m in esol["mol"]]; D_ik = [ik(m) for m in ALL.mol]
hit = [(i, esol_ik.index(k)) for i, k in enumerate(D_ik) if k in esol_ik]
if hit:
    bi, ei = zip(*hit); keep = np.setdiff1d(np.arange(len(esol)), np.unique(ei))
    ens_lo, _ = build_ensemble(); ens_lo.fit(X_esol.values[keep], y[keep])
    pr = ens_lo.predict(XB.values[list(bi)]); ov = pd.DataFrame(dict(compound_id=D.compound_id.values[list(bi)], name=D.name.values[list(bi)], group=D.group.values[list(bi)],
                       measured_logS=y[list(ei)], predicted_logS_left_out=pr)); ov["residual"] = ov.predicted_logS_left_out - ov.measured_logS
    ov.drop_duplicates("compound_id").round(2).to_csv("results/audit_esol_overlap_residuals.csv", index=False)
    print(f"\nbenchmark compounds with a measured ESOL value: {len(ov)}; leave-out RMSE {np.sqrt((ov.residual**2).mean()):.2f}, mean residual {ov.residual.mean():+.2f}")
    print(ov.drop(columns='group').round(2).to_string(index=False))

# docking-size bias in the docked NPASS pool
dd = cand[cand.compound_id.str.startswith("C")].merge(D[["compound_id", "heavy", "MW"]].drop_duplicates("compound_id"), on="compound_id")
sb = [("all targets (within-target rank, pooled)", spearmanr(dd.groupby("target").affinity.rank(pct=True), dd.groupby("target").heavy.rank(pct=True)).statistic, len(dd))]
for t in ["PPARG", "PTPN1", "SLC2A4", "AMPK", "INSR"]:
    s = dd[dd.target == t]
    if len(s) > 15: sb.append((t, spearmanr(s.affinity, s.heavy).statistic, len(s)))
sb = pd.DataFrame(sb, columns=["scope", "spearman(affinity, heavy atoms)", "n"]).round(2); sb.to_csv("results/audit_docking_size_bias.csv", index=False)
print("\ndocking-size bias (negative = larger molecules score better):"); print(sb.to_string(index=False))

# ---------------------------------------------------------------- 7. figure: failure rates per group and criterion
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
rows_f = tab.set_index("group"); cols = ["fail % " + c for c in CRIT]
mat = rows_f[cols].values; labels = [f"{g}  (n={int(n)})" for g, n in zip(rows_f.index, rows_f.n)]
cmap = LinearSegmentedColormap.from_list("seq", ["#f3f7fb", "#9ec3e6", "#2f6aa3", "#0b2f57"])
fig, ax = plt.subplots(figsize=(9.6, 4.6), dpi=200, facecolor="white"); ax.set_facecolor("white")
im = ax.imshow(mat, cmap=cmap, vmin=0, vmax=100, aspect="auto")
ax.set_xticks(range(len(CRIT))); ax.set_xticklabels(CRIT, rotation=30, ha="right", fontsize=9, color="#333"); ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels, fontsize=9, color="#333")
for i in range(mat.shape[0]):
    for j in range(mat.shape[1]): ax.text(j, i, f"{mat[i, j]:.0f}", ha="center", va="center", fontsize=9, color="white" if mat[i, j] > 50 else "#1a1a1a")
for s in ax.spines.values(): s.set_visible(False)
ax.set_xticks(np.arange(-.5, len(CRIT)), minor=True); ax.set_yticks(np.arange(-.5, len(labels)), minor=True); ax.grid(which="minor", color="white", linewidth=2); ax.tick_params(which="both", length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02); cb.set_label("% of compounds failing the criterion", fontsize=9); cb.outline.set_visible(False)
ax.set_title("Which criteria of the binary cascade reject which compound groups", fontsize=11, loc="left", color="#1a1a1a")
fig.tight_layout(); fig.savefig("figures/fig2_filter_rejection_heatmap.png"); print("\nwrote results/audit_*.csv and figures/fig2_filter_rejection_heatmap.png")
print("\nPASS RATES:"); print(tab[["group", "n", "pass all 7 (n)", "pass all 7 %", "pass with Lipinski<=1 viol %", "QED>=0.5 only %"]].to_string(index=False))
print("\nBY CLASS:"); print(cls[["group", "n", "pass all 7 (n)"] + cols].to_string(index=False))
