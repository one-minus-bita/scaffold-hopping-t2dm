"""Unblinded analysis of the PPARG ZINC re-screen, exactly as in rescreen/ANALYSIS_PLAN_LOCKED.md."""
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
K = pd.read_csv("rescreen/key/rescreen_key.csv")[["code", "arm", "score", "MW", "logP"]]
A = pd.read_csv("rescreen/affinity_pyrx_vs_vina125.csv", index_col=0).rename_axis("code").reset_index()
S = pd.read_csv("rescreen/site_overlap_blind.csv")[["code", "in_site", "site_frac"]]
P = pd.read_csv("rescreen/pose_descriptors.csv"); P["code"] = P.file.str.replace("_out.pdbqt", "", regex=False)
ref = P.set_index("code").affinity_model1
D = K.merge(A, on="code").merge(S, on="code")
cal = D[D.arm.str.startswith("calibration")].set_index("arm")
paper = {"calibration:Rosiglitazone": -6.9, "calibration:Pioglitazone": -8.5, "calibration:Troglitazone": -7.9}
print("CALIBRATION  (paper | PyRx typed | Vina1.2.5 here)")
for a, v in paper.items(): print(f"  {a.split(':')[1]:14s} {cal.loc[a].name and v:5.1f} | {cal.loc[a,'pyrx']:5.1f} | {cal.loc[a,'vina125']:6.2f}   [{cal.loc[a,'code']}]")
thr_v = cal.loc["calibration:Rosiglitazone", "vina125"]; thr_p = cal.loc["calibration:Rosiglitazone", "pyrx"]; thr_ref = ref["REF_rosi"]
print(f"  thresholds: Vina {thr_v:.2f} | PyRx {thr_p:.1f} | REF_rosi (PyRx pose re-docked) {thr_ref:.2f}")
T = D[D.arm.isin(["similarity", "control"])].copy(); a = T.arm.eq("similarity"); n1, n0 = int(a.sum()), int((~a).sum())
rng = np.random.default_rng(42)
def test(name, pos):
    pos = pos.astype(float); x, y = int(pos[a].sum()), int(pos[~a].sum())
    _, p = fisher_exact([[x, n1 - x], [y, n0 - y]]); pa, pc = pos[a].values, pos[~a].values
    bs = [pa[rng.integers(0, n1, n1)].mean() - pc[rng.integers(0, n0, n0)].mean() for _ in range(5000)]
    print(f"  {name:46s} sim {x:2d}/{n1} ({x/n1:4.0%})  ctrl {y:2d}/{n0} ({y/n0:4.0%})  diff {x/n1-y/n0:+.2f} [{np.percentile(bs,2.5):+.2f},{np.percentile(bs,97.5):+.2f}]  p={p:.3f}")
print(f"\nPRIMARY\n"); test(f"affinity <= {thr_v:.2f} (Vina, RS021), any site", T.vina125 <= thr_v)
print("\nSECONDARY (descriptive)"); 
test("S1 hit & in-site", (T.vina125 <= thr_v) & T.in_site); test("S2 affinity <= -6.9 (paper value)", T.vina125 <= -6.9)
test(f"S3 affinity <= {thr_ref:.2f} (REF_rosi)", T.vina125 <= thr_ref); test(f"S4 PyRx typed <= {thr_p:.1f}", T.pyrx <= thr_p)
test("S5 hit in both pipelines", (T.vina125 <= thr_v) & (T.pyrx <= thr_p))
print("\nCONTINUOUS (S6), more negative = better")
for c, nm in [("vina125", "Vina 1.2.5"), ("pyrx", "PyRx typed")]:
    u = mannwhitneyu(T[c][a], T[c][~a]); print(f"  {nm:11s} sim mean {T[c][a].mean():.2f} (SD {T[c][a].std():.2f})  ctrl mean {T[c][~a].mean():.2f} (SD {T[c][~a].std():.2f})  diff {T[c][a].mean()-T[c][~a].mean():+.2f}  P(sim better)={1-u.statistic/(n1*n0):.2f}  MWU p={u.pvalue:.3f}")
print(f"\nin-site: similarity {int(T.in_site[a].sum())}/{n1}, control {int(T.in_site[~a].sum())}/{n0}")
r = np.corrcoef(T.vina125, T.MW)[0, 1]; print(f"affinity vs MW correlation (size effect): r={r:.2f}")
T.to_csv("rescreen/rescreen_unblinded.csv", index=False)
