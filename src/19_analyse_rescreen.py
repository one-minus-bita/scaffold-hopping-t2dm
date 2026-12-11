"""Analyse the blinded ZINC re-screen once the user returns docking results.
Input : rescreen/rescreen_results.csv  (code, run1, run2, run3, pocket[B|other|none], optional notes)
Key   : rescreen/key/rescreen_key.csv (arms; kept out of the project folder until unblinding)
Positive (primary) = mean affinity <= re-docked rosiglitazone value AND pocket == 'B'. Sensitivity: <= -6.9 (Sci Rep value); affinity-only (ignore pocket)."""
import sys, numpy as np, pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
res_f = sys.argv[1] if len(sys.argv) > 1 else "rescreen/rescreen_results.csv"; key_f = sys.argv[2] if len(sys.argv) > 2 else "rescreen/key/rescreen_key.csv"
R = pd.read_csv(res_f); K = pd.read_csv(key_f)[["code", "arm", "smiles"]]; D = K.merge(R, on="code", how="left")
runs = [c for c in ["run1", "run2", "run3"] if c in D]; D["aff"] = D[runs].mean(1); D["sd"] = D[runs].std(1)
cal = D[D.arm.str.startswith("calibration")].set_index("arm")
ref = {"calibration:Rosiglitazone": -6.9, "calibration:Pioglitazone": -8.5, "calibration:Troglitazone": -7.9}
print("CALIBRATION (re-docked vs Sci Rep):"); [print(f"  {a.split(':')[1]:14s} now {cal.loc[a,'aff']:.2f}  paper {v:.1f}  diff {cal.loc[a,'aff']-v:+.2f}") for a, v in ref.items()]
thr_new = cal.loc["calibration:Rosiglitazone", "aff"]; print(f"  max run-to-run SD in screen compounds: {D.sd.max():.2f}")
T = D[D.arm.isin(["similarity", "control"])].copy(); T["pocketB"] = T.pocket.astype(str).str.upper().eq("B")
rng = np.random.default_rng(42)
def test(name, pos):
    a = T.arm.eq("similarity"); x, y = int(pos[a].sum()), int(pos[~a].sum()); n1, n0 = a.sum(), (~a).sum()
    odds, p = fisher_exact([[x, n1 - x], [y, n0 - y]]); bs = [pos[a].values[rng.integers(0, n1, n1)].mean() - pos[~a].values[rng.integers(0, n0, n0)].mean() for _ in range(5000)]
    print(f"{name:42s} similarity {x}/{n1} ({x/n1:.0%})  control {y}/{n0} ({y/n0:.0%})  diff {x/n1-y/n0:+.2f} [{np.percentile(bs,2.5):+.2f},{np.percentile(bs,97.5):+.2f}]  Fisher p={p:.3f}")
print("\nPRIMARY / SENSITIVITY"); test(f"affinity<= {thr_new:.2f} (re-docked rosi) & pocket B", (T.aff <= thr_new) & T.pocketB)
test("affinity<= -6.9 (paper) & pocket B", (T.aff <= -6.9) & T.pocketB); test(f"affinity<= {thr_new:.2f}, any pocket", T.aff <= thr_new); test("pocket B only (any affinity)", T.pocketB)
u = mannwhitneyu(T.aff[T.arm == "similarity"], T.aff[T.arm == "control"]); print(f"\nmean affinity similarity {T.aff[T.arm=='similarity'].mean():.2f} vs control {T.aff[T.arm=='control'].mean():.2f}  (Mann-Whitney p={u.pvalue:.3f})")
T.to_csv("rescreen/rescreen_unblinded.csv", index=False)
