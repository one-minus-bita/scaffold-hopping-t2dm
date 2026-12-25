"""Figures 6 and 7 of the expanded manuscript (experimental-activity benchmark). Outputs figures/fig6_*.png/.pdf, fig7_*.png/.pdf (300 dpi)."""
import sys; sys.path.insert(0, "src")
from figstyle import *
import numpy as np, pandas as pd
setup(); R = "results/expansion/"
M = pd.read_csv(R + "expansion_macro.csv"); P = pd.read_csv(R + "expansion_per_target.csv")
M = M[(M.metric == "AUC") & (M.library == "full")]
ST = pd.read_csv(R + "benchmark_set_summary.csv").set_index("target").positives
T = ["PTPN1", "PPARG", "GSK3B", "AKR1B1", "HSD11B1", "DPP4", "PPARA", "PPARD", "MGAM"]
meth = M[(M.regime == "target") & (M.method != "Random")].sort_values("macro", ascending=True).method.tolist()   # bottom -> top
ran = M[(M.regime == "target") & (M.method == "Random")].macro.iloc[0]
# ---------------- Figure 6  (sized for a 6.5-inch column: fonts stay >= 6.5 pt after scaling)
n = len(meth); fig = plt.figure(figsize=(8.8, 5.7)); Y0, H = 0.17, 0.70
ax = fig.add_axes([0.285, Y0, 0.215, H]); ay = np.arange(n)
for k in range(n):
    if k % 2 == 0: band(ax, k, x0=-0.62, x1=1.0)
for reg, col, off, lab in [("approved35", RED, 0.17, "35 approved drugs as queries"), ("target", BLUE, -0.17, "Potent target ligands as queries")]:
    d = M[M.regime == reg].set_index("method")
    ax.errorbar([d.macro[m] for m in meth], ay + off, xerr=[[d.macro[m] - d.lo[m] for m in meth], [d.hi[m] - d.macro[m] for m in meth]], fmt="o", ms=5, color=col, ecolor=col, elinewidth=1.3, capsize=0, label=lab, zorder=3)
ax.axvline(0.5, color=MUTE, lw=1, ls=":", zorder=1); ax.set_yticks(ay); ax.set_yticklabels(meth, fontsize=10); ax.set_ylim(-0.5, n - 0.5); ax.set_xlim(0.36, 0.66)
ax.set_xticks([0.4, 0.5, 0.6]); ax.tick_params(axis="x", labelsize=9.5)
ax.set_xlabel("Macro-average ROC AUC\nover 9 targets (95% CI)", fontsize=9.5); clean(ax)
h, l = ax.get_legend_handles_labels(); fig.legend(h, l, loc="upper left", frameon=False, fontsize=9.5, ncol=1, bbox_to_anchor=(0.045, 1.01), labelspacing=0.25, handletextpad=0.3)
fig.text(0.005, 0.955, "A", fontweight="bold", fontsize=13)
bx = fig.add_axes([0.535, Y0, 0.37, H]); hm = P[(P.regime == "target") & (P.library == "full") & (P.method != "Random")].pivot(index="method", columns="target", values="AUC").loc[meth[::-1], T]
im = bx.imshow(hm.values, cmap="RdBu_r", vmin=0.2, vmax=0.8, aspect="auto")
bx.set_xticks(range(len(T))); bx.set_xticklabels([f"{t} ({ST[t]})" for t in T], rotation=45, ha="right", fontsize=9.2, rotation_mode="anchor"); bx.set_yticks([])
for i in range(hm.shape[0]):
    for j in range(hm.shape[1]): bx.text(j, i, f"{hm.values[i, j]:.2f}", ha="center", va="center", fontsize=8, color="white" if abs(hm.values[i, j] - 0.5) > 0.2 else INK)
for sp in bx.spines.values(): sp.set_visible(False)
bx.tick_params(length=0); fig.text(0.515, 0.955, "B", fontweight="bold", fontsize=13)
bx.set_title("Per-target AUC, target ligands as queries\n(positives per target in brackets)", fontsize=9.5, loc="left", pad=6)
cax = fig.add_axes([0.925, Y0, 0.014, H]); cb = fig.colorbar(im, cax=cax); cb.set_label("ROC AUC (0.5 = chance)", fontsize=9.5); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=9)
fig.savefig("figures/fig6_measured_activity_retrieval.png", dpi=450); fig.savefig("figures/fig6_measured_activity_retrieval.pdf"); plt.close(fig)
# ---------------- Figure 7
L = pd.read_csv(R + "notation_source_leakage_np_only.csv").set_index("notation").AUC; NR = pd.read_csv(R + "notation_retrieval_per_target.csv")
NR = NR[NR.library == "full"]
order = ["emb_raw", "emb", "emb_flat", "emb_rand1", "emb_rand2", "emb_rand3"]
lab = {"emb_raw": "As stored", "emb": "Canonical", "emb_flat": "No stereo", "emb_rand1": "Random 1", "emb_rand2": "Random 2", "emb_rand3": "Random 3"}
fig, (a, b) = plt.subplots(1, 2, figsize=(8.4, 3.8), gridspec_kw={"width_ratios": [1, 1.3], "wspace": 0.32})
a.bar(range(6), [L[o] for o in order], color=[RED] + [BLUE] * 5, width=0.62); a.axhline(0.5, color=MUTE, lw=1, ls=":")
for i, o in enumerate(order): a.text(i, L[o] + 0.012, f"{L[o]:.2f}", ha="center", fontsize=9)
a.set_xticks(range(6)); a.set_xticklabels([lab[o] for o in order], fontsize=9.5, rotation=40, ha="right", rotation_mode="anchor"); a.set_ylim(0.45, 1.02); a.tick_params(axis="y", labelsize=9.5)
a.set_ylabel("Source-prediction AUC\n(COCONUT vs ChEMBL/NPASS)", fontsize=9.5); clean(a, left=True); a.set_title("A", loc="left", fontweight="bold", fontsize=13)
rng = np.random.default_rng(1)
for k, (reg, name) in enumerate([("approved35", "35 approved drugs as queries"), ("target", "Potent target ligands as queries")]):
    for i, o in enumerate(order):
        v = NR[(NR.regime == reg) & (NR.notation == o)].set_index("target").AUC; x = i + (k - 0.5) * 0.36
        b.scatter(x + rng.uniform(-0.05, 0.05, len(v)), v.values, s=12, color=(RED_L if k == 0 else BLUE_L), zorder=2, linewidths=0)
        b.scatter([x], [v.mean()], marker="D", s=40, color=(RED if k == 0 else BLUE), zorder=3, label=name if i == 0 else None)
b.axhline(0.5, color=MUTE, lw=1, ls=":"); b.set_xticks(range(6)); b.set_xticklabels([lab[o] for o in order], fontsize=9.5, rotation=40, ha="right", rotation_mode="anchor"); b.set_ylim(0.3, 1.0); b.tick_params(axis="y", labelsize=9.5)
b.set_ylabel("ChemBERTa-2 retrieval AUC\n(points: 9 targets; diamond: mean)", fontsize=9.5)
clean(b, left=True); b.legend(frameon=False, fontsize=9, loc="upper right"); b.set_title("B", loc="left", fontweight="bold", fontsize=13)
fig.subplots_adjust(left=0.1, right=0.985, bottom=0.25, top=0.9)
fig.savefig("figures/fig7_notation_artifact_measured.png", dpi=450); fig.savefig("figures/fig7_notation_artifact_measured.pdf")
