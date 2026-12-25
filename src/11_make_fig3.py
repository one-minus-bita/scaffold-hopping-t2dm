"""Figure 3 (manuscript version): mean BEDROC20, random split vs leave-one-class-out (LOCO).
Data: results/loco_summary.csv.  Output: figures/fig3_loco_vs_random.png/.pdf (300 dpi)."""
import sys; sys.path.insert(0, "src")
import numpy as np, pandas as pd
from figstyle import *
from matplotlib.lines import Line2D
setup()
S = pd.read_csv("results/loco_summary.csv"); rnd = S.set_index("method").loc["Random scores", "BEDROC20"]; n_cls = int(S["n_classes_n>=2"].iloc[0])
T = S[S.method != "Random scores"].sort_values("BEDROC20_random_split", ascending=False).reset_index(drop=True); n = len(T)
fig, ax = plt.subplots(figsize=(8, 4.7)); L, R = 0.335, 0.985; fig.subplots_adjust(left=L, right=R, top=0.985, bottom=0.125)
ax.set_xlim(-0.02, 0.92); ax.set_ylim(n + 0.25, -0.65); x0 = -(L - 0.006) / (R - L)
hi = T.index[T.method == "ECFP4"][0]; band(ax, hi, x0=x0, x1=1.012)
for g in (0.2, 0.4, 0.6, 0.8): ax.axvline(g, color=GRID, lw=1, zorder=0.5)
ax.axvline(0, color=AXIS, lw=1.2, zorder=0.6); ax.axvline(rnd, color="#8a93a0", ls=":", lw=1.3, zorder=1)
for i, r in T.iterrows():
    ax.plot([min(r.BEDROC20, r["BEDROC20_classes_n>=2"]), r.BEDROC20_random_split], [i, i], color="#c2c8d2", lw=2.4, solid_capstyle="round", zorder=1)
ek = dict(edgecolor="white", linewidth=1.3)
ax.scatter(T.BEDROC20_random_split, T.index, s=62, color=BLUE, zorder=3, **ek)
ax.scatter(T.BEDROC20, T.index, s=62, color=RED, zorder=4, **ek)
ax.scatter(T["BEDROC20_classes_n>=2"], T.index, s=52, marker="D", color=GOLD, zorder=3, **ek)
ax.set_yticks([])
for i, m in zip(T.index, T.method): ax.text(x0 + 0.012, i, m.replace("+", " + ").replace("centred", "centered"), transform=btf(ax.transAxes, ax.transData), ha="left", va="center", fontsize=9.5, fontweight="bold" if i == hi else "normal")
r = T.loc[hi]; ax.text(r.BEDROC20_random_split + 0.025, hi, f"{r.BEDROC20_random_split:.2f} → {r.BEDROC20:.2f}", va="center", fontsize=9.5)
ax.text(rnd + 0.012, n - 0.1, f"random scores, LOCO ({rnd:.3f})", fontsize=8.5, color=MUTE, va="center")
ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8]); ax.set_xticklabels(["0.0", "0.2", "0.4", "0.6", "0.8"], fontsize=9); ax.set_xlabel("Mean BEDROC (α = 20)", fontsize=10)
clean(ax); ax.spines["bottom"].set_color(AXIS)
hs = [Line2D([], [], marker="o", ls="", color=BLUE, ms=7.5, label="Random split (leave-one-active-out)"), Line2D([], [], marker="o", ls="", color=RED, ms=7.5, label=f"LOCO, all 7 classes"),
      Line2D([], [], marker="D", ls="", color=GOLD, ms=6.5, label=f"LOCO, classes with ≥ 2 tested actives (n = {n_cls})")]
ax.legend(handles=hs, frameon=False, loc="lower right", bbox_to_anchor=(1.0, 0.045), fontsize=9, labelspacing=0.55, handletextpad=0.3)
fig.savefig("figures/fig3_loco_vs_random.png", dpi=300); fig.savefig("figures/fig3_loco_vs_random.pdf")
