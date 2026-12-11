"""Figure 4 (manuscript version): (A) pooled retrieval of docking-positive natural products, ROC AUC with 95% bootstrap CI;
(B) PPARG, AUC(same-pocket positives) - AUC(off-pocket positives).
Data: results/4B_pooled_all_drugs_summary.csv, results/4B_property_baselines.csv, results/4B_ppar_same_minus_off_bootstrap.csv.
Output: figures/fig4_synthetic_to_np.png/.pdf (300 dpi)."""
import sys; sys.path.insert(0, "src")
import numpy as np, pandas as pd
from figstyle import *
from matplotlib.lines import Line2D
setup()
P = pd.read_csv("results/4B_pooled_all_drugs_summary.csv").set_index("method"); Bl = pd.read_csv("results/4B_property_baselines.csv", index_col=0)
D = pd.read_csv("results/4B_ppar_same_minus_off_bootstrap.csv"); rnd = P.loc["Random scores", "AUC"]; n_dec, n_pos = 3108, 259
M = P.drop(index="Random scores").sort_values("AUC", ascending=False); m = len(M)
ypos = {"Aromatic ring count": 0.0, "Fraction sp3 (low = positive)": 1.0}; ym = 3.0 + np.arange(m)
fig = plt.figure(figsize=(8, 6)); AL, AW, BL, BW, BOT, HT = 0.27, 0.335, 0.675, 0.31, 0.135, 0.80
a = fig.add_axes([AL, BOT, AW, HT]); b = fig.add_axes([BL, BOT, BW, HT])
YT, YB = -2.7, ym[-1] + 0.6
for ax in (a, b): ax.set_ylim(YB, YT); ax.set_yticks([]); clean(ax); ax.spines["bottom"].set_color(AXIS)
x0a = -(AL - 0.008) / AW; x1a = (BL - AL) / AW - 0.03; x0b = -(BL - AL - AW - 0.03) / BW
for i in range(m):
    if i % 2 == 0: band(a, ym[i], x0=x0a, x1=x1a); band(b, ym[i], x0=x0b, x1=1.012)
def vline(ax, x, y0, **kw): ax.plot([x, x], [y0, YB], zorder=kw.pop("zorder", 0.5), **kw)
LBL = dict(transform=btf(a.transAxes, a.transData), ha="left", va="center", fontsize=8.8)
# ---- A
a.set_xlim(0.35, 0.735); a.set_xticks([0.4, 0.5, 0.6, 0.7]); a.set_xticklabels(["0.4", "0.5", "0.6", "0.7"], fontsize=8.5)
for g in (0.4, 0.6, 0.7): vline(a, g, -1.2, color=GRID, lw=1)
for g in (0.5, rnd): vline(a, g, -2.3, color="#8a93a0", ls=":", lw=1.3, zorder=1)
a.text(0.497, -2.0, "chance (0.5)", ha="right", va="center", fontsize=8, color=MUTE); a.text(rnd + 0.004, -2.0, f"random scores ({rnd:.3f})", ha="left", va="center", fontsize=8, color=MUTE)
for k, lab in (("Aromatic ring count", "Aromatic ring count"), ("Fraction sp3 (low = positive)", "Fsp3 (low = positive)")):
    a.scatter(Bl.loc[k, "AUC"], ypos[k], marker="D", s=40, color=GOLD, zorder=4, edgecolor="white", linewidth=1); a.text(x0a + 0.008, ypos[k], lab, **LBL)
for i, (name, r) in enumerate(M.iterrows()):
    a.plot([r.AUC_CI_lo, r.AUC_CI_hi], [ym[i]] * 2, color=BLUE_L, lw=1.5, zorder=2)
    for e in (r.AUC_CI_lo, r.AUC_CI_hi): a.plot([e, e], [ym[i] - 0.16, ym[i] + 0.16], color=BLUE_L, lw=1.5, zorder=2)
    a.scatter(r.AUC, ym[i], s=44, color=BLUE, zorder=4, edgecolor="white", linewidth=1.1); a.text(x0a + 0.008, ym[i], name.replace("+", " + ").replace("centred", "centered"), **LBL)
a.set_xlabel("ROC AUC: docking-positive natural\nproducts vs matched decoys", fontsize=8.8, labelpad=5)
fig.text(0.012, 0.962, "A", fontsize=11, fontweight="bold"); fig.text(0.04, 0.962, f"Pooled retrieval ({n_pos} positives, {n_dec} decoys)", fontsize=10.5, fontweight="semibold")
# ---- B
d = {q: D[D.queries.str.startswith(q)].set_index("method") for q in ("rosi", "trog")}
b.set_xlim(-0.315, 0.435); b.set_xticks([-0.2, 0, 0.2, 0.4]); b.set_xticklabels(["−0.2", "0.0", "0.2", "0.4"], fontsize=8.5)
for g in (-0.2, 0.2, 0.4): vline(b, g, ym[0] - 0.6, color=GRID, lw=1)
vline(b, 0, ym[0] - 0.6, color="#7c8591", lw=1.6, zorder=1)
for i, name in enumerate(M.index):
    for q, off, mk, col, lcol, ms in (("rosi", -0.21, "o", BLUE, BLUE_L, 36), ("trog", 0.21, "s", RED, RED_L, 26)):
        r = d[q].loc[name]; yy = ym[i] + off; lc = col if bool(r.ci_excludes_0) else lcol; lw = 2.3 if bool(r.ci_excludes_0) else 1.5
        b.plot([r.ci_lo, r.ci_hi], [yy, yy], color=lc, lw=lw, zorder=2)
        for e in (r.ci_lo, r.ci_hi): b.plot([e, e], [yy - 0.13, yy + 0.13], color=lc, lw=lw, zorder=2)
        b.scatter(r.diff_mean, yy, marker=mk, s=ms, color=col, zorder=4, edgecolor="white", linewidth=1)
b.set_xlabel("AUC(same-pocket positives) −\nAUC(off-pocket positives)", fontsize=8.8, labelpad=5)
fig.text(BL - 0.03, 0.962, "B", fontsize=11, fontweight="bold"); fig.text(BL - 0.003, 0.962, "PPARG: same vs off pocket", fontsize=10.5, fontweight="semibold")
for k, (txt, mk, col, s) in enumerate((("Pocket-B: rosiglitazone, pioglitazone", "o", BLUE, 34), ("Pocket-A: troglitazone", "s", RED, 24))):
    b.scatter(-0.295, -2.25 + 0.62 * k, marker=mk, s=s, color=col, clip_on=False, zorder=5); b.text(-0.265, -2.25 + 0.62 * k, txt, ha="left", va="center", fontsize=8.3)
b.plot([-0.305, -0.285], [-1.0, -1.0], color=BLUE, lw=2.3, clip_on=False); b.text(-0.265, -1.0, "Solid: 95% interval excludes 0", ha="left", va="center", fontsize=8.3, color=MUTE)
b.text(-0.012, 0.15, "off-pocket higher", ha="right", va="center", fontsize=7.8, color=MUTE); b.text(0.012, 0.15, "same-pocket higher", ha="left", va="center", fontsize=7.8, color=MUTE)
h = [Line2D([], [], marker="D", ls="", color=GOLD, ms=6, label="Property-only (no query)"), Line2D([], [], marker="o", ls="", color=BLUE, ms=6.5, label="Drug similarity (35 query drugs)")]
fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.005, 0.0), frameon=False, fontsize=8, handletextpad=0.2, labelspacing=0.5, borderaxespad=0.2)
fig.savefig("figures/fig4_synthetic_to_np.png", dpi=300); fig.savefig("figures/fig4_synthetic_to_np.pdf")
