"""Figure 5 (manuscript version): (A) pooled ROC AUC with the original vs the aromaticity/Fsp3-matched decoys (35 query drugs);
(B) per-target ROC AUC (matched decoys; queries = the target's reference ligands) for targets with >= 10 positives.
Data: results/4B_pooled_all_drugs_summary.csv, results/arom/4B_pooled_all_drugs_summary.csv, results/arom/4C_per_target.csv.
Output: figures/fig5_aromatic_control_and_4C.png/.pdf (300 dpi)."""
import sys; sys.path.insert(0, "src")
import numpy as np, pandas as pd
from figstyle import *
setup()
a0 = pd.read_csv("results/4B_pooled_all_drugs_summary.csv").set_index("method"); a1 = pd.read_csv("results/arom/4B_pooled_all_drugs_summary.csv").set_index("method")
keep = [k for k in a1.index if k != "Random scores"]; a0, a1 = a0.loc[keep + ["Random scores"]], a1.loc[keep + ["Random scores"]]
order = a1.loc[keep].sort_values("AUC", ascending=False).index.tolist(); m = len(order)
c = pd.read_csv("results/arom/4C_per_target.csv"); c = c[c.n_pos >= 10]
meths = [("ECFP4 centroid", "ECFP4 centroid"), ("Gobbi 2D", "Gobbi 2D"), ("MACCS", "MACCS"), ("USRCAT", "USRCAT"), ("ErG centroid", "ErG centroid"), ("ECFP4", "ECFP4")]
nq = [("Random scores", "Random scores"), ("[baseline] aromatic rings", "Aromatic ring count"), ("[baseline] low Fsp3", "Fsp3 (low = positive)")]
tcol = {"INSR": GOLD, "PPARG": BLUE, "PTPN1": RED}
fig = plt.figure(figsize=(8, 5.6)); AL, AW, BL, BW, BOT, HT = 0.205, 0.27, 0.665, 0.275, 0.265, 0.625
a = fig.add_axes([AL, BOT, AW, HT]); b = fig.add_axes([BL, BOT, BW, HT])
for ax in (a, b): clean(ax); ax.set_yticks([]); ax.spines["bottom"].set_color(AXIS)
# ---- A
ya = list(np.arange(m)) + [m + 1.25]; a.set_ylim(m + 1.9, -1.35); a.set_xlim(0.37, 0.74)
x0a = -(AL - 0.008) / AW
for i in range(m):
    if i % 2 == 0: band(a, i, x0=x0a, x1=1.0 + 0.02)
band(a, ya[-1], x0=x0a, x1=1.02)
for g in (0.4, 0.6, 0.7): a.plot([g, g], [-0.5, m + 1.9], color=GRID, lw=1, zorder=0.5)
a.plot([0.5, 0.5], [-1.2, m + 1.9], color="#8a93a0", ls=":", lw=1.3, zorder=1); a.text(0.5, -1.0, "chance (0.5)", ha="center", va="center", fontsize=8, color=MUTE, bbox=dict(fc="white", ec="none", pad=1))
LBL = dict(transform=btf(a.transAxes, a.transData), ha="left", va="center")
for i, k in enumerate(order + ["Random scores"]):
    yy = ya[i] if i < m else ya[-1]
    lab = k.replace("+", " + "); fnt = dict(fontsize=8.8, style="italic" if k == "Random scores" else "normal", color=MUTE if k == "Random scores" else INK)
    a.text(x0a + 0.008, yy, lab, **LBL, **fnt)
    for df, off, col, ecol, ms in ((a0, -0.2, "#82aac4", "#c9dbe7", 38), (a1, 0.2, BLUE, "#8fb5cc", 42)):
        r = df.loc[k]; y2 = yy + off
        a.plot([r.AUC_CI_lo, r.AUC_CI_hi], [y2, y2], color=ecol, lw=1.5, zorder=2)
        for e in (r.AUC_CI_lo, r.AUC_CI_hi): a.plot([e, e], [y2 - 0.14, y2 + 0.14], color=ecol, lw=1.5, zorder=2)
        a.scatter(r.AUC, y2, s=ms, color=col, zorder=4, edgecolor="white", linewidth=1)
a.text(x0a + 0.008, m + 0.2, "NO QUERY", fontsize=8.3, fontweight="semibold", color=MUTE, ha="left", va="center", transform=btf(a.transAxes, a.transData))
a.plot([0.43, 0.73], [m + 0.2, m + 0.2], color=AXIS, lw=1); 
r0, r1 = a0.loc["ECFP4 centroid", "AUC"], a1.loc["ECFP4 centroid", "AUC"]
a.text(0.378, 0, f"{r0:.3f} → {r1:.3f}", fontsize=8.5, fontweight="bold", va="center", zorder=6, bbox=dict(fc=BAND, ec="none", pad=1.5))
a.set_xticks([0.4, 0.5, 0.6, 0.7]); a.set_xticklabels(["0.4", "0.5", "0.6", "0.7"], fontsize=8.5)
a.set_xlabel("ROC AUC: docking-positive natural\nproducts vs decoys (35 query drugs)", fontsize=8.8, labelpad=5)
# ---- B
rows = list(range(len(meths))); yb = rows + [len(meths) + 1.2 + k for k in range(3)]; b.set_ylim(yb[-1] + 0.75, -1.35); b.set_xlim(0.33, 0.68)
x0b = -(BL - AL - AW - 0.03) / BW
for i, y_ in enumerate(yb):
    if i % 2 == 0: band(b, y_, x0=x0b, x1=1.0 + 0.012)
for g in (0.4, 0.6): b.plot([g, g], [-0.5, yb[-1] + 0.75], color=GRID, lw=1, zorder=0.5)
b.plot([0.5, 0.5], [-1.2, yb[-1] + 0.75], color="#8a93a0", ls=":", lw=1.3, zorder=1); b.text(0.5, -1.0, "chance (0.5)", ha="center", va="center", fontsize=8, color=MUTE, bbox=dict(fc="white", ec="none", pad=1))
LB = dict(transform=btf(b.transAxes, b.transData), ha="left", va="center")
for (key, lab), y_ in zip(meths + nq, yb):
    b.text(x0b + 0.012, y_, lab, fontsize=8.8, style="italic" if key in dict(nq) else "normal", color=MUTE if key in dict(nq) else INK, **LB)
    for t, off in zip(("INSR", "PPARG", "PTPN1"), (-0.27, 0, 0.27)):
        s = c[(c.target == t) & (c.method == key)].iloc[0]; b.scatter(s.AUC, y_ + off, s=34, color=tcol[t], zorder=4, edgecolor="white", linewidth=0.9)
b.text(x0b + 0.012, len(meths) + 0.2, "NO QUERY", fontsize=8.3, fontweight="semibold", color=MUTE, **LB); b.plot([0.345, 0.675], [len(meths) + 0.2] * 2, color=AXIS, lw=1)
b.set_xticks([0.4, 0.5, 0.6]); b.set_xticklabels(["0.4", "0.5", "0.6"], fontsize=8.5)
b.set_xlabel("ROC AUC, aromaticity-matched decoys;\nqueries = the target’s reference ligands", fontsize=8.8, labelpad=5)
# ---- titles and legends
fig.text(0.012, 0.962, "A", fontsize=11, fontweight="bold"); fig.text(0.042, 0.962, "Pooled retrieval, two decoy sets", fontsize=10.5, fontweight="semibold")
fig.text(0.515, 0.962, "B", fontsize=11, fontweight="bold"); fig.text(0.545, 0.962, "Per-target retrieval, matched decoys", fontsize=10.5, fontweight="semibold")
lg = fig.add_axes([0, 0, 1, 1]); lg.axis("off"); lg.set_xlim(0, 1); lg.set_ylim(0, 1)
for k, (txt, col, ecol) in enumerate((("Decoys matched on size and polarity only", "#82aac4", "#c9dbe7"), ("Also matched on aromatic rings and Fsp3", BLUE, "#8fb5cc"))):
    y_ = 0.108 - 0.04 * k; lg.plot([0.012, 0.03], [y_] * 2, color=ecol, lw=1.5); lg.scatter(0.021, y_, s=36, color=col, edgecolor="white", linewidth=0.9, zorder=3); lg.text(0.04, y_, txt, fontsize=8.5, va="center")
lg.plot([0.012, 0.03], [0.028] * 2, color="#8fb5cc", lw=1.5); [lg.plot([x, x], [0.019, 0.037], color="#8fb5cc", lw=1.5) for x in (0.012, 0.03)]; lg.text(0.04, 0.028, "Bars: 95% bootstrap interval", fontsize=8.5, va="center", color=MUTE)
npos = c.groupby("target").n_pos.first()
for k, t in enumerate(("INSR", "PPARG", "PTPN1")):
    y_ = 0.108 - 0.04 * k; lg.scatter(0.515, y_, s=36, color=tcol[t], zorder=3); lg.text(0.535, y_, t, fontsize=8.8, fontweight="bold", va="center"); lg.text(0.60, y_, f"{int(npos[t])} positives", fontsize=8.5, color=MUTE, va="center")
fig.savefig("figures/fig5_aromatic_control_and_4C.png", dpi=300); fig.savefig("figures/fig5_aromatic_control_and_4C.pdf")
