"""Figure 2 (manuscript version): share of each compound group failing each cascade criterion.
Data: results/audit_filter_pass_rates.csv.  Output: figures/fig2_filter_rejection_heatmap.png/.pdf (300 dpi)."""
import sys; sys.path.insert(0, "src")
import numpy as np, pandas as pd
from figstyle import *
from matplotlib.patches import FancyBboxPatch
from matplotlib.colors import LinearSegmentedColormap
setup()
t = pd.read_csv("results/audit_filter_pass_rates.csv").set_index("group")
cols = [c for c in t.columns if c.startswith("fail % ")]
rows = [("Reference", "Approved antidiabetics (notebook)", "Approved antidiabetics"), ("Reference", "DrugBank reference ligands", "DrugBank reference ligands"),
        ("Shortlist", "Shortlist: plant-derived", "Plant-derived"), ("Shortlist", "Shortlist: synthetic / non-plant", "Synthetic / non-plant"),
        ("Docked", "Docked, docking-positive, not shortlisted", "Docking-positive, not shortlisted"), ("Docked", "Docked, not docking-positive", "Not docking-positive"),
        ("Ro5\nexceptions", "Ro5 exceptions (File 5, n=7)", "File 5")]
heads = [("Lipinski", "0 violations"), ("Veber", ""), ("Egan", ""), ("PAINS-free", ""), ("QED", "≥ 0.5"), ("SAS", "≤ 4"), ("Pred. logS", "≥ −5")]
cmap = LinearSegmentedColormap.from_list("seq", [(0, "#f2f7fc"), (0.14, "#d8eaf7"), (0.25, "#b9dcf1"), (0.43, "#86bde3"), (0.56, "#62a3cd"), (0.71, "#34799f"), (0.86, "#135781"), (1, "#00314f")])
W, H = 1200, 590
fig = plt.figure(figsize=(8, 8 * H / W)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis("off")
cx = [529, 618, 708, 811, 914, 1004, 1093]; cw = 84.5; ch = 49.5
rowc = [142, 197, 279, 333, 415, 469, 543]                       # row centres
# legend (colour bar)
ax.text(16, 24, "% of compounds failing the criterion", fontsize=9, color=MUTE, va="center")
grad = np.linspace(0, 1, 256)[None, :]; ax.imshow(grad, extent=[16, 296, 57, 40], cmap=cmap, aspect="auto", zorder=1)
ax.set_xlim(0, W); ax.set_ylim(H, 0)
for v in (0, 25, 50, 75, 100):
    x = 16 + 280 * v / 100; ax.plot([x, x], [57, 62], color=MUTE, lw=0.7); ax.text(x, 78, str(v), ha="center", va="center", fontsize=9, color=MUTE)
# column headers
for name, (x0, x1) in {"PROPERTY RULES": (529, 792), "ALERTS": (811, 895), "SCORES & PREDICTIONS": (914, 1177)}.items():
    ax.text((x0 + x1) / 2, 24, name, ha="center", va="center", fontsize=9, color=MUTE, fontweight="semibold")
    ax.plot([x0, x1], [42, 42], color=AXIS, lw=1.3)
for (nm, sub), x in zip(heads, cx):
    ax.text(x + cw / 2, 66, nm, ha="center", va="center", fontsize=9.5, fontweight="semibold")
    if sub: ax.text(x + cw / 2, 87, sub, ha="center", va="center", fontsize=8, color=MUTE)
ax.text(500, 66, "n", ha="right", va="center", fontsize=9.5, color=MUTE, style="italic", fontweight="semibold")
# rows
seen = set()
for (grp, key, lab), yc in zip(rows, rowc):
    r = t.loc[key]
    if grp not in seen:
        seen.add(grp); ys = [rc for (g, _, _), rc in zip(rows, rowc) if g == grp]
        ax.text(16, np.mean(ys) + 2, grp, fontsize=10.5, fontweight="semibold", va="center", linespacing=1.1)
    ax.text(151, yc, lab, fontsize=9.5, va="center"); ax.text(500, yc, f"{int(r.n)}", fontsize=9.5, va="center", ha="right", color=MUTE)
    for c, x in zip(cols, cx):
        v = float(r[c]); ax.add_patch(FancyBboxPatch((x, yc - ch / 2), cw, ch, boxstyle="round,pad=0,rounding_size=4.5", fc=cmap(v / 100), ec="none", zorder=2))
        ax.text(x + cw / 2, yc, f"{v:.0f}", ha="center", va="center", fontsize=10.5, zorder=3, color=("white" if v >= 65 else ("#8a96a3" if v == 0 else INK)))
for yl in (236, 372, 507): ax.plot([16, 500], [yl, yl], color=AXIS, lw=1.3)
fig.savefig("figures/fig2_filter_rejection_heatmap.png", dpi=300); fig.savefig("figures/fig2_filter_rejection_heatmap.pdf")
