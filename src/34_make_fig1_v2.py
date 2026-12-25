"""Figure 1 (version 2, six experiments): study workflow. Counts are the ones used in the paper
(523 audited compounds = 21 + 34 + 54 + 12 + 198 + 204; 7 Ro5 exceptions lie inside these groups).
Output: figures/fig1_workflow_v2.png/.pdf (300 dpi)."""
import sys; sys.path.insert(0, "src")
from figstyle import *
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
setup()
NAVY, GREY = "#1f3a68", "#5b6675"
fig = plt.figure(figsize=(13.2, 5.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 165); ax.set_ylim(0, 82); ax.axis("off")

def box(x, y, w, h, title, lines, tag, edge=NAVY, fill="#f1f5fb", lw=1.8):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.5", fc=fill, ec=edge, lw=lw))
    ax.text(x + 1.8, y + h - 2.6, title, fontsize=11.5, fontweight="bold", color=INK, va="top")
    ax.text(x + w - 1.6, y + h - 2.6, tag, fontsize=10.5, color=edge, fontweight="bold", ha="right", va="top")
    ax.text(x + 1.8, y + h - 8.2, "\n".join(lines), fontsize=8.0, color=INK, va="top", linespacing=1.36)

def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=13, color=NAVY, lw=1.8, shrinkA=0, shrinkB=0))

ax.text(1.0, 80.2, "Inputs and representations", fontsize=11, fontweight="bold", va="center")
TW, TH, TY = 50, 26, 50.5
box(1.0, TY, TW, TH, "Source data", ["• Docking table of the earlier study", "   (14 targets; reconciled, Supplementary File 1)", "• 35 approved antidiabetics in 7 classes", "• ZINC250k and COCONUT decoy pools", "• Measured activities: ChEMBL 37, NPASS 3.0,", "   COCONUT 12-2026 (9 targets)"], "A")
box(57.5, TY, TW, TH, "Curation", ["• RDKit: largest fragment, neutralize,", "   canonical tautomer, canonical SMILES", "• 523 compounds standardized", "• MW, cLogP, HBD, HBA, RotB,", "   aromatic rings, Fsp3"], "B")
box(114, TY, TW, TH, "Representations", ["• ECFP4 (bits, counts), MACCS, ErG, Gobbi 2D", "• USRCAT (3D; ETKDGv3, MMFF94s)", "• ChemBERTa-2 (canonical SMILES)", "• MaxSim, centroid, rank fusion:", "   14 methods plus random scores"], "C")
arrow(51.4, TY + TH / 2, 56.9, TY + TH / 2); arrow(107.9, TY + TH / 2, 113.4, TY + TH / 2)
W, H, Y = 25.6, 37, 1.2; xs = [1.0 + k * 27.48 for k in range(6)]; cx = [x + W / 2 for x in xs]; BUS = 42.2
ax.text(1.0, 45.8, "Experiments", fontsize=11, fontweight="bold", va="center")
ax.plot([82.5, 82.5], [TY - 0.2, BUS], color=NAVY, lw=1.8, solid_capstyle="butt"); ax.plot([cx[0], cx[-1]], [BUS, BUS], color=NAVY, lw=1.8, solid_capstyle="butt")
for c in cx: arrow(c, BUS, c, Y + H + 0.3)
box(xs[0], Y, W, H, "Filter audit", ["• 7-criterion drug-likeness", "   cascade", "• 523 compounds in 6 groups:", "   21 approved drugs, 34 DrugBank", "   ligands, 66 shortlisted, 402", "   other docked (7 Ro5", "   exceptions among them)", "• ESOL solubility model:", "   applicability domain"], "1")
box(xs[1], Y, W, H, "LOCO benchmark", ["• 35 drugs, 1652 ZINC250k", "   decoys (up to 50 per drug)", "• Random split vs whole class", "   held out", "• BEDROC20, EF5, bootstrap,", "   Wilcoxon with BH"], "2")
box(xs[2], Y, W, H, "NP retrieval", ["• 259 docking-positive NPs,", "   3108 COCONUT decoys", "• Original and aromaticity-", "   matched decoys", "• Property-only baselines;", "   multi-target recall (4C)"], "3")
box(xs[3], Y, W, H, "Notation control", ["• Canonicalize all SMILES", "• No-query classifier:", "   CV AUC, positives vs decoys", "• Re-embed ChemBERTa-2"], "4", edge="#5878a4", fill="#eef2f9")
box(xs[4], Y, W, H, "Prospective test", ["• PPARG: 50 similar + 50", "   matched controls + 3 refs", "• Vina 1.2.5, 3U9Q chain A", "• Plan locked before the", "   arm key was opened"], "5", edge="#98a4b8", fill="#f4f5f8")
box(xs[5], Y, W, H, "Measured activities", ["• 9 targets; NPs with measured", "   IC50/Ki/Kd/EC50 <= 10 uM:", "   454 positives, 565 measured", "   inactives, 5488 matched decoys", "• Queries: the 35 drugs, or 50", "   potent ligands of the target", "• 14 methods; SMILES notation", "   (raw vs canonical vs random)"], "6", edge="#1b6a9c", fill="#eaf3f9")
fig.savefig("figures/fig1_workflow_v2.png", dpi=300); fig.savefig("figures/fig1_workflow_v2.pdf")
