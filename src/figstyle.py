"""Shared look for the manuscript figures (Figs 1-5): palette, font, row bands."""
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.transforms import blended_transform_factory as btf
from matplotlib.patches import Rectangle

INK, MUTE = "#1f2933", "#5b6675"
BLUE, BLUE_L = "#1b6a9c", "#9cc3d8"
RED, RED_L = "#d1495b", "#eab3bb"
GOLD = "#e5a63c"
BAND, AXIS, GRID = "#f4f6fb", "#c3c9d4", "#e8ebf1"

def setup():
    names = {f.name for f in fm.fontManager.ttflist}
    plt.rcParams.update({"font.family": "Inter" if "Inter" in names else "DejaVu Sans",
                         "axes.edgecolor": AXIS, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": MUTE, "ytick.color": MUTE, "axes.unicode_minus": True})

def band(ax, y, x0=-0.5, x1=1.0, h=1.0, color=BAND):
    """Row band: x in axes fraction (may extend outside the axes), y in data units."""
    ax.add_patch(Rectangle((x0, y - h / 2), x1 - x0, h, transform=btf(ax.transAxes, ax.transData),
                           facecolor=color, edgecolor="none", zorder=0, clip_on=False))

def clean(ax, left=False):
    for s in ("top", "right") + (() if left else ("left",)):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0); ax.tick_params(axis="x", length=3, width=0.8, color=AXIS)
