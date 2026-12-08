"""Common look of the graphics (colors and fonts as in figures/stage_bounds.py) and saving."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

from rkstruct import HERE

INK, MUTED, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE, AQUA, PALE = "#257de0", "#f47230", "#00b894", "#d5d5d5"
RAMP = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]
BLUES = LinearSegmentedColormap.from_list("blues", RAMP)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "svg.hashsalt": "structure",
                     "axes.edgecolor": AXIS, "text.color": INK, "axes.labelcolor": INK, "axes.titlesize": 11.5,
                     "axes.titlelocation": "left", "xtick.color": MUTED, "ytick.color": MUTED,
                     "figure.facecolor": "white", "legend.frameon": False})


def clean(ax, grid=True):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=0)
    if grid:
        ax.grid(color=GRID, linewidth=1)
        ax.set_axisbelow(True)


def title(fig, text, sub=None, x=0.01):
    """Title and one or more explanatory lines, above the axes."""
    h = fig.get_figheight()
    fig.text(x, 1 - 0.12 / h, text, fontsize=14, va="top", ha="left")
    if sub:
        fig.text(x, 1 - 0.45 / h, sub, fontsize=10.5, va="top", ha="left", color=MUTED, linespacing=1.35)


def save(fig, name):
    fig.savefig(HERE / f"{name}.svg", metadata={"Date": None, "Creator": None})
    fig.savefig(HERE / f"{name}.png", dpi=150)
    plt.close(fig)
    print("wrote", name)
