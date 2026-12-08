"""Look of the final figures: colors and fonts of ../style.py, width 10 inches, saving as SVG and PNG in this folder."""
import common  # noqa: F401  (sets the path)
from common import HERE
from style import AXIS, BLUE, GRID, INK, MUTED, ORANGE, PALE, clean, plt  # noqa: F401

plt.rcParams.update({"font.size": 11.5, "axes.titlesize": 12.5, "axes.labelsize": 12})


def head(fig, title, sub):
    h = fig.get_figheight()
    fig.text(0.01, 1 - 0.1 / h, title, fontsize=15, va="top")
    fig.text(0.01, 1 - 0.46 / h, sub, fontsize=11.5, va="top", color=MUTED, linespacing=1.35)


def save(fig, name):
    fig.savefig(HERE / f"{name}.svg", metadata={"Date": None, "Creator": None})
    fig.savefig(HERE / f"{name}.png", dpi=160)
    plt.close(fig)
    print("wrote", name, (HERE / f"{name}.svg").stat().st_size // 1000, "KB")
