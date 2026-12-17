"""Draws assets/figures/caterpillars.svg, the figure of rooted caterpillars on the page Lower bounds.

A rooted tree is a caterpillar if every vertex has at most one child that is not a leaf. Below each tree: its elementary differential. The examples are built from
their words w (the condition b^T w(A, C) 1): reading w from the left, starting at the root, C attaches a leaf to the
current vertex and A attaches a child and moves to it. Run from the repository root: python3 docs/tools/draw_caterpillars.py
"""
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "assets" / "figures" / "caterpillars.svg"
MATH = 'font-family="Times New Roman, STIX Two Text, serif" letter-spacing="0.5"'
BLUE, ORANGE, INK, MUTED = "#257de0", "#e8641e", "#191919", "#5f5f5f"


def from_word(word):
    root = []
    cur = root
    for ch in word:
        new = []
        cur.append(new)
        if ch == "A":
            cur = new
        elif ch != "C":
            raise ValueError(word)
    return root


def bad(t):
    """Vertices with two or more children that are not leaves."""
    return sum(1 for c in t if c) >= 2


def is_caterpillar(t):
    return not bad(t) and all(is_caterpillar(c) for c in t)


def layout(t, x0=0.0, depth=0, out=None):
    """Tidy layout: leaves at consecutive x, a parent at the mean of its children. Returns (nodes, width)."""
    out = [] if out is None else out
    if not t:
        out.append((t, x0, depth, None))
        return out, 1, x0
    xs, w = [], 0
    idx = len(out)
    out.append(None)
    for c in t:
        out, cw, cx = layout(c, x0 + w, depth + 1, out)
        xs.append(cx)
        w += cw
    x = sum(xs) / len(xs)
    out[idx] = (t, x, depth, xs)
    return out, w, x


def F(t):
    """Elementary differential for y' = f(y): F(leaf) = f, F([t1, ..., tm]) = f^(m)(F(t1), ..., F(tm))."""
    if not t:
        return "f"
    args = sorted((F(c) for c in t), key=lambda a: (len(a), a))
    d = "f" + {1: "′", 2: "″", 3: "‴"}.get(len(t), f"⁽{sup(len(t))}⁾")
    return d + args[0] if len(args) == 1 else d + "(" + ",\u2009".join(args) + ")"


def sup(n):
    return "" if n == 1 else str(n).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))


def compact(word):
    out, i = "", 0
    while i < len(word):
        j = i
        while j < len(word) and word[j] == word[i]:
            j += 1
        out += word[i] + sup(j - i)
        i = j
    return out


def tree_svg(t, cx, base_y, dx=24, dy=34):
    nodes, w, _ = layout(t)
    shift = cx - (w - 1) * dx / 2
    edges, dots = [], []

    def pos(x, d):
        return shift + x * dx, base_y - d * dy

    for node, x, d, xs in nodes:
        px, py = pos(x, d)
        for cxx in xs or []:
            qx, qy = pos(cxx, d + 1)
            edges.append(f'<line x1="{px:.1f}" y1="{py:.1f}" x2="{qx:.1f}" y2="{qy:.1f}"/>')
    for node, x, d, xs in nodes:
        px, py = pos(x, d)
        if not node:
            dots.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="5.5" fill="#fff" stroke="{BLUE}" stroke-width="2"/>')
        else:
            col = ORANGE if bad(node) else BLUE
            dots.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="6.5" fill="{col}" stroke="#fff" stroke-width="2"/>')
    return f'<g stroke="{MUTED}" stroke-width="2">' + "".join(edges) + "</g>" + "".join(dots)


def main():
    examples = ["CCC", "AAA", "CAC", "CCACACC"]
    non = [
        ([[[]], [[]]], "at the root"),
        ([[[[]], [[]]]], "above the root"),
        ([[], [[], [[], []], [[]]]], "above the root"),
        ([[[], []], [[]], []], "at the root"),
    ]
    for w in examples:
        if not is_caterpillar(from_word(w)):
            raise SystemExit(f"{w} does not give a caterpillar")
    for t, _ in non:
        if is_caterpillar(t):
            raise SystemExit(f"{t} is a caterpillar")
    W, panel = 760, 190
    row1, row2 = 160, 384  # base lines (roots) of the two rows
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} 450" width="{W}" height="450" '
             f'font-family="-apple-system, BlinkMacSystemFont, Segoe UI, Roboto, Helvetica Neue, Arial, sans-serif" '
             f'role="img" aria-label="Examples of rooted caterpillars and of rooted trees that are not caterpillars">',
             f'<rect width="{W}" height="450" fill="#fff"/>',
             f'<text x="12" y="26" font-size="16" fill="{INK}"><tspan font-weight="600">Rooted caterpillars.</tspan> '
             f'The vertices with children (filled) form a path that starts at the root.</text>',
             f'<text x="12" y="250" font-size="16" fill="{INK}"><tspan font-weight="600">Not caterpillars.</tspan> '
             f'The <tspan fill="{ORANGE}" font-weight="600">orange</tspan> vertex has two children that are not leaves.</text>']
    for i, w in enumerate(examples):
        cx = panel / 2 + i * panel
        t = from_word(w)
        parts.append(tree_svg(t, cx, row1))
        parts.append(f'<text x="{cx}" y="{row1 + 30}" font-size="15" text-anchor="middle" fill="{INK}">'
                     f'w = {compact(w)}</text>')
        parts.append(f'<text x="{cx}" y="{row1 + 52}" font-size="17" text-anchor="middle" fill="{INK}" {MATH}>'
                     f'{F(t)}</text>')
    for i, (t, why) in enumerate(non):
        cx = panel / 2 + i * panel
        parts.append(tree_svg(t, cx, row2))
        parts.append(f'<text x="{cx}" y="{row2 + 30}" font-size="15" text-anchor="middle" fill="{INK}">{why}</text>')
        parts.append(f'<text x="{cx}" y="{row2 + 52}" font-size="17" text-anchor="middle" fill="{INK}" {MATH}>'
                     f'{F(t)}</text>')
    parts.append("</svg>\n")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(parts))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
