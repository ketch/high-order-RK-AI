"""Check Stepanov (2025), (5.10), and draw the rows b^T A^k in exact arithmetic.

Run python3 -B docs/tools/draw_stepanov.py with mpmath installed.
"""
from fractions import Fraction
from math import factorial
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from verify_stepanov15 import K0, K1, SQRT7, k_add, k_mul, k_scale, load, sum_k  # noqa: E402

OUT = ROOT / "docs/assets/figures/stepanov.svg"


def support():
    c, b, A, *_ = load(ROOT / "data/stepanov15_order10.txt")
    rows = [b]
    for _ in range(9):
        rows.append([sum_k(k_mul(x, y) for x, y in zip(rows[-1], col))
                     for col in zip(*A)])
    # Use one-based stage numbers as in the paper.
    filled = [{i for i, entry in enumerate(row, 1) if entry != K0} for row in rows]
    opening = set(range(2, 7))
    assert set(range(1, 16)) - set.union(*filled[:5]) == opening
    assert filled[5] & opening == {4, 5, 6}
    assert {7, 8}.isdisjoint(filled[0]) and {7, 8} <= filled[2]

    # Check the six grouped weights against the Lobatto rule in §5.
    # Interior weights are (14 ± sqrt(7))/60 and endpoint weights are 1/30.
    end = k_scale(K1, Fraction(1, 30))
    outer, inner = (k_scale(k_add(k_scale(K1, 14), k_scale(SQRT7, sign)), Fraction(1, 60))
                    for sign in (-1, 1))
    groups = [(1,), (9, 10), (11, 12), (7, 13), (8, 14), (15,)]
    assert len({c[group[0] - 1] for group in groups}) == 6
    for group, weight in zip(groups, (end, outer, inner, inner, outer, end)):
        theta = c[group[0] - 1]
        assert all(c[i-1] == theta for i in group)
        factor = k_add(K1, k_scale(theta, -1))
        for k, row in enumerate(rows[:5]):
            actual = sum_k(row[i-1] for i in group)
            assert actual == k_scale(weight, Fraction(1, factorial(k))), (group, k)
            weight = k_mul(weight, factor)
    return filled


def draw(filled):
    # Each row has 15 columns of width 50, with a gap between cells.
    cells, ticks = [], []
    for i in range(15):
        ticks.append(f'<text x="{50*i+25}" y="-15">{i+1}</text>')
    for j, row in enumerate(filled):
        ticks.append(f'<text x="-24" y="{30*j+22}">{j+1}</text>')
        for stage in sorted(row):
            cells.append(f'M{50*(stage-1)+1} {30*j+1}h48v28h-48Z')
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 405" role="img" aria-labelledby="title desc">
<title id="title">Repeated integration weights in Stepanov’s order-10 method</title>
<desc id="desc">Blue marks exact nonzero entries. Stages 2 through 6 have zero weight in the first five rows. In row 6 the weights of stages 4, 5 and 6 become nonzero.</desc>
<rect width="880" height="405" fill="white"/>
<g transform="translate(86 51)" fill="#122f50" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="20">
  <rect width="750" height="300" fill="#f5f7fa" stroke="#b6c3cf"/>
  <path fill="#1b64ad" d="{''.join(cells)}"/>
  <rect x="50" width="250" height="150" fill="#fff0d7" stroke="#b96516" stroke-width="1.8"/>
  <g fill="#87430a">
    <text x="175" y="70" font-size="26" font-weight="bold">5 zero columns</text>
    <text x="175" y="101" font-size="21">Rows 1–5</text>
  </g>
  {''.join(ticks)}
  <text transform="translate(-56 150) rotate(-90)" font-size="22">Row</text>
  <text x="375" y="337" font-size="22">Stage</text>
</g>
</svg>
"""


if __name__ == "__main__":
    OUT.write_text(draw(support()), encoding="utf-8")
