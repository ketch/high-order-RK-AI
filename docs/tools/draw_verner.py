"""Draw b^T A^(j-1), modulo 1,000,003, for the rational order-100 method.

Run from the project root with NumPy and python-flint installed:
    python3 -B cgpt/order50/predictor.py /tmp/seed.json
    python3 -B cgpt/order100/construct.py /tmp/seed.json --output /tmp/tableau.mod
    python3 -B docs/tools/draw_verner.py /tmp/tableau.mod
"""
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

MOD = 1_000_003
SIZE = 769
DIGEST = "fa89378e7e19acf0287711eaab6cc408365843ab68514395ff47aaca23c40640"
OUT = Path(__file__).resolve().parents[1] / "assets/figures/verner.svg"


def support(path):
    """Use the same finite-field replay as cgpt/order100/run.sh."""
    data = path.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Expected the verified rational order-100 method modulo 1,000,003")
    A = np.zeros((SIZE, SIZE), dtype=np.int64)
    b = np.zeros(SIZE, dtype=np.int64)
    for line in data.splitlines():
        entry = line.split()
        if entry[0] == b"a":
            i, j, value = map(int, entry[1:])
            A[i-1, j-1] = value
        elif entry[0] == b"b":
            i, value = map(int, entry[1:])
            b[i-1] = value

    # SIZE * (MOD-1)^2 fits in a signed 64-bit accumulator.
    rows = [b]
    for _ in range(99):
        rows.append((rows[-1] @ A) % MOD)
    filled = np.asarray(rows) != 0
    assert np.array_equal(np.flatnonzero(~filled[:51].any(axis=0)), np.arange(1, 370))
    assert filled[51, 1:370].sum() == 251
    return filled


def draw(filled):
    # Column i has left edge i-1. Each row occupies three SVG units.
    bands = []
    for j, row in enumerate(filled):
        edges = np.flatnonzero(np.diff(np.r_[0, row, 0]))
        for left, right in edges.reshape(-1, 2):
            bands.append(f"M{left} {3*j}h{right-left}v3H{left}Z")
    return f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 880 405" role="img" aria-labelledby="title desc">
<title id="title">Repeated integration weights at order 100</title>
<desc id="desc">Blue shows nonzero weights modulo 1,000,003. Stages 2 to 370 have zero weight in all of the first 51 rows. In row 52, 251 of these columns become nonzero.</desc>
<rect width="880" height="405" fill="white"/>
<g transform="translate(68 51)" fill="#122f50" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="19">
  <rect width="769" height="300" fill="#f5f7fa" stroke="#b6c3cf"/>
  <rect x="1" width="369" height="153" fill="#fff0d7"/>
  <path fill="#1b64ad" shape-rendering="crispEdges" d="{''.join(bands)}"/>
  <path fill="none" stroke="#b96516" stroke-width="1.8" d="M2 153H370V0M47 26H324M47 21V31M324 21V31"/>
  <g fill="#87430a">
    <text x="185" y="72" font-size="26" font-weight="bold">369 zero columns</text>
    <text x="185" y="103" font-size="21">Rows 1–51</text>
  </g>
  <g fill="none" stroke="#8395a7" stroke-width="1.2">
    <path d="M0 0V-8M370 0V-8M769 0V-8M0 0H-8M0 153H-8M0 300H-8"/>
    <path d="M509 154.5H573"/>
  </g>
  <text x="0" y="-17">1</text><text x="370" y="-17">371</text><text x="769" y="-17">769</text>
  <text x="-28" y="7">1</text><text x="-28" y="160">52</text><text x="-28" y="303">100</text>
  <text x="584" y="151" text-anchor="start" font-weight="bold">Row 52</text>
  <text x="584" y="178" text-anchor="start">251 new weights</text>
  <text x="385" y="337" font-size="22">Stage</text>
</g>
</svg>
"""


if __name__ == "__main__":
    OUT.write_text(draw(support(Path(sys.argv[1]))), encoding="utf-8")
