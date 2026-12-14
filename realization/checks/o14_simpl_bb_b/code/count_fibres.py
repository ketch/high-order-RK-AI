"""Count accepted rational fibres in the exact-verifier range outputs (check B, own code).

Each file STATE-LO-HI.out must contain exactly one line 'exact fibre range LO HI good N geometric
zeros Z' with Z = N * sheets, 'skipped x/y' lines, and a 'seconds' line; N + (number of skipped)
must equal HI - LO.  Ranges must tile [0, max) without gaps or overlaps.
Usage: python3 count_fibres.py DIR STATE SHEETS
"""
import os
import re
import sys

d, state, sheets = sys.argv[1], sys.argv[2], int(sys.argv[3])
pat = re.compile(r'^' + re.escape(state) + r'-(\d+)-(\d+)\.out$')
ranges = []
good = zeros = 0
skipped = []
for fn in os.listdir(d):
    m = pat.match(fn)
    if not m:
        continue
    lo, hi = int(m.group(1)), int(m.group(2))
    lines = open(os.path.join(d, fn)).read().splitlines()
    hdr = [l for l in lines if l.startswith('exact fibre range')]
    assert len(hdr) == 1, fn
    f = hdr[0].split()
    assert (int(f[3]), int(f[4])) == (lo, hi), fn
    g, z = int(f[6]), int(f[9])
    assert z == g * sheets, fn
    sk = [l.split()[1] for l in lines if l.startswith('skipped')]
    assert g + len(sk) == hi - lo, (fn, g, len(sk))
    assert any(l.startswith('seconds') for l in lines), fn
    other = [l for l in lines if not (l.startswith('exact fibre range') or l.startswith('skipped')
                                      or l.startswith('seconds'))]
    assert not other, (fn, other)
    ranges.append((lo, hi))
    good += g
    zeros += z
    skipped += sk
ranges.sort()
assert ranges[0][0] == 0
for (l1, h1), (l2, h2) in zip(ranges, ranges[1:]):
    assert h1 == l2, ('gap or overlap', h1, l2)
print(f'{state}: {len(ranges)} range files tiling [0, {ranges[-1][1]}); accepted fibres {good}; '
      f'geometric zeros {zeros} (= {sheets} x {good}); skipped {len(skipped)}: {skipped}')
