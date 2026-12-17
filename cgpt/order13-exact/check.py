"""Rerun the 17-variable order proof and identify its root in the seven-variable box."""
from fractions import Fraction
from pathlib import Path
import runpy
import sys

from reduction import FULL, NAMES, build

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CERT = ROOT/'realization/checks/order13_nonlinear'
ARCHIVE = ROOT/'search/solutions/s22_p13_realization_first.txt'


def bounds(value, scale):
    return (Fraction(value.m-value.r, scale), Fraction(value.m+value.r, scale))


def main():
    sys.path.insert(0, str(CERT))
    sys.argv = [str(CERT/'certify.py'), str(ARCHIVE)]
    full = runpy.run_path(sys.argv[0], run_name='__main__')
    assert len(full['NZ']) == 271 and sum(full['tot']) == 20299
    scale = full['ONE']
    boxes = dict(zip(FULL, (bounds(x, scale) for x in full['X'])))
    original = dict(zip(FULL, full['X']))
    eqs, params, _, _, _ = build(full['halves'], [original[n] for n in NAMES], True)
    # Run the rational reconstruction itself on the original box, including
    # divisions skipped by the expression compiler when a numerator is zero.
    assert all(e.has0() for e in eqs)
    assert all(not v.disjoint(x) for v,x in zip(params,full['X']))
    print('All rational reconstruction pivots pass on the original root enclosure.')
    for i in range(22):
        for j in range(i):
            boxes[f'a{i+1}_{j+1}'] = bounds(full['At'][i][j], scale)
        boxes[f'b{i+1}'] = bounds(full['bt'][i], scale)
        boxes[f'c{i+1}'] = bounds(full['nodes'][i], scale)
    # Save the old intervals as exact fractions before changing arithmetic precision.
    from verify import Circuit, isolate, coefficients, ball
    circuit = Circuit(HERE/'rk13_22_exact.txt')
    for name, (lo,hi) in circuit.roots.items():
        x,y = boxes[name]
        assert lo < x <= y < hi, name
    print('All seven projections of the original certified root are strictly inside the stated box.')
    root = isolate(circuit, 110)
    out, _ = coefficients(circuit, root, 110)
    for name, (lo, hi) in boxes.items():
        x, y = bounds(out[name], ball.ONE)
        assert x <= hi and lo <= y, name
    print('The two certified enclosures overlap for all 17 parameters, 22 nodes, and 253 coefficients.')
    for line in ARCHIVE.read_text().splitlines():
        words = line.split()
        if words[0] in ('a','b'):
            name = words[0]+'_'.join(words[1:-1])
            value = Fraction(words[-1])
            lo, hi = bounds(out[name], ball.ONE)
            assert max(abs(lo-value),abs(hi-value)) < Fraction(1,10**104), name
    print('Every coefficient lies within 1e-104 of the archived tableau.')


if __name__ == '__main__':
    main()
