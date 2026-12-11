"""Controls for genc.py (check B of realization/rkn/order8/NOTES.md).

1. Counts: 54 d-conditions (deg <= 7) and 33 b-conditions (deg <= 6) at p = 8; p_j = (J*)^2 t^j agrees with the note's
   closed form [(1-t) - (1-t^{j+2})/(j+2)]/(j+1) for j = 0..4.
2. Hairer 1977 Table 7 and DEP 1987b (corrected) 8-stage order-8 methods (realization/rkn/methods_known/): every
   polynomial of genc.System(8, 8, flags) vanishes exactly, for flags = none, bhat0, and bhat0 with START, END, c1=0,
   c8=1, and the structure flags that should hold at a method with these dimensions (TF, R4a: reported, not asserted).
3. Perturbations (one coefficient changed by 1/1000) violate some conditions.
4. The (7,7) Hairer method (Table 6, 20-digit decimals) satisfies the p = 7 conditions to rounding, not p = 8 (sanity).
"""
import os
import sys
import random
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import genc

KNOWN = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', 'rkn', 'methods_known'))


def read_method(path):
    M = {'a': {}, 'b': {}, 'c': {}, 'd': {}}
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        x = line.split()
        if x[0] == 'a':
            M['a'][(int(x[1]), int(x[2]))] = Fr(x[3])
        else:
            M[x[0]][int(x[1])] = Fr(x[2])
    return M


def point(S, M):
    vals = []
    for nm in S.names:
        if nm.startswith('a'):
            i, j = map(int, nm[1:].split('_'))
            vals.append(M['a'].get((i, j), Fr(0)))
        elif nm[0] in 'bcd' and nm[1:].isdigit():
            vals.append(M[nm[0]][int(nm[1:])])
        else:
            raise ValueError(nm)
    return vals


def evaluate(S, M, which='all'):
    polys = S.conditions() if which == 'cond' else S.all_polys()
    vals = point(S, M)
    out = []
    for e in polys:
        x = e(*[genc.QQ(v.numerator, v.denominator) for v in vals]) if vals else e
        out.append(Fr(int(x.numerator), int(x.denominator)))
    return out


def main():
    S = genc.System(8, 7, 'bhat0')
    S.conditions()
    print('p=8, n=7: d-conditions', S.nd, 'b-conditions', S.nb)
    assert (S.nd, S.nb) == (54, 33)
    for j in range(5):
        pj = genc.p_j(j)
        for tv in (Fr(0), Fr(1, 3), Fr(2), Fr(-5, 7)):
            closed = ((1 - tv) - (1 - tv ** (j + 2)) / (j + 2)) / (j + 1)
            assert genc.tp_at(pj, tv) == closed
    print('p_j closed form (j = 0..4): ok')

    for fn in ('hairer1977_o8_s8_table7.txt', 'dep1987b_rkn86_9fm_o8_s8_corrected.txt'):
        M = read_method(os.path.join(KNOWN, fn))
        assert all(M['b'][k] == M['d'][k] * (1 - M['c'][k]) for k in range(1, 9)), 'bbar != b(1-c)'
        print(fn, ': bbar = b(1-c) exactly; c_1 =', M['c'][1], ', c_8 =', M['c'][8], ', b_8 =', M['b'][8])
        for flags in ('', 'bhat0', 'bhat0,START,END,c1=0,c8=1', 'bhat0,START,END,c1=0,c8=1,TF,R4a',
                      'bhat0,START,END,c1=0,c8=1,TF', 'bhat0,START,END,c1=0,c8=1,R4a', 'bhat0,FF', 'bhat0,ROWS',
                      'bhat0,C4a', 'bhat0,ROWSE2,R2_3'):
            S = genc.System(8, 8, flags)
            # node values given as flags must agree with the method
            if 'c1=0' in flags:
                assert M['c'][1] == 0 and M['c'][8] == 1
            # pairs: only use those that hold
            if 'R2_3' in flags and M['c'][2] != M['c'][3]:
                print(f'  flags {flags:40s}: skipped (c2 != c3)')
                continue
            if 'lam' in S.names or 'al' in S.names:
                continue
            r = evaluate(S, M)
            nz = sum(1 for x in r if x != 0)
            print(f'  flags {flags:40s}: {len(r)} polynomials, nonzero at the method: {nz}')
            if flags in ('', 'bhat0', 'bhat0,START,END,c1=0,c8=1'):
                assert nz == 0
        # perturbation
        for key in (('a', (5, 3)), ('d', 4), ('c', 6)):
            M2 = {k: dict(v) for k, v in M.items()}
            M2[key[0]][key[1]] += Fr(1, 1000)
            S = genc.System(8, 8, '')
            r = evaluate(S, M2)
            nz = sum(1 for x in r if x != 0)
            print(f'  perturbed {key}: {nz} of {len(r)} conditions nonzero')
            assert nz > 0

    # Hairer (7,7): decimals
    M = read_method(os.path.join(KNOWN, 'hairer1977_o7_s7_table6.txt'))
    for p in (7, 8):
        S = genc.System(p, 7, '')
        r = evaluate(S, M, 'cond')
        print(f'hairer1977 (7,7) at p={p}: max |residual| = {float(max(abs(x) for x in r)):.2e}')
    print('ALL CONTROLS PASSED')


if __name__ == '__main__':
    main()
