"""Convert D. K. Zhang's exact export of his real DIRK of order 10 with 11 stages to the tower layout of spancheck.py.

Source (read only): realization/moderate/dirk/data/zhang_dirk10_11.json (the file check A of erk_dirk_map used;
realization/checks/erk_dirk_map_a/exact_cat.py). The entries lie in the tower
R = Q[k, r8, r9] / (m_k(k), m_8(r8; k), m_9(r9; k, r8)), degrees 3, 3, 2, each level monic over the previous one;
an entry is stored as nested coordinate lists e[c][b][a] (coefficient of k^a r8^b r9^c, rationals [num, den]).
The conversion is a transcription: 'var k ...', 'var r8 ...', 'var r9 ...' and one polynomial expression per entry.

Checks made here: the bracket polynomials change sign on the file's open decimal brackets (real roots k*, r8*, r9*,
found by bisection at 200 digits), and the transcribed tableau evaluated at (k*, r8*, r9*) agrees with the 120-digit
tableau realization/erk_dirk_map/methods/zhang_dirk_s11_p10_exact120.txt (numerical identification of the real
method, [N]). The order verdict of spancheck.py in R holds at every point of the tower when no zero divisor is met,
in particular at (k*, r8*, r9*).
usage: python3 zhang_tower.py OUTFILE   (refuses to overwrite)
"""
import json
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from tabio import read_tableau, poly_str  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, *(['..'] * 5)))
SRC = os.path.join(ROOT, 'realization/moderate/dirk/data/zhang_dirk10_11.json')
DEC = os.path.join(ROOT, 'realization/erk_dirk_map/methods/zhang_dirk_s11_p10_exact120.txt')
NAMES = ['k', 'r8', 'r9']


def q(t):
    return F(int(t[0]), int(t[1]))


def entry_pd(e):
    """e[c][b][a] -> {(a, b, c): Fraction}"""
    pd = {}
    for c, eb in enumerate(e):
        for b, ea in enumerate(eb):
            for a, t in enumerate(ea):
                v = q(t)
                if v:
                    pd[(a, b, c)] = v
    return pd


def main(out):
    d = json.load(open(SRC))
    mk = {(a, 0, 0): q(t) for a, t in enumerate(d['mod_k']) if q(t)}
    m8 = {}
    for b, co in enumerate(d['mod_r8']):
        for a, t in enumerate(co):
            if q(t):
                m8[(a, b, 0)] = q(t)
    m9 = {}
    for c, co in enumerate(d['mod_r9']):
        for b, co2 in enumerate(co):
            for a, t in enumerate(co2):
                if q(t):
                    m9[(a, b, c)] = q(t)
    s = len(d['weights'])
    A = {}
    for i in range(s):
        for j in range(i + 1):
            pd = entry_pd(d['matrix_lower_triangular'][i][j])
            if pd:
                A[(i, j)] = pd
    b = [entry_pd(x) for x in d['weights']]

    # real point and numerical identification
    import mpmath as mp
    mp.mp.dps = 200
    br = d['real_roots_open_decimal_brackets']

    def ev(pd, pt):
        r = mp.mpf(0)
        for e, c in pd.items():
            t = mp.mpf(c.numerator) / c.denominator
            for x, k in zip(pt, e):
                t *= x ** k
            r += t
        return r

    def bisect(f, lo, hi):
        lo, hi = mp.mpf(lo), mp.mpf(hi)
        flo, fhi = f(lo), f(hi)
        if not flo * fhi < 0:
            raise SystemExit('error: no sign change in bracket')
        for _ in range(800):
            mid = (lo + hi) / 2
            fm = f(mid)
            if fm == 0:
                return mid
            if (fm < 0) == (flo < 0):
                lo, flo = mid, fm
            else:
                hi = mid
        return (lo + hi) / 2
    kst = bisect(lambda x: ev(mk, (x, 0, 0)), *br['k'])
    r8st = bisect(lambda x: ev(m8, (kst, x, 0)), *br['r8'])
    r9st = bisect(lambda x: ev(m9, (kst, r8st, x)), *br['r9'])
    pt = (kst, r8st, r9st)
    T = read_tableau(DEC)
    worst = mp.mpf(0)
    for i in range(s):
        for j in range(s):
            ex = ev(A[(i, j)], pt) if (i, j) in A else mp.mpf(0)
            dc = T.A[i][j][0] if T.A[i][j] else F(0)
            worst = max(worst, abs(ex - mp.mpf(dc.numerator) / dc.denominator))
        dc = T.b[i][0] if T.b[i] else F(0)
        worst = max(worst, abs(ev(b[i], pt) - mp.mpf(dc.numerator) / dc.denominator))
    print('k* = %s, r8* = %s, r9* = %s' % tuple(mp.nstr(x, 20) for x in pt))
    print('max |entry(k*, r8*, r9*) - 120-digit decimal| = %s' % mp.nstr(worst, 3))
    if not worst < mp.mpf(10) ** -110:
        raise SystemExit('error: the transcribed tableau differs from the 120-digit tableau by %s' % mp.nstr(worst, 3))
    with open(out, 'x') as f:
        f.write("# D. K. Zhang's real DIRK, order 10, 11 stages, exact. Transcribed by realization/checks/tools/spancheck/"
                "convert/zhang_tower.py\n# from realization/moderate/dirk/data/zhang_dirk10_11.json "
                "(tower Q[k, r8, r9], degrees 3, 3, 2).\n")
        f.write('# real point: k* = %s, r8* = %s, r9* = %s (roots in the file\'s brackets)\n' % tuple(
            mp.nstr(x, 25) for x in pt))
        f.write('# at the real point the entries agree with realization/erk_dirk_map/methods/'
                'zhang_dirk_s11_p10_exact120.txt to %s [N]\n' % mp.nstr(worst, 2))
        f.write('var k %s\n' % poly_str(mk, NAMES))
        f.write('var r8 %s\n' % poly_str(m8, NAMES))
        f.write('var r9 %s\n' % poly_str(m9, NAMES))
        for (i, j), pd in sorted(A.items()):
            f.write('a %d %d %s\n' % (i + 1, j + 1, poly_str(pd, NAMES)))
        for i in range(s):
            if b[i]:
                f.write('b %d %s\n' % (i + 1, poly_str(b[i], NAMES)))
    print('written', out)


if __name__ == '__main__':
    main(sys.argv[1])
