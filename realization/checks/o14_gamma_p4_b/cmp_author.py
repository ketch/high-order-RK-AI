"""Checker B, final cross-check: compare the author's parameter polynomials (polys.pkl written by the author's
p4run.py exact none polys.pkl) with this checker's, through their norms to Q (A': w = c_12 and B2: nu are
intrinsic, so the norms must agree up to a constant factor; B1's mu depends on a normalization).
python3 cmp_author.py polys.pkl NORMDIR"""
import sys, os, pickle, cypari2
from fractions import Fraction
pari = cypari2.Pari(); pari.allocatemem(64 * 10**6, 4 * 10**9, silent=True)
D = pickle.load(open(sys.argv[1], 'rb'))
for case, P in D.items():
    terms = []
    for i, el in enumerate(P):
        for j, cs in enumerate(el):
            if cs is None: continue
            for k, c in enumerate(cs):
                c = Fraction(c)
                if c: terms.append('(%d/%d)*yy^%d*YY^%d*xx^%d' % (c.numerator, c.denominator, k, j, i))
    F = pari('my(F = ' + '+'.join(terms) + '); F')
    N = pari.polresultant(pari('8*yy^4-48*yy^3+109*yy^2-105*yy+35'),
                          pari.polresultant(pari('1-27*YY+225*YY^2-825*YY^3+1485*YY^4-1287*YY^5+429*YY^6'), F, pari('YY')), pari('yy'))
    N = N / pari.content(N)
    if pari.pollead(N) < 0: N = -N
    fn = os.path.join(sys.argv[2], 'norm_%s.txt' % case.replace("'", ''))
    mine = [pari(l) for l in open(fn).read().split()] if os.path.exists(fn) else None
    same = mine is not None and list(pari.Vecrev(N)) == mine
    print(case, 'author: norm degree', pari.poldegree(N), '| factors', pari('my(F = factor(%s)); vector(matsize(F)[1], a, [poldegree(F[a,1]), F[a,2]])' % N),
          '| identical to checker B\'s norm (primitive, positive lead):', same, flush=True)
