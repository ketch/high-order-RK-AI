"""Checker B driver: python3 run.py CASES   (CASES: comma list of A, B1, B2, or 'setup').
Runs p4b.gp (PARI/GP through cypari2) in the folder of this script."""
import sys, os, time, cypari2
pari = cypari2.Pari()
pari.allocatemem(64 * 10**6, 8 * 10**9, silent=True)
here = os.path.dirname(os.path.abspath(__file__))
pari('setrand(20261213)')
pari('read("%s")' % os.path.join(here, 'p4b.gp'))
t0 = time.time()
pari('setupL()'); pari('setupP4()'); pari('chkPX()')
print('T24 =', pari('T24'))
print('setup: %.1f s' % (time.time() - t0), flush=True)
total = 0
for case in sys.argv[1].split(','):
    t = time.time()
    if case == 'A':
        n = pari('runcase("A\'", caseA(), w -> planeA(w))')
    elif case == 'B1':
        n = pari('runcase("B1", caseB1(), m -> planeB([wst, B1Sa + m*B1Sb]))')
    elif case == 'B2':
        n = pari('runcase("B2", caseB2(), n -> planeB([wst, subst(B2u, pv, n)]))')
    elif case == 'setup':
        continue
    else:
        raise SystemExit('unknown case ' + case)
    total += int(n)
    print('%s done in %.1f s' % (case, time.time() - t), flush=True)
print('points in the cases run:', total)
# absolute-field variant for the component of degree 4 of B2 (same tests; PARI arithmetic in one polmod)
if len(sys.argv) > 2 and sys.argv[2] == 'B2abs':
    t = time.time()
    pari('G2 = caseB2(); F2 = nffactor(T24, G2); i4 = 0; for (a = 1, matsize(F2)[1], if (poldegree(F2[a, 1], pv) == 4, i4 = a)); if (!i4, error("no factor of degree 4"))')
    pari('runabs("B2 (absolute field)", G2, i4, (n, mp) -> mapu(B2u, n, mp))')
    print('B2abs done in %.1f s' % (time.time() - t), flush=True)
