"""Checker B: norms to Q of the parameter polynomials (A': w = c_12; B1: mu, own normalization; B2: nu = c_11 = c_12),
their factorizations over Q, and the norm polynomials written to OUTDIR/norm_<case>.txt (one integer coefficient
per line, constant term first, primitive and positive leading coefficient) for comparison with the author's.
python3 norms_b.py OUTDIR"""
import sys, os, cypari2
pari = cypari2.Pari(); pari.allocatemem(64 * 10**6, 4 * 10**9, silent=True)
here = os.path.dirname(os.path.abspath(__file__)); out = sys.argv[1]
pari('read("%s")' % os.path.join(here, 'p4b.gp')); pari('setupL()'); pari('setupP4()')
for case, cmd in [('A', 'caseA()'), ('B1', 'caseB1()'), ('B2', 'caseB2()')]:
    pari('G = %s; N = polresultant(liftall(G), T24, th); N = N / content(N); if (pollead(N) < 0, N = -N)' % cmd)
    print(case, 'deg G =', pari('poldegree(G, pv)'), '| norm degree', pari('poldegree(N)'),
          '| factorization over Q (degree^multiplicity):', pari('my(F = factor(N)); concat(vector(matsize(F)[1], a, Str(poldegree(F[a,1]), "^", F[a,2], " ")))'), flush=True)
    with open(os.path.join(out, 'norm_%s.txt' % case), 'w') as f:
        for c in pari('Vecrev(N)'): f.write(str(c) + '\n')
print('done')
