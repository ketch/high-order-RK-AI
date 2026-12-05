"""Independent test of prop:cut (eq:cut, vector and moment parts, with lambda = cutLam of the blueprint),
prop:cut(b) (peeled and shifted vectors are in W_{r-1}(A_{1:r-1}) with the stated moments), D10, and
prop:geom (r = 5) on sampled points (A, b), b in W_r(A), A irreducible, r = 3..6.
Sampling: the functions of check_p2b_supp_newton.py (loaded without its main loop): random starts,
float64 trust-region least squares, then 80-digit Newton; normalization m_js(b) = 1 for js in [2, r-1]
(the hypothesis of prop:cut(c)), with Z0 = () or a random set of forced zero moments.

Usage: python3 check_p2b_cut_newton.py r nstarts seed
"""
import sys
import itertools
import numpy as np
import mpmath as mp

r_arg, nst_arg, seed_arg = sys.argv[1], sys.argv[2], sys.argv[3]
src = open(__file__.replace('check_p2b_cut_newton.py', 'check_p2b_supp_newton.py')).read()
src = src[:src.index('stats = {}')]
sys.argv = ['x', r_arg, nst_arg, seed_arg]
exec(compile(src, 'check_p2b_supp_newton.py', 'exec'))

tol0 = mp.mpf('1e-35')
nchk = 0
fails = []
npts = 0
ngeom = 0
for js in range(2, r):
    others = [j for j in range(1, r) if j != js]
    Zs = [()] + [Z0 for k in range(1, len(others) + 1) for Z0 in itertools.combinations(others, k)]
    for Z0 in Zs:
        for st in range(NST):
            x0 = rng.normal(size=nunk)
            sol = least_squares(lambda x: residual(x, (Z0, js)), x0, method='trf', xtol=1e-15, ftol=1e-15,
                                gtol=1e-15, max_nfev=4000)
            if np.linalg.norm(sol.fun) > 1e-9 or np.max(np.abs(sol.x)) > 1e3:
                continue
            x, nr = mp_newton(sol.x, (Z0, js))
            if nr > mp.mpf('1e-45'):
                continue
            A, b = unpack(x, mp)
            sv, c = irreducible_rank(A)
            if not sv[r - 2] > mp.mpf('1e-20'):
                continue
            npts += 1
            m = {j: mp.fsum(b[i] * c[i]**j for i in range(r)) for j in range(0, r + 1)}
            AT = [mp.fsum(b[i] * A[i, j] for i in range(j + 1, r)) for j in range(r)]   # peelB a r b
            sh = [(c[i] - c[r - 1]) * b[i] for i in range(r)]                          # cshift
            # D10 / Apow_lead: b^T A^{r-2} c = b_r prod a_{u+2,u+1} c_2 = m_{r-1}/(r-1)!
            prod = b[r - 1] * c[1]
            for u in range(r - 2):
                prod *= A[u + 2, u + 1]
            chk = [abs(prod - m[r - 1] / mp.factorial(r - 1))]
            # prop:cut(b): peeled / shifted vectors in W_{r-1}(A_{1:r-1}) with moments
            def inW(u, q, rr):  # max residual of u in W_q(A_{1:rr})
                cc = c[:rr]
                out = []
                for w in words:
                    if len(w) > q - 2:
                        continue
                    y = list(cc)
                    for Zl in reversed(w):
                        y = [mp.fsum(A[i, j] * y[j] for j in range(i)) for i in range(rr)] if Zl == 'A' \
                            else [cc[i] * y[i] for i in range(rr)]
                    out.append(abs(mp.fsum(u[i] * y[i] for i in range(rr))
                                   - LAM[w] * mp.fsum(u[i] * cc[i]**(len(w) + 1) for i in range(rr))))
                return max(out)
            chk.append(inW(AT, r - 1, r - 1))
            chk.append(inW(sh, r - 1, r - 1))
            chk += [abs(mp.fsum(AT[i] * c[i]**j for i in range(r - 1)) - m[j + 1] / (j + 1)) for j in range(1, r - 1)]
            chk += [abs(mp.fsum(sh[i] * c[i]**j for i in range(r - 1)) - (m[j + 1] - c[r - 1] * m[j])) for j in range(1, r - 1)]
            # prop:cut(c): PA^Tb != 0 (last entry), lambda = cutLam, vector and moment relations
            if abs(AT[r - 2]) < mp.mpf('1e-25'):
                fails.append(('peel_last zero', Z0, js)); continue
            lamc = (c[r - 2] - c[r - 1]) * b[r - 2] / AT[r - 2]
            chk += [abs(sh[i] - lamc * AT[i]) for i in range(1, r)]
            chk += [abs((j + 1) * c[r - 1] * m[j] - (j + 1 - lamc) * m[j + 1]) for j in range(1, r - 1)]
            # prop:geom when all m_1..m_{r-1} nonzero (r >= 5)
            if r >= 5 and all(abs(m[j]) > mp.mpf('1e-25') for j in range(1, r)):
                ngeom += 1
                if r >= 6:
                    fails.append(('geom: r>=6 point with all moments nonzero', Z0, js)); continue
                chk += [abs(lamc), abs(c[r - 2] - c[r - 1])]
                chk += [abs(m[j + 1] - c[r - 1] * m[j]) for j in range(1, r - 1)]
                if abs(c[r - 1]) < mp.mpf('1e-20'):
                    fails.append(('geom: c_r = 0', Z0, js))
            nchk += len(chk)
            if max(chk) > tol0:
                fails.append(('residual %s' % mp.nstr(max(chk), 5), Z0, js))

print('r = %d: irreducible points %d, all-moments-nonzero points %d, scalar checks %d, failures %d'
      % (r, npts, ngeom, nchk, len(fails)))
for f in fails[:10]:
    print('FAIL', f)
print('PASS' if not fails and npts > 0 else 'FAIL' if fails else 'NO POINTS')
