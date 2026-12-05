"""Independent test of prop:supp (proof.tex Sec. 5.4) at r = 5, 6, 7 by sampling points of the variety
    { (A, b) : A explicit r-stage tableau, b in W_r(A), m_j(b) = 0 for j in Z0, m_js(b) = 1 }
for every set Z0 of prescribed vanishing moments and every js not in Z0 (the normalization m_js = 1
uses that W_r(A) is a linear space and selects points with m_js != 0).
Method: Levenberg-Marquardt in float64 from random starts (scipy), then Newton with SVD
(minimum-norm / least-squares steps) in mpmath at 60 digits. For every point with residual < 1e-45 we
test irreducibility (rank of P(wc), |w| <= r-2, by mpmath SVD) and classify S = {j : m_j != 0}
(|m_j| > 1e-25), and check the trichotomy (i) S <= {1,2}, (ii) S <= {1,r-1}, (iii) r = 5,
S = {1,2,3,4}, m_{j+1} = c_5 m_j.

Usage: python3 check_p2b_supp_newton.py r nstarts seed [js list, e.g. 3,4,5]
"""
import sys
import itertools
import numpy as np
from scipy.optimize import least_squares
import mpmath as mp

mp.mp.dps = 80
r = int(sys.argv[1])
NST = int(sys.argv[2])
seed = int(sys.argv[3])
rng = np.random.default_rng(seed)

# words of length <= r-2 as tuples of 'A'/'C'; lambda_w via exact images
words = [()]
for L in range(1, r - 1):
    words += list(itertools.product('AC', repeat=L))
def lam(w):
    # w . t = lam t^{|w|+1};  apply letters from the right
    val, deg = mp.mpf(1), 1
    for Z in reversed(w):
        if Z == 'A':
            val, deg = val / (deg + 1), deg + 1
        else:
            deg += 1
    return val
LAM = {w: lam(w) for w in words}
nontriv = [w for w in words if 'A' in w]   # words C^k give identities

idx = [(i, j) for i in range(r) for j in range(i)]
nA = len(idx)
nunk = nA + (r - 1)  # A entries, b_2..b_r (0-based 1..r-1); b_1 irrelevant (c_1 = 0), set 0


def unpack(x, lib):
    A = lib.zeros(r, r) if lib is mp else np.zeros((r, r), dtype=x.dtype)
    for k, (i, j) in enumerate(idx):
        A[i, j] = x[k]
    b = [0] + [x[nA + k] for k in range(r - 1)]
    return A, b


def residual(x, Z, lib=np):
    A, b = unpack(x, lib)
    if lib is np:
        cvec = A.sum(axis=1)
        def act(w):
            y = cvec.copy()
            for Zl in reversed(w):
                y = A @ y if Zl == 'A' else cvec * y
            return y
        bb = np.array(b, dtype=float)
        mom = lambda k: float(np.dot(bb, cvec**k))
        res = [np.dot(bb, act(w)) - float(LAM[w]) * mom(len(w) + 1) for w in nontriv]
        res += [mom(j) for j in Z[0]] + [mom(Z[1]) - 1]
        return np.array(res)
    else:
        cvec = [mp.fsum(A[i, j] for j in range(i)) for i in range(r)]
        def act(w):
            y = list(cvec)
            for Zl in reversed(w):
                if Zl == 'A':
                    y = [mp.fsum(A[i, j] * y[j] for j in range(i)) for i in range(r)]
                else:
                    y = [cvec[i] * y[i] for i in range(r)]
            return y
        mom = lambda k: mp.fsum(b[i] * cvec[i]**k for i in range(r))
        res = [mp.fsum(b[i] * act(w)[i] for i in range(r)) - LAM[w] * mom(len(w) + 1) for w in nontriv]
        res += [mom(j) for j in Z[0]] + [mom(Z[1]) - 1]
        return res


def mp_jac(x, Z, h=mp.mpf('1e-35')):
    f0 = residual(x, Z, mp)
    Jm = mp.matrix(len(f0), len(x))
    for k in range(len(x)):
        xp = list(x); xp[k] += h
        xm = list(x); xm[k] -= h
        fp = residual(xp, Z, mp); fm = residual(xm, Z, mp)
        for i in range(len(f0)):
            Jm[i, k] = (fp[i] - fm[i]) / (2 * h)
    return f0, Jm


def mp_newton(x, Z, iters=12):
    x = [mp.mpf(float(v)) for v in x]
    for it in range(iters):
        f0, Jm = mp_jac(x, Z)
        nr = mp.sqrt(mp.fsum(v**2 for v in f0))
        if nr < mp.mpf('1e-50'):
            break
        U, S, V = mp.svd_r(Jm)
        smax = max(S[i] for i in range(len(S)))
        step = [mp.mpf(0)] * len(x)
        for k in range(len(S)):
            if S[k] > smax * mp.mpf('1e-25'):
                coef = mp.fsum(U[i, k] * f0[i] for i in range(len(f0))) / S[k]
                for l in range(len(x)):
                    step[l] += coef * V[k, l]
        x = [x[l] - step[l] for l in range(len(x))]
    f0 = residual(x, Z, mp)
    return x, mp.sqrt(mp.fsum(v**2 for v in f0))


def irreducible_rank(A):
    cvec = [mp.fsum(A[i, j] for j in range(i)) for i in range(r)]
    rows = []
    for w in words:
        y = list(cvec)
        for Zl in reversed(w):
            if Zl == 'A':
                y = [mp.fsum(A[i, j] * y[j] for j in range(i)) for i in range(r)]
            else:
                y = [cvec[i] * y[i] for i in range(r)]
        rows.append(y[1:])
    M = mp.matrix(rows)
    S = mp.svd_r(M, compute_uv=False)
    sv = sorted([abs(S[i]) for i in range(len(S))], reverse=True)
    return sv, cvec


stats = {}
bad = []
JS = [int(t) for t in sys.argv[4].split(',')] if len(sys.argv) > 4 else list(range(1, r))
patterns = [(Z0, js) for Zsize in range(0, r - 1) for Z0 in itertools.combinations(range(1, r), Zsize)
            for js in JS if js not in Z0]
for Z in patterns:
        for st in range(NST):
            x0 = rng.normal(size=nunk)
            sol = least_squares(lambda x: residual(x, Z), x0, method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15,
                                max_nfev=4000)
            if np.linalg.norm(sol.fun) > 1e-9 or np.max(np.abs(sol.x)) > 1e3:
                continue
            x, nr = mp_newton(sol.x, Z)
            if nr > mp.mpf('1e-45'):
                continue
            A, b = unpack(x, mp)
            sv, cvec = irreducible_rank(A)
            irred = sv[r - 2] > mp.mpf('1e-20')
            m = {j: mp.fsum(b[i] * cvec[i]**j for i in range(r)) for j in range(1, r)}
            S = tuple(j for j in range(1, r) if abs(m[j]) > mp.mpf('1e-25'))
            okS = set(S) <= {1, 2} or set(S) <= {1, r - 1}
            if not okS and r == 5 and S == (1, 2, 3, 4):
                xr = cvec[4]
                okS = abs(xr) > mp.mpf('1e-20') and all(abs(m[j + 1] - xr * m[j]) < mp.mpf('1e-40') for j in (1, 2, 3))
            key = (Z, S, irred)
            stats[key] = stats.get(key, 0) + 1
            if irred and not okS:
                bad.append((Z, S, [mp.nstr(v, 8) for v in x]))

print('r =', r, 'starts per pattern =', NST, 'normalized moments js in', JS)
print('((forced zero set Z0, normalized moment js), observed support S, irreducible): count')
for k in sorted(stats):
    print(k, stats[k])
nirr = sum(v for k, v in stats.items() if k[2])
print('irreducible points found:', nirr, '; points violating prop:supp:', len(bad))
for bb in bad[:10]:
    print('VIOLATION', bb)
print('PASS' if not bad else 'FAIL')
