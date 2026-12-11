# Checker A, realization/parallel/p9: own Newton refinement of the complex depth-9 tableau in the c-free form.
# Unknowns (stages 2..S; stage 1 removed): nodes c' (free), weights b', and a_ij for level(j) < level(i).
# Equations: F_w = b' w(A',C') c' - <Q_{wC}>, all words w in {A,C} with |w| <= p-2 (255 at p = 9).
# Jacobian: exact derivatives (left/right vectors). Written from scratch; does not use the author's programs.
# Steps: (0) float64 SVD of J at the file point -> numerical rank r; choose r free unknowns (pivoted QR of J)
#        and r equations (pivoted QR of J_free^T); the other unknowns stay fixed (a slice).
#        (1) square Newton at dps1, then at dps2; after each step print the max residual over ALL equations.
#        (2) rank of the full J at the refined point by complete-pivoting elimination in high precision.
#        (3) local dimension: perturb the fixed unknowns, re-solve, check all equations again.
# Usage: python3 newton_a.py FILE p dps1 dps2 [nperturb]
# Env: EPS=comma list of perturbation sizes (default 1e-3,1e-1); SKIPRANK=1 skips step (2); PSTEPS = max Newton steps per trial.
import sys, time, random
from fractions import Fraction
import mpmath as mp
import numpy as np
import scipy.linalg as sla

fn = sys.argv[1]; p = int(sys.argv[2]); dps1 = int(sys.argv[3]); dps2 = int(sys.argv[4])
npert = int(sys.argv[5]) if len(sys.argv) > 5 else 2
import os
EPS = os.environ.get('EPS', '1e-3,1e-1').split(','); SKIPRANK = os.environ.get('SKIPRANK') == '1'
PSTEPS = int(os.environ.get('PSTEPS', '14'))
mp.mp.dps = dps2 + 20
t0 = time.time()
def log(*a):
    print('[%7.1fs]' % (time.time() - t0), *a, flush=True)

# ---- read the tableau (strings kept, parsed at the working precision)
Araw = {}; braw = {}
for line in open(fn):
    t = line.split()
    if not t or t[0].startswith('#'):
        continue
    if t[0] == 'a':
        Araw[(int(t[1]), int(t[2]))] = (t[3], t[4] if len(t) > 4 else '0')
    elif t[0] == 'b':
        braw[int(t[1])] = (t[2], t[3] if len(t) > 3 else '0')
s = max(max(i for i, j in Araw), max(braw))
lev = {}
for i in range(1, s + 1):
    d = [lev[j] for (ii, j) in Araw if ii == i]
    lev[i] = 1 + max(d) if d else 0
assert lev[1] == 0 and all(lev[i] >= 1 for i in range(2, s + 1))
st = list(range(2, s + 1))           # stages kept
n = len(st)
L = [lev[i] for i in st]
apos = [(i, j) for i in range(n) for j in range(n) if L[j] < L[i]]
present = set((i - 2, j - 2) for (i, j) in Araw if j >= 2)
assert present <= set(apos), 'entry outside the level pattern'
log('stages', s, 'unknowns: %d nodes, %d weights, %d entries of A (pattern level(j) < level(i)); listed nonzero: %d'
    % (n, n, len(apos), len(present)))
N = 2 * n + len(apos)

def mpc(pair):
    return mp.mpc(mp.mpf(pair[0]), mp.mpf(pair[1]))

def z_from_file():
    A = [[mp.mpc(0)] * (s + 1) for _ in range(s + 1)]
    for (i, j), v in Araw.items():
        A[i][j] = mpc(v)
    c = [mp.fsum(A[i][j] for j in range(1, s + 1)) for i in st]   # c = A 1 (includes column 1)
    b = [mpc(braw.get(i, ('0', '0'))) for i in st]
    a = [A[i + 2][j + 2] for (i, j) in apos]
    return c + b + a

# ---- words and exact right-hand sides
def Jp(q): return [Fraction(0)] + [q[k] / (k + 1) for k in range(len(q))]
def Tp(q): return [Fraction(0)] + list(q)
def integ(q): return sum(q[k] / (k + 1) for k in range(len(q)))
words = ['']; Q = {'': [Fraction(0), Fraction(1)]}    # Q_{wC} = w(J,t) t
for l in range(1, p - 1):
    for w in [w for w in words if len(w) == l - 1]:
        for x in 'AC':
            ww = x + w; words.append(ww); Q[ww] = Jp(Q[w]) if x == 'A' else Tp(Q[w])
tau = {w: integ(Q[w]) for w in words}
assert len(words) == 2 ** (p - 1) - 1
log('equations', len(words))

def unpack(z):
    c = z[:n]; b = z[n:2 * n]
    A = [[mp.mpc(0)] * n for _ in range(n)]
    for k, (i, j) in enumerate(apos):
        A[i][j] = z[2 * n + k]
    return c, b, A

def vectors(z):
    c, b, A = unpack(z)
    v = {'': list(c)}; u = {'': list(b)}
    for w in words[1:]:
        x, rest = w[0], w[1:]                 # v[w] = x v[rest]
        r = v[rest]
        v[w] = [mp.fsum(A[i][j] * r[j] for j in range(n) if L[j] < L[i]) for i in range(n)] if x == 'A' \
            else [c[i] * r[i] for i in range(n)]
        y, pre = w[-1], w[:-1]                # u[w] = u[pre] y
        q = u[pre]
        u[w] = [mp.fsum(q[i] * A[i][j] for i in range(n) if L[j] < L[i]) for j in range(n)] if y == 'A' \
            else [q[i] * c[i] for i in range(n)]
    return c, b, A, v, u

def residual(z, rows=None):
    c, b, A, v, u = vectors(z)
    ws = words if rows is None else [words[k] for k in rows]
    return [mp.fsum(b[i] * v[w][i] for i in range(n)) - mp.mpf(tau[w].numerator) / tau[w].denominator for w in ws]

def jacobian(z, rows=None):
    c, b, A, v, u = vectors(z)
    ws = words if rows is None else [words[k] for k in rows]
    Jm = []
    for w in ws:
        row = [mp.mpc(0)] * N
        for k in range(n):
            row[n + k] = v[w][k]              # d/db
            row[k] = u[w][k]                  # d/dc through the start vector
        for m in range(len(w)):
            Lm = u[w[:m]]; Rm = v[w[m + 1:]]
            if w[m] == 'C':
                for k in range(n):
                    row[k] += Lm[k] * Rm[k]
            else:
                for kk, (i, j) in enumerate(apos):
                    row[2 * n + kk] += Lm[i] * Rm[j]
        Jm.append(row)
    return Jm

def maxabs(x): return max(abs(t) for t in x)

# ---- (0) file point, float64 SVD, slice
mp.mp.dps = dps1
z = z_from_file()
F = residual(z)
log('file point: max |F| over all %d equations = %s' % (len(F), mp.nstr(maxabs(F), 5)))
# finite-difference check of the Jacobian (one random direction)
Jm = jacobian(z)
random.seed(1)
d = [mp.mpc(random.gauss(0, 1), random.gauss(0, 1)) for _ in range(N)]
h = mp.mpf(10) ** (-dps1 // 3)
Fp = residual([z[k] + h * d[k] for k in range(N)]); Fm = residual([z[k] - h * d[k] for k in range(N)])
fd = [(Fp[r] - Fm[r]) / (2 * h) for r in range(len(F))]
jd = [mp.fsum(Jm[r][k] * d[k] for k in range(N)) for r in range(len(F))]
log('Jacobian vs central difference: max rel diff %s' % mp.nstr(maxabs([fd[r] - jd[r] for r in range(len(F))]) / maxabs(jd), 3))
J64 = np.array([[complex(x) for x in row] for row in Jm])
sv = np.linalg.svd(J64, compute_uv=False)
log('float64 singular values of J (%dx%d), sigma_k/sigma_1:' % J64.shape)
print(' '.join('%d:%.2e' % (k + 1, sv[k] / sv[0]) for k in range(len(sv))), flush=True)
gaps = sv[:-1] / sv[1:]
r = int(np.argmax(gaps)) + 1
log('largest gap after k = %d: sigma_%d/sigma_1 = %.2e, sigma_%d/sigma_1 = %.2e (ratio %.2e)'
    % (r, r, sv[r - 1] / sv[0], r + 1, sv[r] / sv[0], gaps[r - 1]))
_, _, piv = sla.qr(J64, pivoting=True, mode='economic')
free = sorted(piv[:r].tolist()); fixed = sorted(piv[r:].tolist())
Jf = J64[:, free]
_, _, rpiv = sla.qr(Jf.T, pivoting=True, mode='economic')
rows = sorted(rpiv[:r].tolist())
log('free unknowns %d, fixed %d (fixed: %s); square system rows %d; cond(J_free) %.2e, cond(J_square) %.2e'
    % (len(free), len(fixed), fixed, len(rows), np.linalg.cond(Jf), np.linalg.cond(Jf[rows, :])))

def newton(z, dps, steps, tag):
    mp.mp.dps = dps
    z = [mp.mpc(x) for x in z]
    hist = []
    for it in range(steps):
        Fs = residual(z, rows)
        Js = jacobian(z, rows)
        M = mp.matrix([[Js[a][k] for k in free] for a in range(len(rows))])
        dz = mp.lu_solve(M, mp.matrix(Fs))
        for q, k in enumerate(free):
            z[k] -= dz[q]
        Fa = residual(z)
        hist.append((maxabs(Fs), mp.norm(dz, mp.inf), maxabs(Fa)))
        log('%s dps %d step %d: before step max|F_square| %s, |dz| %s; after step max|F_all| %s'
            % (tag, dps, it + 1, mp.nstr(hist[-1][0], 4), mp.nstr(hist[-1][1], 4), mp.nstr(hist[-1][2], 4)))
        if hist[-1][2] < mp.mpf(10) ** (-dps + 15):
            break
    return z, hist

# ---- (1) Newton at dps1, then dps2
z1, _ = newton(z, dps1, 8, 'refine')
z2, _ = newton(z1, dps2, 6, 'refine')
mp.mp.dps = dps2
dist = max(abs(z2[k] - mp.mpc(x)) for k, x in enumerate(z_from_file()))
log('distance of the refined point from the file point (max abs, c-free coords): %s; max |z| %s'
    % (mp.nstr(dist, 4), mp.nstr(maxabs(z2), 6)))
c2 = z2[:n]
log('refined nodes:', ' '.join(mp.nstr(x, 8) for x in c2))
gapmin = min(abs(c2[i] - c2[j]) for i in range(n) for j in range(n) if i < j and L[i] == L[j])
log('min same-level node gap %s, min |c| %s, max |Im c| %s, max |Im b| %s, max |Im a| %s'
    % (mp.nstr(gapmin, 4), mp.nstr(min(abs(x) for x in c2), 4), mp.nstr(max(abs(x.imag) for x in c2), 4),
       mp.nstr(max(abs(x.imag) for x in z2[n:2 * n]), 4), mp.nstr(max(abs(x.imag) for x in z2[2 * n:]), 4)))
with open('refined_point_dps%d.txt' % dps2, 'w') as f:
    f.write('# c-free point (stages 2..%d): c, b, a_ij (level(j)<level(i), row-major), Re Im\n' % s)
    for x in z2:
        f.write('%s %s\n' % (mp.nstr(x.real, dps2), mp.nstr(x.imag, dps2)))

# ---- (2) rank of the full Jacobian by complete pivoting at dps2
Jm = jacobian(z2) if not SKIPRANK else [[mp.mpc(0)] * N]
M = [list(row) for row in Jm]
R, C = len(M), N
piv_abs = []
ri = list(range(R)); ci = list(range(C))
for k in (range(min(R, C)) if not SKIPRANK else []):
    best = mp.mpf(0); bi = bj = -1
    for a in range(k, R):
        for bb in range(k, C):
            t = abs(M[a][bb])
            if t > best:
                best, bi, bj = t, a, bb
    piv_abs.append(best)
    if best == 0:
        break
    M[k], M[bi] = M[bi], M[k]
    for row in M:
        row[k], row[bj] = row[bj], row[k]
    pk = M[k][k]
    for a in range(k + 1, R):
        f = M[a][k] / pk
        if f != 0:
            Ma = M[a]; Mk = M[k]
            for bb in range(k + 1, C):
                Ma[bb] -= f * Mk[bb]
        M[a][k] = mp.mpc(0)
    if k + 1 >= r + 3:
        break
if not SKIPRANK: log('complete-pivoting elimination of J (%dx%d) at dps %d: |pivot_k| for k = %d..%d: %s'
    % (R, C, dps2, r - 4, r + 3, ' '.join(mp.nstr(x, 3) for x in piv_abs[r - 5:r + 3])))
if not SKIPRANK: log('smallest of the first %d pivots %s; pivot %d is %s' % (r, mp.nstr(min(piv_abs[:r]), 4), r + 1, mp.nstr(piv_abs[r], 4)))

# ---- (3) local dimension: perturb the fixed unknowns and re-solve the square system
for trial in range(npert):
    for eps in EPS:
        random.seed(100 + trial)
        zp = [mp.mpc(x) for x in z2]
        for k in fixed:
            zp[k] += mp.mpf(eps) * mp.mpc(random.uniform(-1, 1), random.uniform(-1, 1))
        zq, hist = newton(zp, dps1, PSTEPS, 'perturb trial %d eps %s' % (trial, eps))
        log('perturb trial %d eps %s: final max|F_all| %s, |z - z_refined| %s' %
            (trial, eps, mp.nstr(hist[-1][2], 4), mp.nstr(max(abs(zq[k] - z2[k]) for k in range(N)), 4)))
log('done')
