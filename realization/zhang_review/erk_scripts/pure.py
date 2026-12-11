"""Pure spaces F_j (stage-defect spaces) of an ERK tableau and Zhang's head-graph invariants.
Usage: python3 pure.py FILE S"""
import sys, mpmath as mp
from fractions import Fraction
mp.mp.dps = 80
f, S = sys.argv[1], int(sys.argv[2]); JM = 7
A = mp.zeros(S, S); b = [mp.mpf(0)]*S
for l in open(f):
    w = l.split()
    if not w or w[0].startswith('#'): continue
    if w[0] == 'a': A[int(w[1])-1, int(w[2])-1] = mp.mpf(w[3])
    elif w[0] == 'b': b[int(w[1])-1] = mp.mpf(w[2])
trees = [(1, ())]
def ms(total, minid):
    if total == 0: yield (); return
    for tid in range(minid, len(trees)):
        if trees[tid][0] > total: continue
        for r in ms(total-trees[tid][0], tid): yield (tid,) + r
for n in range(2, JM+2): trees.extend([(n, m) for m in ms(n-1, 0)])
phi, aphi, gam = [], [], []
for n, ch in trees:
    v = [mp.mpf(1)]*S; g = n
    for c_ in ch: v = [x*y for x, y in zip(v, aphi[c_])]; g *= gam[c_]
    if not ch: g = 1
    phi.append(v); gam.append(g); aphi.append([sum(A[i, j]*v[j] for j in range(i)) for i in range(S)])
c = [sum(A[i, j] for j in range(S)) for i in range(S)]
TOL = mp.mpf(10)**-50
def orth(M):  # orthonormal basis of column space of M (list of column vectors)
    if not M: return []
    U, s, V = mp.svd_r(mp.matrix(M).T)
    r = sum(1 for x in s if abs(x) > TOL*max(1, max(abs(y) for y in s)))
    return [[U[i, k] for i in range(S)] for k in range(r)]
def null_cols(M, ncols):  # null space of matrix given as list of rows (each length ncols)
    Mm = mp.matrix(M)
    U, s, V = mp.svd_r(Mm, full_matrices=True)
    r = sum(1 for x in s if abs(x) > TOL*max(abs(y) for y in s))
    return [[V[k, j] for j in range(ncols)] for k in range(r, ncols)]
def pure(j):
    ids = [k for k, (n, ch) in enumerate(trees) if n <= j+1]
    # polynomial coefficient rows: degree d = n-1, coefficient n/gamma
    rows = []
    for d in range(j+1):
        rows.append([mp.mpf(n)/gam[k] if n-1 == d else 0 for k in ids for n in [trees[k][0]]])
    N = null_cols(rows, len(ids))
    vecs = [[sum(alpha[t]*phi[ids[t]][i] for t in range(len(ids))) for i in range(S)] for alpha in N]
    return orth(vecs)
def proj_dim(basis): return len(basis)
def intersect(B1, B2):
    # vectors in span B1 and span B2: solve B1 x = B2 y
    if not B1 or not B2: return []
    M = [[B1[k][i] for k in range(len(B1))] + [-B2[k][i] for k in range(len(B2))] for i in range(S)]
    N = null_cols(M, len(B1)+len(B2))
    return orth([[sum(x[k]*B1[k][i] for k in range(len(B1))) for i in range(S)] for x in N])
def inspan(B, v):
    if not B: return mp.sqrt(sum(x*x for x in v))
    r = v[:]
    for q in B:
        d = sum(a*b_ for a, b_ in zip(q, r)); r = [a - d*b_ for a, b_ in zip(r, q)]
    return mp.sqrt(sum(x*x for x in r))
Cv = lambda v: [ci*vi for ci, vi in zip(c, v)]
F = {j: pure(j) for j in range(2, JM+1)}
for j in F:
    supp = sorted(set(i+1 for q in F[j] for i in range(S) if abs(q[i]) > mp.mpf(10)**-40))
    print(f'F_{j}: dim {len(F[j])}, support stages {supp}')
F5, F6 = F[5], F[6]
spread = orth(F5 + [Cv(v) for v in F5])
print('dim(F5 + C F5) =', len(spread), ' equals F6:', len(intersect(spread, F6)) == len(F6) == len(spread))
V = F6
while True:
    pre = [v for v in V]
    # V_new = {v in V : Cv in V}
    M = [[V[k][i] for k in range(len(V))] for i in range(S)]
    CV = [Cv(v) for v in V]
    # find x with C(V x) in span V: residual operator
    Q = V
    Rm = []
    for v in CV:
        r = v[:]
        for q in Q:
            d = sum(a*b_ for a, b_ in zip(q, r)); r = [a - d*b_ for a, b_ in zip(r, q)]
        Rm.append(r)
    N = null_cols([[Rm[k][i] for k in range(len(V))] for i in range(S)], len(V)) if V else []
    Vn = orth([[sum(x[k]*V[k][i] for k in range(len(V))) for i in range(S)] for x in N])
    if len(Vn) == len(V): break
    V = Vn
    if not V: break
print('dim V6 (max C-invariant subspace of F6) =', len(V))
U = intersect(F5, V)
print('dim U = F5 cap V6 =', len(U), ' r = 5 - dim U =', 5-len(U))
for q in V:
    print('  V6 basis support:', [i+1 for i in range(S) if abs(q[i]) > mp.mpf(10)**-40])
# terminal: F5 at stage 19
print('F5 at last stage max:', mp.nstr(max(abs(q[S-1]) for q in F5), 3), ' F6 at last stage:', mp.nstr(max(abs(q[S-1]) for q in F6), 3))
print('e_19 in E6?  (dist of e_S to E6 is computed below)')
ids = [k for k, (n, ch) in enumerate(trees) if n <= 7]
E6 = orth([phi[k] for k in ids]); e = [mp.mpf(0)]*S; e[S-1] = mp.mpf(1)
print('  dist(e_19, E6) =', mp.nstr(inspan(E6, e), 3))
