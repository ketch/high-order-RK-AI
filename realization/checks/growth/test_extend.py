"""Direct test of Steps 2 to 5 of Lemma 2, without the moment formulas.

Opening: N stages (A, D, z), type I, II or III, with d_{k+1} = d_k + 1 there.  For a node c of a new stage N+1 we solve the linear
system for all rows r = (r', e) on stages o+1..N+1, e != 0, and all new rows (a, g) of (A, z) such that r is orthogonal to F_{k+1} of
the extended system.  Unknowns: coefficients of rA and r(D-c) in the space R of rows orthogonal to F_k, r', e*g, and r A z in type II.
Solutions with rA = 0 and r(D-c) = 0 at stages > o are discarded: there the columns w z do not span (for example, the new stage is a
copy of an old one), which (F2) excludes.  'excess' = dimension of the remaining solutions minus that of the old rows orthogonal to
F_{k+1}; excess > 0 means that such a stage exists.
Lemma 2 says: starting with r_2 at stage N = m+2, one further stage r_3 is possible only with c = xi, and after it none (r_4).
With jordan=True the new row of D may have entries left of the diagonal.
Run: python3 test_extend.py
"""
import glob, os, random, time
from core import *; from methods import *
from test_stored import load_ff

def opening(K, A, D, z, o, k):
    F = Fspaces(K, A, D, z, k+1); N = len(D)
    R = nullspace(K, F[k][0][:, o:]) if len(F[k][0]) else None
    return F, np.hstack([np.zeros((len(R), o), dtype=np.int64), R]), N-o-len(F[k+1][1])

def excess(K, A, D, z, typ, k, c, pre, jordan=False):
    F, R, old = pre; o = 0 if typ == 'III' else 1; N = len(D); s = len(R); P = K.P
    U = 2*s+N+2; al = slice(0, s); be = slice(s, 2*s); rp = slice(2*s, 2*s+N); G = 2*s+N; S = G+1
    cons = []
    if o: v = np.zeros(U, dtype=np.int64); v[2*s] = 1; cons.append(v)                 # r' vanishes at stage 1
    if typ != 'II': v = np.zeros(U, dtype=np.int64); v[S] = 1; cons.append(v)
    if not jordan:
        for i in range(o, N):
            v = np.zeros(U, dtype=np.int64); v[be] = R[:, i]; v[2*s+i] = (c-D[i]) % P; cons.append(v)
    def mulA(X):                                                                      # pairs [x | form of r.x]
        Y = np.zeros_like(X); Y[:, :N] = X[:, :N] @ A.T % P; Y[:, N:][:, al] = X[:, :N] @ R.T % P; return Y
    def mulD(X):
        Y = np.zeros_like(X); Y[:, :N] = X[:, :N]*D % P; Y[:, N:] = X[:, N:]*c % P
        Y[:, N:][:, be] = (Y[:, N:][:, be] + X[:, :N] @ R.T) % P; return Y
    pz = np.zeros((1, N+U), dtype=np.int64); pz[0, :N] = z
    if typ == 'III':
        pz[0, N+2*s:N+2*s+N] = z; pz[0, N+G] = 1
        Dz = mulD(pz); B = (mulA(pz)-Dz) % P
    else:                                                                             # r.Dz directly: rD is not used at stage 1
        Dz = np.zeros((1, N+U), dtype=np.int64); Dz[0, :N] = D*z % P; Dz[0, N+2*s:N+2*s+N] = Dz[0, :N]; Dz[0, N+G] = c
        B = np.zeros((1, N+U), dtype=np.int64); B[0, :N] = (A @ z - D*z) % P
        if typ == 'II': B[0, N:] = -Dz[0, N:] % P; B[0, N+S] = (B[0, N+S]+1) % P
        else: assert not B.any()
        if jordan:                                                                    # entries of D left of the diagonal: r.Dz is free
            Dz[0, N:] = 0; Dz[0, N+G] = 1
    for j in range(2, k+2):
        res = (j*mulA(Dz)-mulD(Dz)) % P; Dz = mulD(Dz)
        B, _ = K.ech(np.vstack([B, mulA(B), mulD(B), res]))
    M = np.vstack(cons+[B[:, N:]])
    sol = nullspace(K, M)
    return len(K.ech(sol[:, :2*s])[1])-old, M

def extend(K, A, D, z, typ, k, c, pre):
    """construct the extra stage from a solution that is not an old row; verify from the definitions"""
    e, M = excess(K, A, D, z, typ, k, c, pre); assert e == 1
    F, R, old = pre; s = len(R); N = len(D); o = 0 if typ == 'III' else 1; P = K.P
    sol = nullspace(K, M)
    rg = random.Random(3); cand = [np.array([rg.randrange(P) for _ in sol], dtype=np.int64) @ sol % P for _ in range(20)]
    for v in cand:
        rp = v[2*s:2*s+N]; a = (v[:s] @ R - rp @ A) % P; a[:o] = 0; g = int(v[2*s+N])
        if typ == 'I': a[0] = (c*g - a @ z) % P*K.inv(z[0]) % P
        if typ == 'II': a[0] = (v[2*s+N+1] - rp @ (A @ z % P) - a @ z) % P*K.inv(z[0]) % P
        A2 = np.zeros((N+1, N+1), dtype=np.int64); A2[:N, :N] = A; A2[N, :N] = a
        D2 = np.append(D, c); z2 = np.append(z, g)
        F2 = Fspaces(K, A2, D2, z2, k+1)
        r = np.append(rp, 1)
        assert not (F2[k+1][0] @ r % P).any()
        if len(closure(K, A2, D2, z2)[1]) == N+1:
            assert len(F2[k+1][1]) == len(F[k+1][1]) and len(F2[k][1]) == len(F[k][1])
            return A2, D2, z2
    raise AssertionError('no spanning extension')

def run(K, A, D, z, typ, k, label, nodes):
    o = 0 if typ == 'III' else 1; P = K.P; pre = opening(K, A, D, z, o, k); F = pre[0]; d = [len(t[1]) for t in F]
    N = len(D); assert d[k+1] == d[k]+1 and F[k][1] == list(range(o, o+d[k])); m = o+d[k]
    assert N == m+2 and pre[2] == 1
    xi = int(D[-1]); nodes = list(dict.fromkeys(list(nodes)+[xi]))
    good = [c for c in nodes if excess(K, A, D, z, typ, k, c, pre)[0] > 0]
    print(f'{label} type {typ} [{K.name}] N={N}, k={k}, d_k={d[k]}: r_3 possible for nodes {good} of {len(nodes)} tried (xi = {xi})', flush=True)
    assert good in ([], [xi])
    if not good: return 0
    T = extend(K, A, D, z, typ, k, xi, pre); pre = opening(K, *T, o, k); assert pre[2] == 2
    good = [c for c in nodes if excess(K, *T, typ, k, c, pre)[0] > 0]
    jb = [c for c in nodes[:40]+[xi] if excess(K, *T, typ, k, c, pre, jordan=True)[0] > 0]
    print(f'      r_4 possible for nodes {good}; if D may have a Jordan block: {sorted(set(jb))}', flush=True)
    assert good == [] and set(jb) == {xi}, 'STEP 5 VIOLATED'
    return 1

if __name__ == '__main__':
    t0 = time.time(); rng = random.Random(5)
    for f in sorted(glob.glob('../order10_short/*_F*.txt')):
        K, A, c, z, b = load_ff(f)
        if K.P > 600: nodes = list(dict.fromkeys([int(x) for x in c]+[0, 1]+rng.sample(range(K.P), 300)))
        else: nodes = range(K.P)
        run(K, A, c, z, 'I', 8, os.path.basename(f)+' columns', nodes)
        A, c, z, b = flip(A, c, z, b); run(K, A, (1-c) % K.P, z, 'I', 8, os.path.basename(f)+' rows', nodes)
    # rows of methods with h != 0: the transposed tableau ends with the row eta, for which eta A = eta(1-D); k = p-2
    for kind, s, typ in (('radau', 3, 'III'), ('radau', 4, 'III'), ('lobatto', 4, 'II'), ('lobatto', 5, 'II')):
        P, r = quad_nodes(kind, s, rng); p = 2*s+(kind == 'radau'); K = Mod(P)
        bl = [rng.sample(range(2, P), l) for l in range(1, s)]+[r]*(p-s)
        A, c, z, b = minimal(K, *picard(P, bl))
        if typ == 'II': A, c, z, b = make_end_last(K, A, c, z, b, end_columns(K, A, c)[0])
        else: assert len(end_columns(K, A, c)) == 0
        assert (b @ A - b + b*c).any() and not K.iszero(K.red(b @ A % P - b + b*c))
        A, c, z, b = flip(A, c, z, b); D = (1-c) % P
        run(K, A, D, z, typ, p-2, f'Picard {kind} p={p} rows', [int(x) for x in D]+[0]+rng.sample(range(P), 60))
    print('all assertions passed, %.0f s' % (time.time()-t0))
