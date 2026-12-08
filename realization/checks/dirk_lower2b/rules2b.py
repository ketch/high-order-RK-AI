"""rules2b.py: tests of the rules of CHECK.md, Section 3, on explicit lower triangular systems (A, D, z).
python3 rules2b.py mod            exact, modulo 2^31-1: extrapolated methods, their sums, random trees of theta steps
python3 rules2b.py FILE ...       stored decimal tableaux (lines "a i j value", "b i value"), both ends, 120 digits
Everything is read off from pivot sets (pivot = first nonzero position of an element of a space of columns):
  Gam_j = piv(F_j + T_j(D)z) \\ piv(F_j).  Z grows at s iff s in Gam_k, W grows at s iff s in Gam_(k+1),
  X_k(s) = 0 iff every relevant stage <= s is in piv(F_k) or Gam_k.   (dual of the definitions with rows; own code)
"""
import sys, random
import numpy as np
from collections import Counter
from count2b import N_gen, N_old
P = 2**31-1

class ModF:
    name = 'mod'
    def __init__(s): s.lo = s.hi = None
    def arr(s, M): return np.array(M, dtype=np.int64) % P
    def mul(s, A, v):                                  # A (n,n), v (n,m)
        r = np.zeros((A.shape[0], v.shape[1]), dtype=np.int64)
        for l in range(A.shape[1]):
            r = (r+A[:, l:l+1]*v[l:l+1, :]) % P
        return r
    def ech(s, M):
        """rows of M -> list of rows with distinct first nonzero positions, dict pivot -> row"""
        M = M.copy() % P; out = {}
        for c in range(M.shape[1]):
            nz = np.nonzero(M[:, c])[0]
            if len(nz) == 0: continue
            r = M[nz[0]]*pow(int(M[nz[0], c]), -1, P) % P
            out[c] = r; M = np.delete(M, nz[0], 0)
            M = (M-M[:, c:c+1]*r) % P
            M = M[np.any(M != 0, axis=1)] if M.shape[0] else M
            if M.shape[0] == 0: break
        return out
    def zero(s, x): return x % P == 0
    def half(s, x): return x*pow(2, -1, P) % P
    def inv(s, m): return pow(m, -1, P)

class NumF:
    name = 'num'
    def __init__(s, tol):
        from mpmath import mpf
        s.tol = mpf(10)**-tol; s.lo = mpf(1); s.hi = mpf(0)
    def arr(s, M): return np.array(M, dtype=object)
    def mul(s, A, v): return A.dot(v)
    def ech(s, M):
        M = M.copy(); out = {}
        M = np.array([r/max(abs(x) for x in r) for r in M if max(abs(x) for x in r) > s.tol], dtype=object)
        for c in range(M.shape[1] if M.ndim == 2 else 0):
            if M.shape[0] == 0: break
            col = [abs(x) for x in M[:, c]]; i = int(np.argmax(col))
            if col[i] <= s.tol:
                s.hi = max(s.hi, col[i]); continue
            s.lo = min(s.lo, col[i])
            r = M[i]/M[i, c]; out[c] = r; M = np.delete(M, i, 0)
            if M.shape[0]: M = M-M[:, c:c+1]*r; M[:, c] = 0*r[c]
        return out
    def zero(s, x): return abs(x) <= s.tol
    def inv(s, m):
        from mpmath import mpf
        return mpf(1)/m

def reach(F, A, d, z):
    """reduce to the span of all w z (Lemma 1 of dirk/lower): basis of eigenvectors of D with distinct first positions"""
    n = len(d); B = F.ech(z.reshape(1, n))
    while True:
        M = np.array(list(B.values())); N = F.mul(A, M.T).T; N2 = M*d % P
        B2 = F.ech(np.vstack([M, N, N2]))
        if len(B2) == len(B): break
        B = B2
    M = np.array(list(B.values())); vec = {}
    for la in sorted(set(int(x) for x in d)):
        Q = M*(d == la)
        if np.any(Q): vec.update(F.ech(Q))
    pos = sorted(vec); assert len(pos) == len(B)
    V = np.array([vec[i] for i in pos])                # rows = basis vectors
    def coord(w):                                       # coordinates of the columns w (rows of an array) in this basis
        w = w.copy() % P; C = np.zeros((w.shape[0], len(pos)), dtype=np.int64)
        for a, i in enumerate(pos):
            C[:, a] = w[:, i]; w = (w-w[:, i:i+1]*V[a]) % P
        assert not np.any(w); return C
    return coord(F.mul(A, V.T).T).T, d[pos], coord(z.reshape(1, n))[0]

def normalize(F, A, d, z):
    """type; in type O the origin row is made the unit row of stage 1 (Lemma 2)"""
    n = len(d)
    if F.name == 'num':
        if F.zero(A[0, 0]) and F.zero(d[0]): return 'O', A, d, z
        for i in range(n): assert not (F.zero(d[i]) and all(F.zero(x) for x in A[i])), 'origin row not at stage 1'
        assert sum(F.zero(x) for x in d) == 0, 'node 0 without origin row at stage 1: not treated numerically'
        return 'N', A, d, z
    Z = [i for i in range(n) if d[i] == 0]
    if not Z: return 'N', A, d, z
    M = np.hstack([A[Z], np.eye(len(Z), dtype=np.int64)]); E = F.ech(M)
    k = [p for p in E if p >= n]
    if not k: return 'N', A, d, z
    assert len(k) == 1
    u = np.zeros(n, dtype=np.int64); u[Z] = E[k[0]][n:]
    l = int(np.nonzero(u)[0][-1]); T = np.eye(n, dtype=np.int64); T[l] = u
    Ti = np.eye(n, dtype=np.int64); iv = pow(int(u[l]), -1, P); Ti[l] = (-u*iv) % P; Ti[l, l] = iv
    A = F.mul(F.mul(T, A), Ti); z = F.mul(T, z.reshape(n, 1))[:, 0]; assert not np.any(A[l])
    o = [l]+[i for i in range(n) if i != l]
    return 'O', A[np.ix_(o, o)], d[o], z[o]

def check(F, A, d, z, kmax, stat, label=''):
    typ, A, d, z = normalize(F, A, d, z); n = len(d); o = 1 if typ == 'O' else 0; rel = range(o, n)
    pw = [z]                                            # D^j z
    for j in range(kmax+3): pw.append(F.arr(pw[-1]*d))
    pivF, FB, piE = [], None, []
    for j in range(kmax+3):
        new = []
        if FB is not None and len(FB):
            M = np.array(list(FB.values())); new = [M, F.mul(A, M.T).T, F.arr(M*d)]
        if j: new.append(F.arr(j*F.mul(A, pw[j-1].reshape(n, 1))[:, 0]-pw[j]).reshape(1, n))
        FB = F.ech(np.vstack(new)) if new else {}
        pivF.append(set(FB)); assert 0 not in FB or typ == 'N'
        base = [np.array(list(FB.values()))] if FB else []
        def piv(lo, hi, base=base): return set(F.ech(np.vstack(base+[np.array(pw[lo:hi+1])])))
        piE.append(piv)
    dm = [len(x) for x in pivF]
    for k in range(3 if typ == 'O' else 2, kmax+1):
        g, h = dm[k+1]-dm[k], dm[k+2]-dm[k+1]
        K = k if typ == 'O' else k+1; lo0 = o
        if len(pivF[k]) == n-o: break
        wins = [(0, 0)]+[(i, i2) for i in range(5) for i2 in range(5) if 0 < i+i2 <= 4 and K-i-i2 >= 1]
        first_old_windows = []
        for (i, i2) in wins:
            Gk = piE[k](lo0+i, k-i2)-pivF[k]; Gk1 = piE[k+1](lo0+i, k+1-i2)-pivF[k+1]; dimT = K-i-i2
            assert len(Gk) <= dimT
            full = (i, i2) == (0, 0)
            X = kap = na = nb = v = e = w = N = vk = 0; evs = ''; lem6 = False
            for s in rel:
                if s in pivF[k]:
                    assert s not in Gk1; continue
                ty = 'a' if s in pivF[k+1] else 'b' if s in pivF[k+2] else 'c'
                zg, wg = s in Gk, s in Gk1; vk += 1
                assert N < dimT or not zg
                if ty == 'a':
                    assert not wg; na += 1; e = w = 0
                    if zg: kap += 1; N += 1
                    else:
                        X = 1
                        if na == 1: first_old_windows.append((i, i2))
                    evs += 'A' if zg else 'o'
                else:
                    assert na >= 1, 'fact (a)'
                    assert ty == 'b' or nb >= 1, 'fact (b)'
                    assert wg or not zg
                    nb += ty == 'b'; v += 1
                    if ty == 'b': e = 0
                    if zg:
                        N += 1; w += 1; e += ty == 'c'
                        evs += 'B' if ty == 'b' else 'n'
                    elif wg:
                        if N < dimT: assert kap >= 1, 'kappa'
                        X = 1; kap -= 1; e = w = 0; evs += 'd' if ty == 'b' else 'D'
                    else:
                        assert X, 'fact (c)'; evs += '-'
                if N < dimT: assert kap >= 0
                if X == 0 and full:
                    if ty == 'c': assert F.zero(A[s, s]), 'Lemma 3'; stat['Lemma 3: explicit c-stages'] += 1
                    if nb == 1: assert v <= 3, 'Lemma 5'; stat['Lemma 5: rows = %d' % v] += 1
                    if na == 1 and vk >= 5: lem6 = True
                    if na == 1: stat['one a-stage, X = 0: rows = %d' % vk] += 1
                if zg and ty != 'a':
                    if ty == 'c': assert e <= 2*kap+X, 'Lemma 4(i)'; stat['exact interval: kappa %d X %d new %d' % (kap, X, e)] += 1
                    if kap == 0: assert w <= (1 if N < dimT else 2), 'Lemma 4(ii)'; stat['kappa 0: new %d%s' % (w, '' if N < dimT else ' (last)')] += 1
            if full:
                stat['degrees tested'] += 1; N1 = N; need6 = lem6
                if g and h: stat['(g,h) K new type', g, h, K, N, typ] += 1
                if label: print('   %s type %s k = %d: d = %d, g,h = %d,%d, K = %d, new %d: %s' % (label, typ, k, dm[k], g, h, K, N, evs))
            if first_old_windows and first_old_windows[-1] == (i, i2) and g >= 2 and h >= 2: assert N <= N_old(g, h)
        if need6 and K >= 7: assert first_old_windows, 'Lemma 6'; stat['Lemma 6: five rows, window found'] += 1
        if g >= 2 and h >= 2: assert N1 <= N_gen(g, h), 'N*'
    return typ, dm

# ---------------- systems modulo P
def theta_chain(m, H, th):
    """m steps of the theta method of length H/m from 0: nodes and A; th = 0 explicit Euler, 1 implicit Euler, 'mid' implicit midpoint"""
    hh = H*pow(m, -1, P) % P; i2 = pow(2, -1, P)
    if th == 'mid':
        A = [[hh if j < i else hh*i2 % P if j == i else 0 for j in range(m)] for i in range(m)]; c = [(hh*i+hh*i2) % P for i in range(m)]
    elif th == 1:
        A = [[hh if j <= i else 0 for j in range(m)] for i in range(m)]; c = [hh*(i+1) % P for i in range(m)]
    elif th == 'trap':
        A = [[0]*(m+1) for _ in range(m+1)]
        for i in range(1, m+1):
            for j in range(i+1): A[i][j] = hh*i2 % P if j in (0, i) else hh
        c = [hh*i % P for i in range(m+1)]
    else:
        A = [[hh if j < i else 0 for j in range(m)] for i in range(m)]; c = [hh*i % P for i in range(m)]
    return np.array(A, dtype=np.int64), np.array(c, dtype=np.int64)
def dsum(parts):
    n = sum(len(c) for _, c in parts); A = np.zeros((n, n), dtype=np.int64); d = np.zeros(n, dtype=np.int64); s = 0
    for a, c in parts: m = len(c); A[s:s+m, s:s+m] = a; d[s:s+m] = c; s += m
    return A, d
def tree(n, rng):
    """random tree of theta steps: stage i continues an earlier stage (or 0) by one step with random length and diagonal entry; some rows are random combinations"""
    A = np.zeros((n, n), dtype=np.int64); d = np.zeros(n, dtype=np.int64); i2 = pow(2, -1, P)
    for i in range(1, n):
        j = rng.randrange(i); hh = rng.choice([1, 1, 2, -1, 3]); th = rng.choice([0, 0, i2, 1, 2])
        A[i] = A[j]; A[i, j] = (A[i, j]+hh*(1-th)) % P; A[i, i] = hh*th % P; d[i] = (d[j]+hh) % P
    return A % P, d % P

if __name__ == '__main__':
    if sys.argv[1:] == ['mod']:
        F = ModF(); stat = Counter(); rng = random.Random(5); cnt = 0
        def run(A, d, kmax):
            global cnt
            A, d, z = reach(F, A, d, np.ones(len(d), dtype=np.int64)); cnt += 1
            return check(F, A, d, z, kmax, stat)
        for th in (0, 1, 'mid', 'trap'):
            for M in range(2, 9):
                t, dm = run(*dsum([theta_chain(m, 1, th) for m in range(1, M+1)]), 8)
                print('extrapolation', th, 'steps 1..%d: type %s, dims' % (M, t), dm)
        for _ in range(150):
            parts = [theta_chain(rng.randint(1, 5), rng.choice([1, 1, 2, -1]) % P, rng.choice([0, 1, 'mid', 'trap'])) for _ in range(rng.randint(2, 7))]
            run(*dsum(parts), 8)
        for _ in range(500): run(*tree(rng.randint(8, 18), rng), 9)
        print('systems:', cnt)
    else:
        import mpmath; from mpmath import mpf
        mpmath.mp.dps = 120; stat = Counter()
        for fn in sys.argv[1:]:
            a, b = {}, {}
            for l in open(fn):
                t = l.split()
                if not t or t[0] not in 'ab': continue
                if t[0] == 'a': a[int(t[1])-1, int(t[2])-1] = mpf(t[3])
                else: b[int(t[1])-1] = mpf(t[2])
            n = max(b)+1; Z0 = mpf(0)
            A = np.array([[a.get((i, j), Z0) for j in range(n)] for i in range(n)], dtype=object); bb = np.array([b.get(i, Z0) for i in range(n)], dtype=object)
            assert all(A[i, j] == 0 for i in range(n) for j in range(i+1, n))
            c = A.sum(axis=1); one = np.array([mpf(1)]*n, dtype=object); p = int([x for x in fn.split('/')[-1].replace('.', '_').replace('lin', 'p').split('_') if x[0] == 'p' and x[1:].isdigit()][0][1:])
            name = fn.split('/')[-1]
            for end in (0, 1):
                F = NumF(25)
                if end == 0: AA, d, z = A, c, one
                else: AA, d, z = A.T[::-1, ::-1], (one-c)[::-1], bb[::-1]
                t, dm = check(F, AA, d, z, (p-1)//2, stat, name+(' rows' if end else ' columns'))
                print('%s %s: type %s, dims %s, smallest pivot %s, largest rejected %s' % (name, 'rows' if end else 'columns', t, dm, mpmath.nstr(F.lo, 3), mpmath.nstr(F.hi, 3)))
    print('no violation')
    big = Counter()
    for q, v in sorted((q, v) for q, v in stat.items() if isinstance(q, str)): print('%7d  %s' % (v, q))
    for q in stat:
        if not isinstance(q, str): _, g, h, K, N, t = q; big[g, h] = max(big[g, h], N)
    print('largest number of new stages by (g,h), N* in brackets:', ' '.join('(%d,%d):%d[%s]' % (g, h, v, N_gen(g, h) if g > 1 and h > 1 else '-') for (g, h), v in sorted(big.items()) if g < 6 and h < 6))
