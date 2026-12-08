"""Own test of (b), (c), (e), Lemmas 3, 4, 5 of dirk/lower2/NOTES.md, with ALL windows, on stored DIRK methods [N] and on
openings modulo a prime printed by openN (PRINT=1) [M].  From the definitions; nothing from test_rules.py or dims.py is used.
usage: python3 rules.py num ORDER FILE...      or      ./openN ... | python3 rules.py mod"""
import sys, collections
from mpmath import mp, mpf
class Num:
    tol = mpf(10)**-45
    def zero(s, x): return abs(x) < s.tol
    def inv(s, x): return 1/x
    def red(s, x): return x
    size = staticmethod(abs)
class Mod:
    def __init__(s, P): s.P = P
    def zero(s, x): return x % s.P == 0
    def inv(s, x): return pow(x, -1, s.P)
    def red(s, x): return x % s.P
    size = staticmethod(lambda x: 1 if x else 0)

def colspace(R, vecs, n):
    """reduced echelon basis by first nonzero position: dict pivot -> column"""
    vecs = [v[:] for v in vecs]; out = {}
    for i in range(n):
        if not vecs: break
        j = max(range(len(vecs)), key=lambda j: R.size(vecs[j][i]))
        if R.zero(vecs[j][i]):
            for v in vecs: v[i] = v[i]*0
            continue
        p = vecs.pop(j); iv = R.inv(p[i]); p = [R.red(x*iv) for x in p]
        for v in list(vecs)+list(out.values()):
            f = v[i]
            if f != 0:
                for k in range(i, n): v[k] = R.red(v[k]-f*p[k])
                v[i] = v[i]*0
        out[i] = p
        nv = []
        for v in vecs:
            m = max(R.size(x) for x in v)
            if m == 0 or R.zero(m): continue
            if isinstance(R, Num): v = [x/m for x in v]
            nv.append(v)
        vecs = nv
    return out

class Rank:                                   # incremental rank of vectors
    def __init__(s, R): s.R = R; s.b = []
    def add(s, v):
        v = v[:]; R = s.R
        for c, w in s.b:
            f = v[c]
            if f != 0: v = [R.red(x-f*y) for x, y in zip(v, w)]
        c = max(range(len(v)), key=lambda j: R.size(v[j]))
        if R.zero(v[c]): return False
        iv = R.inv(v[c]); s.b.append((c, [R.red(x*iv) for x in v])); return True

def test(R, A, D, z, typ, kmax, opening, C):
    """kmax: largest k tested.  opening: only the first stages are known, so 'exactly K new stages' is not tested"""
    n = len(z); o = 1 if typ == 'O' else 0
    mul = lambda v: [R.red(sum(A[i][j]*v[j] for j in range(i+1))) for i in range(n)]
    pw = [z]
    for j in range(kmax+4): pw.append([R.red(x*y) for x, y in zip(D, pw[-1])])
    F = {0: {}}
    for k in range(1, kmax+3):
        gen = list(F[k-1].values()); gen = gen+[mul(v) for v in gen]+[[R.red(x*y) for x, y in zip(D, v)] for v in gen]
        a = mul(pw[k-1]); gen.append([R.red(k*x-y) for x, y in zip(a, pw[k])]); F[k] = colspace(R, gen, n)
    order = [max(j for j in F if i not in F[j]) for i in range(n)]
    def row(j, i): return [(-f[i], p) for p, f in F[j].items() if p < i]+[(1, i)]
    def act(r, col): return R.red(sum(c*col[p] for c, p in r))
    for k in range(3, kmax+1):
        st = [i for i in range(o, n) if order[i] >= k]
        kind = {i: 'a' if order[i] == k else 'b' if order[i] == k+1 else 'c' for i in st}
        C['k tested'] += 1
        ne = [i for i in st if kind[i] != 'a']
        if ne: assert kind[ne[0]] == 'b', 'fact (b)'
        zr = {i: [act(row(k, i), pw[j]) for j in range(o, k+1)] for i in st}
        wr = {i: [act(row(k+1, i), pw[j]) for j in range(o, k+2)] for i in ne}
        if isinstance(R, Num):
            for d in (zr, wr):
                for i in d: m = max([abs(x) for x in d[i]]+[mpf(10)**-30]); d[i] = [x/m for x in d[i]]
        K = k+1-o
        for lo in range(K):
            for hi in range(lo+1, K+1):                   # window: indices lo..hi-1 of T_k, lo..hi of T_(k+1)
                full = (lo, hi) == (0, K); dim = hi-lo
                rz, rw = Rank(R), Rank(R); kap = 0; U = dim; X = True
                ex = bl = 0; hasb = False; nb = 0; nV1 = 0; UU = dim
                for i in st:
                    t = kind[i]; gz = rz.add(zr[i][lo:hi]); gw = rw.add(wr[i][lo:hi+1]) if t != 'a' else False
                    U0 = U; U -= gz; kap0 = kap; kap += gz-gw; Xold = X
                    if not gz: X = False
                    if t != 'a': assert gw or not gz, 'Z grows without W'
                    if U > 0: assert kap >= 0, 'kappa'
                    if full and Xold and not X: assert t == 'a' or gw, 'fact (c)'; C['X begins'] += 1
                    if t == 'b': nb += 1
                    if t != 'a': nV1 += 1
                    if full and X and nb == 1: assert nV1 <= 3, 'Lemma 5'; C['Lemma 5, %d rows' % nV1] += 1
                    if full and X and order[i] >= k+2: assert R.zero(A[i][i]), 'Lemma 3'; C['Lemma 3'] += 1
                    if t == 'a' or (gw and not gz): ex = bl = 0; hasb = False; continue
                    if t == 'b': hasb = True; ex = 0; bl += gz
                    else: ex += gz; bl += gz
                    if U0 == 0 or not gz: continue
                    name = 'full' if full else 'window'
                    if t == 'c':
                        assert ex <= 2*kap+1, 'Lemma 4 (i)'
                        if full and X: assert ex <= 2*kap, 'Lemma 4 (i), X = 0'
                        C['%s: exact block, kappa %d, dim %d' % (name, kap, ex)] += 1
                    if kap == 0:
                        assert bl <= (1 if U > 0 or not hasb else 2), 'Lemma 4 (ii)'
                        C['%s: block, kappa 0, dim %d%s' % (name, bl, '' if U else ', U = 0')] += 1
                if not opening: assert U == 0, 'fact (e)'
    return [len(F[k]) for k in range(1, kmax+3)]

def load(fn):
    A, b = {}, {}
    for l in open(fn):
        w = l.split()
        if w and w[0] == 'a': A[int(w[1]), int(w[2])] = mpf(w[3])
        if w and w[0] == 'b': b[int(w[1])] = mpf(w[2])
    n = max(b); return [[A.get((i+1, j+1), mpf(0)) for j in range(n)] for i in range(n)], [b.get(i+1, mpf(0)) for i in range(n)]

def diagonal(R, A, D, z):
    """change to a basis of eigenrows of D, one ending at each stage (lower triangular change of basis T)"""
    n = len(z); P = R.P; T = [[int(i == j) for j in range(n)] for i in range(n)]
    for i in range(n):                                    # y = T[i]: y D = D[i][i] y, y_i = 1; solve from the right
        la = D[i][i]
        for j in range(i-1, -1, -1):
            s = sum(T[i][l]*D[l][j] for l in range(j+1, i+1)) % P; d = (la-D[j][j]) % P
            if d: T[i][j] = s*pow(d, -1, P) % P
            else: assert s == 0, 'D not diagonalizable'
    I = [[int(i == j) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i): I[i] = [(a-T[i][j]*b) % P for a, b in zip(I[i], I[j])]
    mm = lambda X, Y: [[sum(a*Y[l][j] for l, a in enumerate(r) if a) % P for j in range(n)] for r in X]
    A2, D2 = mm(mm(T, A), I), mm(mm(T, D), I)
    assert all(D2[i][j] == 0 for i in range(n) for j in range(n) if i != j) and all(A2[i][j] == 0 for i in range(n) for j in range(i+1, n))
    return A2, [D2[i][i] for i in range(n)], [sum(a*b for a, b in zip(r, z)) % P for r in T]

if __name__ == '__main__':
    C = collections.Counter()
    if sys.argv[1] == 'num':
        mp.dps = 105; p = int(sys.argv[2])
        for fn in sys.argv[3:]:
            A, b = load(fn); n = len(b); c = [mp.fsum(r) for r in A]
            for side in ('left', 'right'):
                if side == 'left': T = (A, c, [mpf(1)]*n)
                else: T = ([[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)], [1-c[n-1-i] for i in range(n)], [b[n-1-i] for i in range(n)])
                assert abs(T[0][0][0]) < 1e-75 and abs(T[1][0]) < 1e-75          # origin row e_1: type O
                print(fn.split('/')[-1], side, 'd_1.. =', test(Num(), *T, 'O', p//2, False, C), flush=True)
    else:
        m = 0
        for l in sys.stdin:
            if not l.startswith('OPEN'): continue
            x = list(map(int, l.split()[1:])); P, n = x[:2]; x = x[2:]; R = Mod(P)
            A = [[x[i*n+j] for j in range(n)] for i in range(n)]; Dm = [[x[n*n+i*n+j] for j in range(n)] for i in range(n)]; z = x[2*n*n:]; A, D, z = diagonal(R, A, Dm, z)
            test(R, A, D, z, 'N', min(6, P-5), True, C); m += 1
        print(m, 'openings of type N')
    print('no violation;', dict(sorted(C.items())))
