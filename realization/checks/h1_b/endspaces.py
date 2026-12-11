"""Lemma I on spaces W = U_k(s) taken from the start ends of the record methods (numerical, mpmath) [N].
usage: python3 endspaces.py METHODFILE ORDER KLIST OUT.log      (KLIST like 6,7,8)
Start end: E_k = span{w(A,C)e : |w| <= k}; the polynomial of w(A,C)e is w(J,t)1 (well defined for 2k+1 <= p).
U_k(s) = polynomials of the columns of E_k that vanish at stages 1..s.  W1 = Q_1(W), b = dim Q_1(W) - x.
For each s with b >= 2, x >= 2b - 1 and no monomial in W: the nodes c with L_c != 0 (roots of the pencil
(T - cR) on Lambda, real or complex), L_c, N_c, and Lemma I (R injective on the direct sum of the N_c).
Ranks are numerical: a singular value counts as 0 if below TOL times the largest; the gaps are printed.
"""
import sys, random
import mpmath as mp
mp.mp.dps = 110
TOL = mp.mpf('1e-45')

def read(fn):
    A = {}; n = 0
    for line in open(fn):
        if line.startswith('#') or not line.strip(): continue
        f = line.split()
        if f[0] == 'a': i, j = int(f[1]), int(f[2]); A[(i - 1, j - 1)] = mp.mpf(f[3]); n = max(n, i)
        elif f[0] == 'b': n = max(n, int(f[1]))
    return n, A

def svd(M):
    U, S, V = mp.svd_r(M, full_matrices=True)
    return U, S, V

GAPS = []
def null_rows(M, ncols):
    """basis (list of vectors) of {v: M v = 0}; M is a list of rows of length ncols"""
    if not M: return [[mp.mpf(int(i == j)) for i in range(ncols)] for j in range(ncols)]
    A = mp.matrix(M)
    U, S, V = svd(A)
    sv = [S[i] for i in range(min(A.rows, A.cols))]
    smax = max([abs(s) for s in sv] + [mp.mpf(0)])
    r = sum(1 for s in sv if abs(s) > TOL * smax) if smax > 0 else 0
    kept = [abs(s) / smax for s in sv if abs(s) > TOL * smax] if smax > 0 else []
    rej = [abs(s) / smax for s in sv if abs(s) <= TOL * smax] if smax > 0 else []
    GAPS.append((min(kept) if kept else None, max(rej) if rej else None))
    return [[V[i, j] for j in range(ncols)] for i in range(r, ncols)]

def rank(M):
    if not M: return 0
    ncols = len(M[0])
    return ncols - len(null_rows(M, ncols))

def matT(M): return [list(r) for r in zip(*M)]
def matmul(A, B): return [[mp.fsum(a * b for a, b in zip(row, col)) for col in zip(*B)] for row in A]

def rowbasis(M):
    """orthonormal basis of the row space"""
    if not M: return []
    A = mp.matrix(M)
    U, S, V = svd(A)
    sv = [S[i] for i in range(min(A.rows, A.cols))]
    smax = max(abs(s) for s in sv)
    r = sum(1 for s in sv if abs(s) > TOL * smax)
    kept = [abs(s) / smax for s in sv if abs(s) > TOL * smax]; rej = [abs(s) / smax for s in sv if abs(s) <= TOL * smax]
    GAPS.append((min(kept) if kept else None, max(rej) if rej else None))
    return [[V[i, j] for j in range(A.cols)] for i in range(r)]

def Jp(v):  # coefficients on t^0..t^D -> J v (same length, top must vanish)
    out = [mp.mpf(0)] * len(v)
    for m in range(len(v) - 1): out[m + 1] = v[m] / (m + 1)
    return out
def tp(v):
    out = [mp.mpf(0)] * len(v)
    for m in range(len(v) - 1): out[m + 1] = v[m]
    return out

def start_end(n, A, k):
    """basis pairs (vector, polynomial coefficients t^0..t^(k+1)) of E_k"""
    c = [mp.fsum(A.get((i, j), 0) for j in range(i)) for i in range(n)]
    D = k + 2
    e = [mp.mpf(1)] * n; pe = [mp.mpf(1)] + [mp.mpf(0)] * (D - 1)
    basis = []; ortho = []
    def add(v, pol):
        w = list(v); nv = mp.sqrt(mp.fsum(x * x for x in v))
        for _ in range(2):
            for q in ortho:
                d = mp.fsum(a * b for a, b in zip(w, q)); w = [a - d * b for a, b in zip(w, q)]
        nw = mp.sqrt(mp.fsum(x * x for x in w))
        if nw > mp.mpf('1e-40') * nv:
            ortho.append([x / nw for x in w]); basis.append((v, pol)); return True
        return False
    add(e, pe); new = [(e, pe)]
    for lev in range(1, k + 1):
        nxt = []
        for v, pol in new:
            Av = [mp.fsum(A.get((r, s), 0) * v[s] for s in range(r)) for r in range(n)]
            Cv = [c[r] * v[r] for r in range(n)]
            for u, pu in ((Av, Jp(pol)), (Cv, tp(pol))):
                if add(u, pu): nxt.append((u, pu))
        new = nxt
    return basis

def W_at(basis, s, k):
    """U_k(s): rows = polynomials on t^1..t^(k+1)"""
    N = len(basis)
    M = [[basis[j][0][i] for j in range(N)] for i in range(s)]
    nul = null_rows(M, N)
    pols = [[mp.fsum(a[j] * basis[j][1][m] for j in range(N)) for m in range(k + 2)] for a in nul]
    rb = rowbasis(pols)
    for r in rb: assert abs(r[0]) < mp.mpf('1e-30'), 'constant term'
    return [r[1:] for r in rb]

def Jq(v):  # coords t^1..t^D
    out = [mp.mpf(0)] * len(v)
    for m in range(len(v) - 1): out[m + 1] = v[m] / (m + 2)
    return out
def tq(v):
    out = [mp.mpf(0)] * len(v)
    for m in range(len(v) - 1): out[m + 1] = v[m]
    return out

def lemmaI_num(W, rng):
    x = len(W); D = len(W[0])
    JW = [Jq(w) for w in W]; tW = [tq(w) for w in W]
    B = rowbasis(W + JW + tW); n = len(B)
    b = n - x
    # monomial in W?
    mono = any(rank(W + [[mp.mpf(int(i == a)) for i in range(D)]]) == x for a in range(D))
    res = dict(x=x, b=b, mono=mono)
    if b < 2 or x < 2 * b - 1 or mono: return res
    BT = matT(B)
    MW = matmul(W, BT); MJ = matmul(JW, BT); Mt = matmul(tW, BT)
    res['HJ'] = (rank(W + JW) == n)
    Lam = null_rows(MJ, n)              # b vectors of length n
    LamT = matT(Lam)
    A0 = matmul(Mt, LamT); B0 = matmul(MW, LamT)   # x x b
    roots = None
    for trial in range(2):
        G = [[mp.mpf(rng.randint(-9, 9)) for _ in range(x)] for _ in range(b)]
        GA = matmul(G, A0); GB = matmul(G, B0)
        # det(GA - c GB) as a polynomial of degree <= b: interpolate
        pts = [mp.mpf(i) for i in range(b + 1)]
        vals = [mp.det(mp.matrix(GA) - p * mp.matrix(GB)) for p in pts]
        # Newton -> monomial coefficients via solving Vandermonde
        V = mp.matrix([[p ** j for j in range(b + 1)] for p in pts])
        coef = mp.lu_solve(V, mp.matrix(vals))
        cs = [coef[j] for j in range(b + 1)]
        while len(cs) > 1 and abs(cs[-1]) < mp.mpf('1e-60') * max(abs(z) for z in cs): cs.pop()
        if len(cs) <= 1: rts = []
        else: rts = mp.polyroots(cs[::-1], maxsteps=400, extraprec=400)
        rts = list(rts)
        roots = rts if roots is None else [r for r in roots if any(abs(r - q) < mp.mpf('1e-30') for q in rts)]
    nodes = []
    for c in roots:
        P = [[A0[i][j] - c * B0[i][j] for j in range(b)] for i in range(x)]
        if abs(mp.im(c)) > mp.mpf('1e-30'):
            nodes.append(('complex', c)); continue
        c = mp.re(c)
        P = [[mp.re(v) for v in row] for row in P]
        z = null_rows(P, b)
        if z: nodes.append(('real', c, z))
    res['nodes'] = [mp.nstr(nd[1], 8) for nd in nodes]
    Ns = []; dims = []
    for nd in nodes:
        if nd[0] != 'real': continue
        c, z = nd[1], nd[2]
        Lc = matmul(z, Lam)            # rows: functionals (length n)
        m = len(Lc)
        MWL = matmul(MW, matT(Lc))     # x x m
        top = [[Mt[i][j] - c * MW[i][j] for j in range(n)] + [mp.mpf(0)] * m for i in range(x)]
        bot = [[MJ[i][j] for j in range(n)] + [-MWL[i][l] for l in range(m)] for i in range(x)]
        nn = null_rows(top + bot, n + m)
        Nc = rowbasis([v[:n] for v in nn]) if nn else []
        Ns += Nc; dims.append((mp.nstr(c, 6), m, len(Nc)))
    res['LN'] = dims
    tot = len(Ns)
    rk = rank(matT(matmul(MW, matT(Ns)))) if Ns else 0
    res['sumN'] = tot; res['rk'] = rk; res['ok'] = (rk == tot)
    return res

def main():
    fn, p, ks, outfn = sys.argv[1], int(sys.argv[2]), [int(v) for v in sys.argv[3].split(',')], sys.argv[4]
    rng = random.Random(1)
    n, A = read(fn)
    out = open(outfn, 'w')
    def log(s): out.write(s + '\n'); out.flush()
    log('# %s p=%d stages=%d' % (fn.split('/')[-1], p, n))
    for k in ks:
        if 2 * k + 1 > p: log('# k=%d skipped (2k+1 > p)' % k); continue
        basis = start_end(n, A, k)
        log('# k=%d dim E_k=%d' % (k, len(basis)))
        prev = None
        for s in range(1, n + 1):
            del GAPS[:]
            W = W_at(basis, s, k)
            if not W: log('k=%d s=%d x=0' % (k, s)); break
            key = len(W)
            r = lemmaI_num(W, rng)
            g = [gg for gg in GAPS]
            kept = min([a for a, bb in g if a is not None] or [mp.mpf(1)]); rej = max([bb for a, bb in g if bb is not None] or [mp.mpf(0)])
            log('k=%d s=%d %s gap kept>=%s rejected<=%s' % (k, s, {kk: v for kk, v in r.items()}, mp.nstr(kept, 3), mp.nstr(rej, 3)))

if __name__ == '__main__':
    main()
