"""Own implementation (tools.py not read). Everything modulo the prime P; systems are normalized to z = 1, c = A1.
Rows are found by solving linear systems on the closed stacked columns, so each claim 'a row exists' is tested."""
import sys, os, json, random
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(HERE, ".."))
from sympy import isprime
def _sq(a, P):
    r = pow(a % P, (P + 1) // 4, P); return r if r * r % P == a % P else None
def find_prime(start):
    P = start
    while True:
        P -= 1
        if P % 4 != 3 or not isprime(P): continue
        r3, r7 = _sq(3, P), _sq(7, P)
        if r3 is None or r7 is None: continue
        for s7 in (r7, P - r7):
            al = _sq((7 + 2 * s7) * pow(21, -1, P), P)
            if al is None: continue
            be = r3 * s7 * pow(21 * al, -1, P) % P            # alpha beta = sqrt(21)/21
            assert (be * be * 21 - (7 - 2 * s7)) % P == 0
            return P, r3, s7, al, be
P, R3, R7, AL, BE = find_prime(2 ** 31 - 2000)
inv = lambda x: pow(int(x) % P, -1, P)
def mm(X, Y):
    """X Y mod P for int64 arrays with entries in [0,P)"""
    X = np.asarray(X, np.int64); Y = np.asarray(Y, np.int64)
    return ((X @ (Y & 0xFFFF)) % P + ((X @ (Y >> 16)) % P) * 65536) % P
def rref(M):
    """reduced row echelon form, rows with pivots, pivot list"""
    M = np.array(M, np.int64) % P; r = 0; piv = []
    for j in range(M.shape[1]):
        if r == M.shape[0]: break
        nz = np.flatnonzero(M[r:, j])
        if len(nz) == 0: continue
        q = r + nz[0]
        if q != r: M[[r, q]] = M[[q, r]]
        M[r] = M[r] * inv(M[r, j]) % P
        f = M[:, j].copy(); f[r] = 0; i = np.flatnonzero(f)
        if len(i): M[i] = (M[i] - f[i, None] * M[r][None, :] % P) % P
        piv.append(j); r += 1
    return M[:r], piv
IV = np.array([0] + [inv(i) for i in range(1, 400)], np.int64)
def polyJ(H): R = np.zeros_like(H); R[:, 1:] = H[:, :-1] * IV[1:H.shape[1]] % P; return R
def polyT(H): R = np.zeros_like(H); R[:, 1:] = H[:, :-1]; return R
def closure(A, kmax, c=None, z=None):
    """list over j <= kmax of (rref of span{(w(A,C)z | w(J,t)1)}, pivots); width of the polynomial part kmax+2"""
    A = np.array(A, np.int64) % P; n = len(A); assert not np.triu(A).any()
    if c is None: c = A.sum(1) % P
    z = np.ones(n, np.int64) if z is None else np.array(z, np.int64)
    L = kmax + 2; v = np.zeros((1, n + L), np.int64); v[0, :n] = z; v[0, n] = 1
    B, piv = rref(v); out = [(B, piv)]
    for j in range(kmax):
        S, H = B[:, :n], B[:, n:]
        new = np.vstack([B, np.hstack([mm(S, A.T), polyJ(H)]), np.hstack([S * c % P, polyT(H)])])
        B, piv = rref(new); out.append((B, piv))
    return out
def profile(A, kmax):
    """(dim E_j, unique polynomials at j) for j <= kmax, from A alone"""
    n = len(A); return [(sum(q < n for q in pv), all(q < n for q in pv)) for _, pv in closure(A, kmax)]
def order(A, b, pmax):
    """largest p <= pmax such that all caterpillar conditions of order <= p hold; uses A and b only.
    b.x = integral of the polynomial is tested on a basis of the span of all (w1 | polynomial), |w| <= p-1."""
    n = len(A); b = np.array(b, np.int64) % P; cl = closure(A, pmax - 1); L = cl[0][0].shape[1] - n
    g = np.concatenate([b, (-IV[1:L + 1]) % P])[:, None]; p = 0
    for B, _ in cl:
        if mm(B, g).any(): break
        p += 1
    return p
def Uspace(level, n):
    B, pv = level; return np.array([r[n:] for r, q in zip(B, pv) if q >= n], np.int64).reshape(-1, B.shape[1] - n)
def solve_row(level, n, mu, rnd, theta=True):
    """row r on the stages with r.(stage part) = mu(polynomial) on the given level; random null row added if theta.
    Raises if mu does not vanish on U (no such row)."""
    B, pv = level; L = B.shape[1] - n; mu = np.array(list(mu) + [0] * (L - len(mu)), np.int64) % P
    val = mm(B[:, n:], mu[:, None])[:, 0]
    r = np.zeros(n, np.int64); ps = [(i, q) for i, q in enumerate(pv) if q < n]
    for i, q in enumerate(pv): assert q < n or val[i] == 0, "functional not available"
    free = [q for q in range(n) if q not in set(pv)]
    if theta and free:
        t = np.array([rnd.randrange(P) for _ in free], np.int64); r[free] = t
        corr = mm(B[:, free], t[:, None])[:, 0]
    else: corr = np.zeros(len(pv), np.int64)
    for i, q in ps: r[q] = (val[i] - corr[i]) % P
    return r
def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b): r[i + j] = (r[i + j] + x * y) % P
    return r
class Sys:
    def __init__(s, A): s.A = [[int(x) % P for x in r[:i]] for i, r in enumerate(A)]; s.c = [sum(r) % P for r in s.A]; s.zero_z = 0
    def full(s): n = len(s.c); return np.array([r + [0] * (n - len(r)) for r in s.A], np.int64)
    def add(s, x, j, nu, rnd, theta):
        """Lemma 1 of LOWER: stage with node x, order j, functional nu (values on t^0..t^j)"""
        n = len(s.c); lev = closure(s.full(), j - 1)[j - 1]
        g = solve_row(lev, n, [nu[d + 1] * IV[d + 1] % P for d in range(j)], rnd, theta)
        mp = solve_row(lev, n, [(x * nu[d] - nu[d + 1]) % P for d in range(j)], rnd, theta)
        m = [int(a) * inv(cv - x) % P for a, cv in zip(mp, s.c)]      # fails if x is an old node
        z = (nu[0] + sum(m)) % P; assert z != 0, "z_s = 0"
        row = (g + mm(np.array([m], np.int64), s.full())[0]) % P; iz = inv(z)
        s.A.append([int(a) * iz % P for a in row]); s.c.append(sum(s.A[-1]) % P); assert s.c[-1] == x
def layer(s, f, v, tau, rnd, theta=True, nodes=None):
    """layer with v-f stages, orders f+1,..,tau,tau,.., functionals psi p; psi random among the admissible ones"""
    n = len(s.c); w = v - f; assert tau >= f + 1 or w == 0; cl = closure(s.full(), tau)
    o = [None] + [min(f + u, tau) for u in range(1, w + 1)]; cons = []
    for u in range(2, w + 1):
        for g in Uspace(cl[o[u] - 1], n):
            Jg = [0] + [int(x) * int(IV[d + 1]) % P for d, x in enumerate(g)]
            while len(Jg) > 1 and Jg[-1] == 0: Jg.pop()
            for b in range(w - u + 1):
                q = [0] * b + Jg; assert len(q) <= v + 1; cons.append(q + [0] * (v + 1 - len(q)))
    R, pv = rref(cons) if cons else (np.zeros((0, v + 1), np.int64), [])
    psi = [rnd.randrange(P) for _ in range(v + 1)]
    for r, q in zip(R, pv): psi[q] = 0
    for r, q in zip(R, pv): psi[q] = -sum(int(a) * b for i, (a, b) in enumerate(zip(r, psi)) if i != q and i not in pv) % P
    xs = [None] + [rnd.randrange(1, P) for _ in range(w)]
    p = {w: [1]}
    for u in range(w, 0, -1): p[u - 1] = pmul(p[u], [-xs[u] % P, 1])
    for u in range(1, w + 1):
        nu = [sum(a * psi[d + i] for i, a in enumerate(p[u])) % P for d in range(o[u] + 1)]
        s.add(xs[u], o[u], nu, rnd, theta)
def front(s, kmax):
    f = -1
    for d, ok in profile(s.full(), kmax):
        if not ok: break
        f += 1
    return f
# ---------------------------------------------------------------- starting systems
def base_method(name):
    import lib
    from fractions import Fraction
    if name == "butcher": A, b = lib.butcher67(); p = 6
    elif name == "cv":
        A, b = lib.cooper_verner(R3 * R7 % P, lambda a, d: a * inv(d) % P); p = 8
    else:
        g = [1, R3, R7, R3 * R7 % P, AL, BE, R7 * AL % P, R7 * BE % P]; vv = []
        for l in open(os.path.join(ROOT, "data", "stepanov15_order10.txt")):
            if l.strip(): q = [int(x) for x in l.split()]; vv.append(sum(x * y for x, y in zip(q[:8], g)) * inv(q[8]) % P)
        A, b = lib.tri(vv[30:] + vv[15:30], 15); p = 10
    red = lambda x: x.numerator * inv(x.denominator) % P if isinstance(x, Fraction) else int(x) % P
    A = [[red(x) for x in r] for r in A]; b = [red(x) for x in b]; assert order(A, b, p + 1) == p
    return A, b
def compress(A, m):
    """earliest independent rows of X_m; B = P A L"""
    A = np.array(A, np.int64) % P; n = len(A); X = closure(A, m)[m][0][:, :n]      # rows span E_m
    # earliest independent coordinates = pivots of the rref of the rows
    R, pv = rref(X); Lm = R.T                                                  # x = Lm x[pv] on E_m
    return mm(A[pv], Lm), pv
def build_seq(entry, k, rnd, theta=True, verbose=False):
    n, base, seq = entry
    if base == "one": s = Sys([[0]])
    else: nm, m = base.split("@"); A, _ = base_method(nm); s = Sys(compress(A, int(m))[0])
    hist = [(front(s, k + 1), 10 ** 6)]      # (real top, virtual top) of the earlier layers
    for f, v in seq:
        fr = front(s, f + 1); assert fr >= f, (fr, f)
        tau = max([f + 1] + [min(k, v, t + 1) for t, u in hist if u >= v - 1])      # psi J = sum psi' q needs tau' >= tau-1, v' >= v-1
        done = False
        while not done:
            save = ([r[:] for r in s.A], s.c[:])
            try: layer(s, f, v, tau, rnd, theta); done = True
            except AssertionError as ex:
                if "not available" not in str(ex) or tau == f + 1: raise
                s.A, s.c = save; tau -= 1
        if verbose: print("   layer f,v,tau", f, v, tau, "front now", front(s, k + 1))
        hist.append((tau, v))
    return s
# ---------------------------------------------------------------- joining (Theorem 2)
def coef_rows(A, e, rnd, theta=True):
    """matrix (e+1) x n: row d gives the coefficient of t^d of the polynomial of every column in E_e"""
    n = len(A); lev = closure(A, e)[e]; assert all(q < n for q in lev[1]), "not admissible"
    return np.array([solve_row(lev, n, [int(i == d) for i in range(e + 1)], rnd, theta) for d in range(e + 1)])
def join(A1, e1, A2, e2, rnd, theta=True, h1=None, h2=None):
    """order e1+e2+2. Returns A, b (ordinary tableau, z = 1) and z before rescaling. Raises if some z_s = 0."""
    h1 = h1 or rnd.randrange(1, P); h2 = h2 or rnd.randrange(1, P)
    A1 = np.array(A1, np.int64) * h1 % P; At = np.array(A2, np.int64) * h2 % P; n1, n2 = len(A1), len(At)
    c1 = A1.sum(1) % P; ct = At.sum(1) % P
    Phi = coef_rows(A1, e1, rnd, theta); Bt = coef_rows(At, e2, rnd, theta)          # Phi[:,v] = phi(e_v)
    S2 = At.T[::-1, ::-1].copy(); c2 = (1 - ct[::-1]) % P
    # y(t^m) : functional on row polynomials g(t) = G(1-t): integral g t^m = sum_d G_d B(d+1, m+1)
    from math import factorial
    beta = lambda a, b: factorial(a) * factorial(b) % P * inv(factorial(a + b + 1)) % P      # int s^a (1-s)^b
    Y = np.array([[beta(d, m) for d in range(e2 + 1)] for m in range(e1 + 2)], np.int64)
    Y = mm(Y, Bt)[:, ::-1]                                                           # Y[m] = y(t^m), reflected order
    ph = np.vstack([Phi, np.zeros((1, n1), np.int64)])                               # degrees 0..e1+1
    tph = np.zeros_like(ph); tph[1:] = ph[:-1]; jph = np.zeros_like(ph); jph[1:] = ph[:-1] * IV[1:e1 + 2, None] % P
    RA = mm(Y.T, (jph - mm(ph, A1)) % P); RC = mm(Y.T, (tph - ph * c1 % P) % P)
    W = np.zeros((n2, n1), np.int64)
    for s in range(n2):
        for v in range(n1):
            if c2[s] != c1[v]: W[s, v] = int(RC[s, v]) * inv(c2[s] - c1[v]) % P
            else: assert not RC[s].any(), "common node at a stage with R != 0"; W[s, v] = rnd.randrange(1, P)   # free entry
    RA = (RA + mm(W, A1) - mm(S2, W)) % P
    n = n1 + n2; A = np.zeros((n, n), np.int64); A[:n1, :n1] = A1; A[n1:, :n1] = RA; A[n1:, n1:] = S2
    c = np.concatenate([c1, c2]); z = np.concatenate([np.ones(n1, np.int64), W.sum(1) % P])
    b = np.concatenate([(mm(IV[None, 1:e1 + 2], Phi)[0] - W.sum(0)) % P, np.ones(n2, np.int64)])
    assert (mm(A, z[:, None])[:, 0] == c * z % P).all()
    return A, b, c, z
def normalize(A, b, c, z):
    iz = np.array([inv(x) for x in z], np.int64); A = (A * z % P) * iz[:, None] % P
    assert (A.sum(1) % P == c).all(); return A, b * z % P
def zero_units(A, e):
    """stages s whose unit column lies in F_e"""
    n = len(A); B, pv = closure(A, e)[e]; out = []
    for s in range(n):
        u = np.zeros(B.shape[1], np.int64); u[s] = 1
        R, p2 = rref(np.vstack([B, u])); 
        if len(p2) == len(pv): out.append(s)
    return out

def join_repaired(A1, e1, A2, e2, rnd):
    """Theorem 2 with the repair of z_s = 0 (no auxiliary stage): same-node stages inside the second part, and
    otherwise at most two node coincidences with the first part, produced by the choice of h1, h2."""
    A1 = np.array(A1); A2 = np.array(A2); c1 = A1.sum(1) % P; ct = A2.sum(1) % P; n2 = len(A2); Z = set(zero_units(A2, e2))
    need = []                                              # nodes of At for which a coincidence is needed
    for s in sorted(Z, reverse=True):                      # the reflected order
        if ct[s] in need: continue
        later = [q for q in range(s + 1, n2) if ct[q] == ct[s]]
        if not later: need.append(ct[s])
    assert len(need) <= 2, f"{len(need)} nodes need a coincidence"
    for nd in need: assert all(q in Z for q in range(n2) if ct[q] == nd)
    while True:
        h1, h2 = rnd.randrange(1, P), rnd.randrange(1, P)
        vs = rnd.sample([x for x in sorted(set(c1.tolist())) if x], len(need)) if len(need) < len(set(c1.tolist())) else None
        if len(need) == 1: h1 = (1 - h2 * int(need[0])) * inv(vs[0]) % P
        if len(need) == 2:                                 # h1 v_i + h2 n_i = 1
            D = (vs[0] * int(need[1]) - vs[1] * int(need[0])) % P
            if D == 0: continue
            h1 = (int(need[1]) - int(need[0])) * inv(D) % P; h2 = (vs[0] - vs[1]) * inv(D) % P
        if h1 and h2: break
    A, b, c, z = join(A1, e1, A2, e2, rnd, True, h1, h2); n1 = len(A1); rep = 0
    for s in range(n1, len(A)):
        if z[s] == 0:
            q = next(q for q in range(n1, s) if c[q] == c[s] and z[q]); rep += 1      # x_s -> x_s + x_q
            A[s] = (A[s] + A[q]) % P; A[:, q] = (A[:, q] - A[:, s]) % P; b[q] = (b[q] - b[s]) % P; z[s] = z[q]
            assert not np.triu(A).any()
    return (*normalize(A, b, c, z), dict(units=len(Z), coincidences=len(need), same_node=rep))
