"""myclosure.py (checker A of growth14): independent implementation of the closure test of growth14 NOTES 3.1, written from the
NOTES text only (not from closure.py).  Reformulation used here (proved in CHECK.md, item P4): for a node c and g in S,
an f with (a), (b) exists iff g vanishes on K_c = {w in W: Jw in (t-c)W}; f is then unique modulo
Phi_c = Ann(JW + (t-c)W); and (c) says g in G_c = Ann((J+t-c)W).  So the new functionals at c are
    Phi_c + { f_g : g in S, g in G_c, g = 0 on K_c }.
Fields: GF(P) (all c in F_P) or Q (Fractions; c from a given list).
Usage:
  python3 -B myclosure.py fam P k0 k1 xmin nchmin nchmax JR LR XIS     family of chains E_n(xi) as in NOTES 3.2 (XIS like 0,3,7,11)
  python3 -B myclosure.py one P|Q k "[(xi,j0,L),...]" [nodes]            one configuration (nodes: list for Q, default all of F_P)"""
import sys, itertools, ast
from fractions import Fraction

class Field:
    def __init__(self, P):
        self.P = P
    def norm(self, a):
        return a % self.P if self.P else Fraction(a)
    def inv(self, a):
        return pow(a, self.P - 2, self.P) if self.P else 1 / Fraction(a)
    def frac(self, num, den):
        return self.norm(num) * self.inv(self.norm(den)) % self.P if self.P else Fraction(num, den)

def echelon(F, rows):
    """reduced row echelon form; returns (basis rows, pivot columns)"""
    M = [[F.norm(v) for v in r] for r in rows]; piv = []; r = 0
    n = len(M[0]) if M else 0
    for col in range(n):
        p = next((i for i in range(r, len(M)) if M[i][col] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]
        iv = F.inv(M[r][col]); M[r] = [F.norm(v * iv) for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col] != 0:
                fct = M[i][col]; M[i] = [F.norm(a - fct * b) for a, b in zip(M[i], M[r])]
        piv.append(col); r += 1
    return M[:r], piv

def kernel(F, rows, n):
    """basis of {v in F^n : row . v = 0 for all rows}"""
    if not rows: return [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    R, piv = echelon(F, rows); out = []
    for fc in range(n):
        if fc in piv: continue
        v = [0] * n; v[fc] = 1
        for row, pc in zip(R, piv): v[pc] = F.norm(-row[fc])
        out.append(v)
    return out

def rank(F, rows): return len(echelon(F, rows)[0]) if rows else 0

def transpose(M, ncols):
    return [[M[i][j] for i in range(len(M))] for j in range(ncols)]

# polynomials: dicts or lists of coefficients of t^1..t^D (index m-1 <-> t^m)
def func_E(F, n, xi, D):
    """the functional E_n(xi) on V_D as a coefficient row: n >= 0: (J^n p)(xi); n < 0: p^(-n)(xi)"""
    row = []
    for m in range(1, D + 1):
        if n >= 0:
            num, den = 1, 1
            for q in range(m + 1, m + n + 1): den *= q          # J^n t^m = m!/(m+n)! t^(m+n)
            row.append(F.norm(F.frac(num, den) * F.norm(xi) ** (m + n)))
        else:
            i = -n
            if m < i: row.append(0); continue
            num = 1
            for q in range(m - i + 1, m + 1): num *= q             # d^i t^m = m!/(m-i)! t^(m-i)
            row.append(F.norm(num * F.norm(xi) ** (m - i)) if m > i else F.norm(num))
    return row

def opJ(F, p):  # integral from 0, p in V_D -> V_(D+1)
    return [0] + [F.norm(F.frac(1, m + 1) * a) for m, a in enumerate(p, start=1)]
def opT(F, p):
    return [0] + list(p)
def pad(p, D): return list(p) + [0] * (D - len(p))

def coords(F, basis, v):
    """coordinates of v in the basis (list of vectors); raises if v not in the span"""
    n = len(basis); L = len(v)
    rows = [[basis[i][j] for i in range(n)] + [v[j]] for j in range(L)]
    R, piv = echelon(F, rows)
    if n in piv: raise ValueError('not in span')
    out = [0] * n
    for row, pc in zip(R, piv): out[pc] = row[n]
    return out

def spaces(F, k, chains):
    D = k + 2   # ambient: polynomials of degree <= k+2 (enough for J, t of V_(k+1)... we only need V_(k+1) plus images of W)
    lev1 = [func_E(F, j, xi, k + 1) for xi, j0, L in chains for j in range(j0, j0 + L)]
    lev0 = [func_E(F, j, xi, k) for xi, j0, L in chains for j in range(j0, j0 + L + 1)]
    W = kernel(F, lev0, k); W1 = kernel(F, lev1, k + 1)
    W = [pad(w, D) for w in W]; W1 = [pad(w, D) for w in W1]
    return W, W1, D

def has_monomial(F, W, D):
    if not W: return False
    r = rank(F, W)
    return any(rank(F, W + [[1 if i == m else 0 for i in range(D)]]) == r for m in range(D))

def closure(F, W, W1, D, nodes, verbose=False):
    x, n1 = len(W), len(W1)
    try:
        Jc = [coords(F, W1, pad(opJ(F, w[:D - 1]), D)) for w in W]
        Tc = [coords(F, W1, pad(opT(F, w[:D - 1]), D)) for w in W]
        Ic = [coords(F, W1, w) for w in W]
    except ValueError:
        return None     # Q_1(W) not in W1
    for w in W: assert w[D - 1] == 0
    S = []
    rnd = 0
    while True:
        newvecs = list(S); used = []
        for c in nodes:
            Tm = [[F.norm(a - c * b) for a, b in zip(tr, ir)] for tr, ir in zip(Tc, Ic)]           # (t-c)w_i in W1 coords
            Phi = kernel(F, Jc + Tm, n1)                                                          # Ann(JW + (t-c)W)
            G = kernel(F, [[F.norm(a + b) for a, b in zip(jr, tr)] for jr, tr in zip(Jc, Tm)], n1)  # Ann((J+t-c)W)
            # K_c: lambda in F^x with sum lambda_i J w_i = sum mu_i (t-c) w_i
            KK = kernel(F, transpose([list(r) for r in Jc] + [[F.norm(-v) for v in r] for r in Tm], n1), 2 * x)
            K = [v[:x] for v in KK]
            cand = []
            if S:
                # g = sum a_l S_l ; conditions: g in G_c (g kills (J+t-c)w_i), g kills K_c elements (as elements of W)
                rows = []
                for jr, tr in zip(Jc, Tm):
                    u = [F.norm(a + b) for a, b in zip(jr, tr)]
                    rows.append([F.norm(sum(Sl[q] * u[q] for q in range(n1))) for Sl in S])
                for lam in K:
                    u = [F.norm(sum(lam[i] * Ic[i][q] for i in range(x))) for q in range(n1)]
                    rows.append([F.norm(sum(Sl[q] * u[q] for q in range(n1))) for Sl in S])
                for a in kernel(F, rows, len(S)):
                    g = [F.norm(sum(a[l] * S[l][q] for l in range(len(S)))) for q in range(n1)]
                    # f with f(J w_i) = g(w_i), f((t-c) w_i) = 0
                    rhs = [F.norm(sum(g[q] * Ic[i][q] for q in range(n1))) for i in range(x)] + [0] * x
                    A = Jc + Tm
                    aug = [list(A[i]) + [rhs[i]] for i in range(2 * x)]
                    R, piv = echelon(F, aug)
                    assert n1 not in piv, 'inconsistent: g kills K_c but no f exists'
                    f = [0] * n1
                    for row, pc in zip(R, piv): f[pc] = row[n1]
                    cand.append(f)
            before = rank(F, newvecs)
            newvecs += Phi + cand
            r = rank(F, newvecs)
            if r > before: used.append((c, r - before))
        R, _ = echelon(F, newvecs) if newvecs else ([], [])
        if verbose: print('  round', rnd, 'dim', len(R), 'nodes enlarging:', used[:12], '...' if len(used) > 12 else '')
        rnd += 1
        if len(R) == len(S): return len(S)
        S = R

def run_one(F, k, chains, nodes, verbose=True):
    W, W1, D = spaces(F, k, chains)
    x, b = len(W), len(W1) - len(W)
    if has_monomial(F, W, D): return x, b, 'monomial'
    cd = closure(F, W, W1, D, nodes, verbose)
    return x, b, cd

if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'one':
        P = 0 if sys.argv[2] == 'Q' else int(sys.argv[2]); F = Field(P)
        k = int(sys.argv[3]); chains = ast.literal_eval(sys.argv[4])
        nodes = ast.literal_eval(sys.argv[5]) if len(sys.argv) > 5 else list(range(P))
        x, b, cd = run_one(F, k, chains, [F.norm(c) for c in nodes])
        print('field', P or 'Q', 'k', k, chains, 'nodes', nodes if len(nodes) < 20 else 'all of F_P', '-> x=%s b=%s closure=%s' % (x, b, cd),
              'KILLED' if cd == x + b else '')
    else:
        P, k0, k1, xmin, nchmin, nchmax, JR, LR = map(int, sys.argv[2:10]); XI = ast.literal_eval('(' + sys.argv[10] + ',)')
        F = Field(P); nodes = list(range(P)); best = {}; seen = set(); ntest = 0
        for k in range(k0, k1 + 1):
            for nch in range(nchmin, nchmax + 1):
                for xis in itertools.combinations(XI, nch):
                    for js in itertools.product(range(-JR, JR + 1), repeat=nch):
                        if any(xi == 0 and j0 >= 0 for xi, j0 in zip(xis, js)): continue
                        for Ls in itertools.product(range(LR), repeat=nch):
                            chains = list(zip(xis, js, Ls))
                            W, W1, D = spaces(F, k, chains)
                            x, b = len(W), len(W1) - len(W)
                            if x < xmin or not 2 <= b <= 4: continue
                            key = (k, tuple(map(tuple, echelon(F, W)[0])), tuple(map(tuple, echelon(F, W1)[0])))
                            if key in seen: continue
                            seen.add(key)
                            if has_monomial(F, W, D): continue
                            cd = closure(F, W, W1, D, nodes)
                            if cd is None: continue
                            ntest += 1
                            kill = cd == x + b
                            if kill: best[b] = max(best.get(b, 0), x)
                            if kill and x > 2 * (b - 1): print('VIOLATION of x <= 2 kappa:', k, chains, 'x=%d b=%d' % (x, b), flush=True)
                            if kill: print(k, chains, 'x=%d b=%d closure=%d KILLED' % (x, b, cd), flush=True)
        print('configurations tested:', ntest, ' largest killed x by b:', best)
