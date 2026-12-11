"""exact_kill.py: exact (over Q) kill sequences of the killable examples, with nodes from a finite set of integers, and the
checks of Lemmas 3, 4, 5 and Theorem 10 (as in kills.py) in exact arithmetic.  A full closure with nodes from a finite set
of rationals is a kill over Q [X].  Also the exact restriction test (Lemma 7 / Theorem 11) at every i.
usage: python3 -B exact_kill.py NSEQ SEED FILE ..."""
import sys, os, ast, random
from fractions import Fraction as Fr
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import Space, null_q, rank_q, rref_q, J, T, pad

NODES = [0, 1, 2, 3, 4, 5, 7, 11, -1, -2]

def mat(A): return [list(r) for r in A]
def mul(A, B):   # A (r x s) list of rows, B (s x t)
    if not A: return []
    if not B: return [[] for _ in A]
    t = len(B[0]); return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(t)] for i in range(len(A))]
def cols(vs, m): return [[v[i] for v in vs] for i in range(m)]          # list of vectors -> matrix with these columns
def rank_cols(vs): return rank_q([list(v) for v in vs]) if vs else 0

class X:
    def __init__(self, S): self.S = S; self.m = S.m; self.x = S.x; self.b = S.b
    def R(self, f): return [sum(a * b for a, b in zip(r, f)) for r in self.S.CW]
    def Sx(self, f): return [sum(a * b for a, b in zip(r, f)) for r in self.S.CJ]
    def Tx(self, f): return [sum(a * b for a, b in zip(r, f)) for r in self.S.CT]
    def stage(self, c, Ms):
        """basis of {(f, y)}: f in E_c, S f = R(sum y_j M_j), sum y_j M_j in G_c"""
        S = self.S; m, x, i = self.m, self.x, len(Ms)
        rows = []
        for j in range(x):
            rows.append([S.CT[j][l] - c * S.CW[j][l] for l in range(m)] + [Fr(0)] * i)
            rows.append([S.CJ[j][l] for l in range(m)] + [-sum(S.CW[j][l] * Mv[l] for l in range(m)) for Mv in Ms])
            if i: rows.append([Fr(0)] * m + [sum((S.CJ[j][l] + S.CT[j][l] - c * S.CW[j][l]) * Mv[l] for l in range(m)) for Mv in Ms])
        return null_q(rows, m + i)
    def L(self, c):
        S = self.S; m = self.m
        rows = [list(r) for r in S.CJ] + [[S.CT[j][l] - c * S.CW[j][l] for l in range(m)] for j in range(self.x)]
        return null_q(rows, m)

def kill_seq(X_, rng, mode):
    m = X_.m; Fs = []; cs = []; Ys = []
    while len(Fs) < m:
        order = NODES[:]; rng.shuffle(order); choice = None
        rM = rank_cols([X_.R(f) for f in Fs])
        for c in order:
            N = X_.stage(c, Fs)
            if not N: continue
            if rank_cols(Fs + [v[:m] for v in N]) == len(Fs): continue
            for _ in range(20):
                co = [Fr(rng.randrange(-3, 4)) for _ in N]
                v = [sum(co[j] * N[j][l] for j in range(len(N))) for l in range(len(N[0]))]
                if rank_cols(Fs + [v[:m]]) > len(Fs): break
            else: continue
            cut = rank_cols([X_.R(f) for f in Fs + [v[:m]]]) > rM
            if choice is None or (mode == 'cut' and cut and not choice[2]): choice = (c, v, cut)
            if mode == 'rand' or cut: break
        if choice is None: return None
        c, v, _ = choice; Fs.append(v[:m]); cs.append(c); Ys.append(v[m:])
    return Fs, cs, Ys

def in_span(v, vs): return rank_cols(vs + [v]) == rank_cols(vs)

def analyze(X_, Fs, cs, Ys):
    m, x, b = X_.m, X_.x, X_.b
    # matrices in the basis f_i: a (m x m), columns a e_i = Ys[i] padded
    a = [[Fr(0)] * m for _ in range(m)]
    for i, y in enumerate(Ys):
        for j, v in enumerate(y): a[j][i] = v
    g = [[Fr(cs[i]) if i == j else Fr(0) for j in range(m)] for i in range(m)]
    Fm = cols(Fs, m)                                                    # m x m, columns f_i
    Rm = mul(X_.S.CW, Fm); Sm = mul(X_.S.CJ, Fm); Tm = mul(X_.S.CT, Fm)
    aa = mul(a, a); ga = mul(g, a); ag = mul(a, g)
    Z = [[aa[i][j] + ga[i][j] - ag[i][j] for j in range(m)] for i in range(m)]
    o = {}
    o['K1'] = mul(Rm, g) == Tm; o['K2'] = mul(Rm, a) == Sm; o['K3'] = all(v == 0 for r in mul(Rm, Z) for v in r)
    n = 0
    while n < m and rank_q([[Rm[i][j] for i in range(x)] for j in range(n + 1)]) == n + 1: n += 1
    o['n'] = n
    o['Z0'] = all(Z[i][j] == 0 for i in range(m) for j in range(n))
    o['a2'] = all(aa[i][j] == 0 for i in range(m) for j in range(n))
    o['com'] = all(ag[i][j] == ga[i][j] for i in range(m) for j in range(n))
    lam = n - (rank_q([[Sm[i][j] for i in range(x)] for j in range(n)]) if n else 0)
    r = rank_q([[a[i][j] for i in range(m)] for j in range(n)]) if n else 0
    o['lam'], o['r'] = lam, r
    o['L5'] = n == lam + r and r <= lam and lam <= X_.S.dim_WJW() - x
    ok4 = True
    for i in range(n):
        Lc = X_.L(cs[i]); fi = Fs[i]
        afi = [sum(a[j][i] * Fs[j][l] for j in range(m)) for l in range(m)]
        ok4 &= in_span(afi, Lc) if Lc else all(v == 0 for v in afi)
        ok4 &= X_.Tx(fi) == [cs[i] * v for v in X_.R(fi)] and X_.Sx(fi) == X_.R(afi)
    o['L4'] = ok4; o['T10'] = n <= 2 * b - 2
    if n < m:
        gv = [sum(a[j][n] * Fs[j][l] for j in range(m)) for l in range(m)]
        Lc = X_.L(cs[n]); o['next_in_L'] = in_span(gv, Lc) if Lc else all(v == 0 for v in gv)
    return o

def restriction(X_, Fs):
    """exact: for each i, W(i), gap of Q_1(W(i)), Q_1(W(i)) in W1(i), killable (exact closure with NODES)"""
    S = X_.S; m, x = X_.m, X_.x; out = []
    for i in range(m):
        Rcols = [X_.R(f) for f in Fs[:i]]
        A = null_q([list(r) for r in Rcols], x) if i else [[Fr(int(j == l)) for j in range(x)] for l in range(x)]
        if not A: break
        Wi = [[sum(al[j] * S.W[j][d] for j in range(x)) for d in range(S.D)] for al in A]
        Si = Space([w[1:-1] for w in Wi])       # rows t^1..t^(D-2)
        # Q_1(W(i)) inside W1, coordinates = entries at the pivot columns of W1; f_l vanish there for l <= i
        incl = True
        for Bv in Si.B:
            u = pad(Bv, S.D)[:S.D]; co = [u[j] for j in S.piv]
            assert all(sum(co[t] * S.B[t][d] for t in range(m)) == u[d] for d in range(S.D))
            incl &= all(sum(co[t] * f[t] for t in range(m)) == 0 for f in Fs[:i])
        Xi = X(Si); kill = closure_full(Xi)
        out.append((i, Si.x, Si.b, (m - i) - Si.x, incl, kill))
    return out

def closure_full(X_):
    m = X_.m; Sb = []
    while True:
        new = list(Sb)
        for c in NODES:
            for v in X_.stage(c, Sb): new.append(v[:m])
        R, _ = rref_q(new) if new else ([], [])
        if len(R) == len(Sb): return len(Sb) == m
        Sb = R
        if len(Sb) == m: return True

if __name__ == '__main__':
    nseq, seed = int(sys.argv[1]), int(sys.argv[2]); rng = random.Random(seed)
    for fn in sys.argv[3:]:
        S = Space(ast.literal_eval(open(fn).read())); X_ = X(S)
        print('%s: x=%d b=%d m=%d, exact closure with nodes %s full: %s' % (os.path.basename(fn), S.x, S.b, S.m, NODES, closure_full(X_)), flush=True)
        for s in range(nseq):
            ks = kill_seq(X_, rng, 'cut' if s % 2 else 'rand')
            if ks is None: print('  no kill with these nodes'); break
            Fs, cs, Ys = ks; o = analyze(X_, Fs, cs, Ys)
            ok = all(o[k] for k in ('K1', 'K2', 'K3', 'Z0', 'a2', 'com', 'L4', 'L5', 'T10')) and o.get('next_in_L', True)
            line = '  seq %d nodes %s n=%d lam=%d r=%d | %s' % (s, cs, o['n'], o['lam'], o['r'], 'all checks OK' if ok else 'FAIL %s' % o)
            if s == 0 or o['n'] < S.x:
                rs = restriction(X_, Fs)
                okr = all(r[4] and r[5] and 1 <= r[2] <= r[3] for r in rs)
                line += ' | restriction (i, x_i, b_i, dim W1(i)-x_i, incl, killable): %s %s' % (rs, 'OK' if okr else 'FAIL')
            print(line, flush=True)
