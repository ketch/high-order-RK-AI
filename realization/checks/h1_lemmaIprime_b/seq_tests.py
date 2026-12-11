"""Tests of Lemmas 2, 3, 4, 5, 9 and Theorem 10 of h1_lemmaIprime/NOTES.md, exact over Q (own code).

Stage sequences: f_1, f_2, ... with f_i a stage functional at a rational node c_i whose history g_i lies in
M_(i-1) = span(f_1..f_(i-1)) (Lemma 3's structure).  Built greedily at random: at each step the candidate
nodes are the rational roots of the special polynomial of the one-step system with history space M (xclos),
plus two random rational nodes; a random element of the stage functionals at a random candidate node that
is not in M is appended.  'prefer' mode first tries to keep R injective (to make the first block long).
For each sequence: n = largest index with R injective on M_n; checks (K1)-(K3), Z = 0 on M_n, a^2 = 0 and
a gamma = gamma a on M_n, n = lam + r, and the claim of Theorem 10 in the form proved there for any W:
  n <= 2b - 2, or n = 2b - 1 and no stage functional (any node) with history in M_n lies outside M_n.
If the sequence spans W1* (a kill), n <= 2b - 2 must hold.
Negative control ('nohist'): the condition g in G_c is dropped (g any element of M); then (K3) fails and
blocks longer than 2b - 2 must appear somewhere, otherwise the test would not be able to see a violation.
Lemma 9 / Lemma 2: for a state, f_0 = coefficient of t^o; 'exists' = some f in E_0 with S f = R f_0.
"""
import sys, os, json, random
from fractions import Fraction as Fr
import sympy as sp
import xclos
from xclos import rank, kernel, basis, Space, special_poly, at, CSYM

def dot(u, v): return sum((a * b for a, b in zip(u, v)), Fr(0))

def coords_in(vecs, v):
    """coordinates of v in the (independent) list vecs, or None"""
    n = len(vecs)
    if n == 0: return [] if not any(v) else None
    m = len(v)
    rows = [[vecs[i][j] for i in range(n)] + [v[j]] for j in range(m)]
    R, piv = xclos.rref(rows)
    if n in piv: return None
    c = [Fr(0)] * n
    for i, p in enumerate(piv): c[p] = R[i][n]
    return c

def rational_special_nodes(S, Mb, rng):
    M0, M1 = S.pencil(Mb)
    N = S.m + len(Mb)
    r = max(rank(at(M0, M1, Fr(rng.randint(10**6, 10**7), rng.randint(1, 97)))) for _ in range(3))
    if r == 0: return []
    D = special_poly(M0, M1, r, N, rng)
    if D.degree() <= 0: return []
    return [Fr(int(sp.fraction(rt)[0]), int(sp.fraction(rt)[1])) for rt in sp.Poly(D, CSYM).ground_roots().keys() if rt.is_rational]

def stage_functionals(S, Mb, c, nohist=False):
    """pairs (f, g) with f in E_c, S f = R g, g in span(Mb) and (unless nohist) g in G_c"""
    M0, M1 = S.pencil(Mb)
    x, m, s = S.x, S.m, len(Mb)
    A = at(M0, M1, c)
    if nohist: A = A[:2 * x]
    out = []
    for z in kernel(A, m + s):
        f = z[:m]; y = z[m:]
        g = [sum((y[l] * Mb[l][i] for l in range(s)), Fr(0)) for i in range(m)]
        out.append((f, g))
    return out

def build_sequence(S, rng, prefer=True, nohist=False, maxlen=None):
    F, G, C = [], [], []
    maxlen = maxlen or S.m
    while len(F) < maxlen:
        Mb = F[:]
        nodes = rational_special_nodes(S, Mb, rng) + [Fr(rng.randint(-20, 40), rng.randint(1, 5)) for _ in range(2)]
        nodes = list(dict.fromkeys(nodes))
        cands = []
        for c in nodes:
            for f, g in stage_functionals(S, Mb, c, nohist):
                cands.append((c, f, g))
        # random combinations at a node, keep those outside M
        options = []
        bynode = {}
        for c, f, g in cands: bynode.setdefault(c, []).append((f, g))
        for c, lst in bynode.items():
            for _ in range(3):
                co = [rng.randint(-3, 3) for _ in lst]
                f = [sum((a * fg[0][i] for a, fg in zip(co, lst)), Fr(0)) for i in range(S.m)]
                g = [sum((a * fg[1][i] for a, fg in zip(co, lst)), Fr(0)) for i in range(S.m)]
                if rank(F + [f]) == len(F) + 1:
                    inj = rank([S.R(v) for v in F + [f]]) == len(F) + 1
                    options.append((inj, c, f, g))
        if not options: break
        if prefer and any(o[0] for o in options) and all(rank([S.R(v) for v in F[:i]]) == i for i in range(len(F) + 1)):
            options = [o for o in options if o[0]]
        inj, c, f, g = rng.choice(options)
        F.append(f); G.append(g); C.append(c)
    return F, G, C

def analyze_sequence(S, F, G, C, rng, nohist=False):
    n_all = len(F); res = dict(len=n_all, kill=(n_all == S.m))
    # coordinates of histories in the earlier f's
    alpha = []
    for i in range(n_all):
        a = coords_in(F[:i], G[i])
        assert a is not None, 'history not in M_(i-1)'
        alpha.append(a + [Fr(0)] * (n_all - i))
    # operators on span(F) in the basis f_i: a f_i = sum alpha[i][l] f_l, gamma f_i = c_i f_i
    def a_of(co):  # co: coordinates in basis f
        out = [Fr(0)] * n_all
        for i, ci in enumerate(co):
            if ci:
                for l in range(n_all): out[l] += ci * alpha[i][l]
        return out
    def g_of(co): return [ci * C[i] for i, ci in enumerate(co)]
    def vec(co): return [sum((co[i] * F[i][j] for i in range(n_all)), Fr(0)) for j in range(S.m)]
    # (K1), (K2), (K3)
    k1 = all(S.T(F[i]) == [C[i] * v for v in S.R(F[i])] for i in range(n_all))
    k2 = all(S.S(F[i]) == S.R(G[i]) for i in range(n_all))
    k3 = True; Zs = []
    for i in range(n_all):
        e = [Fr(int(l == i)) for l in range(n_all)]
        ae = a_of(e); aae = a_of(ae); gae = g_of(ae); age = a_of(g_of(e))
        z = [p + q - r for p, q, r in zip(aae, gae, age)]
        Zs.append(z)
        if any(S.R(vec(z))): k3 = False
    res.update(K1=k1, K2=k2, K3=k3)
    # first block
    n = 0
    while n < n_all and rank([S.R(F[i]) for i in range(n + 1)]) == n + 1: n += 1
    res['n'] = n
    if n:
        Zblock = all(not any(Zs[i]) for i in range(n))
        # a^2 = 0 and a gamma = gamma a on M_n
        a2 = all(not any(a_of(a_of([Fr(int(l == i)) for l in range(n_all)]))) for i in range(n))
        comm = all(a_of(g_of([Fr(int(l == i)) for l in range(n_all)])) == g_of(a_of([Fr(int(l == i)) for l in range(n_all)])) for i in range(n))
        Lam = [v for v in kernel([S.Sm[j] for j in range(S.x)], S.m)]  # Lambda = ker S
        # lam = dim(M_n cap Lambda): vectors y in span(F[:n]) with S = 0
        Sv = [[dot(S.Sm[j], F[i]) for i in range(n)] for j in range(S.x)]
        lam = len(kernel(Sv, n))
        r = rank([a_of([Fr(int(l == i)) for l in range(n_all)])[:n] for i in range(n)])
        res.update(Z0=Zblock, a2=a2, comm=comm, lam=lam, r=r, nsum=(n == lam + r))
        # Theorem 10 form: n <= 2b - 2, or n = 2b - 1 and nothing outside M_n can be added (any node)
        if n >= 2 * S.b - 1:
            Mb = F[:n]
            M0, M1 = S.pencil(Mb)
            sb, info = xclos.step(S, basis(Mb), rng)
            res['closed_after_n'] = (len(sb) == n)
    return res

def lemma9(S):
    """returns (hyp, dimL0, exists): hyp = R injective on Lambda and S_1 = Lambda (dim b)"""
    # lowest order o in W
    o = min(next(i for i, a in enumerate(w) if a != 0) for w in S.W)  # index o-1 (t^o)
    f0 = [row[o] for row in S.B1]   # f_0 on W1 in the dual coordinates: value on basis element i
    Rf0 = S.R(f0)
    assert any(Rf0)
    # f in E_0 with S f = R f_0: T f = 0, S f = R f_0
    rows = [list(S.Tm[j]) + [Fr(0)] for j in range(S.x)] + [list(S.Sm[j]) + [-Rf0[j]] for j in range(S.x)]
    K = kernel(rows, S.m + 1)
    exists = any(v[-1] != 0 for v in K)
    Lam = kernel([list(r) for r in S.Sm], S.m)
    injR = rank([S.R(v) for v in Lam]) == len(Lam)
    S1, info = xclos.step(S, [], random.Random(3))
    dimL0 = len(kernel([list(S.Tm[j]) for j in range(S.x)] + [list(S.Sm[j]) for j in range(S.x)], S.m))
    hyp = injR and len(S1) == len(Lam)
    L_dims = [(f, dk) for f, d, dk, gk in info['nodes']]
    return dict(hyp=hyp, injR=injR, dimS1=len(S1), dimL0=dimL0, exists=exists, Ldims=L_dims, sing=info['gendim'] > 0)

if __name__ == '__main__':
    mode = sys.argv[1]
    rng = random.Random(int(sys.argv[2]))
    for fn in sys.argv[3:]:
        W = json.load(open(fn)); S = Space(W)
        if mode in ('seq', 'nohist'):
            best = None
            for trial in range(int(os.environ.get('NTRIAL', '4'))):
                F, G, C = build_sequence(S, rng, prefer=True, nohist=(mode == 'nohist'))
                res = analyze_sequence(S, F, G, C, rng)
                print(fn.split('/')[-1], 'x=%d b=%d' % (S.x, S.b), 'nodes=%s' % [str(c) for c in C], res, flush=True)
        else:
            print(fn.split('/')[-1], lemma9(S))
