"""Own high-precision check of effective order (check A of seff7_repeated, 2026-12-12).
Written from scratch (own trees, own composition of B-series, own solve for beta); shares no code with the
search folder.

Convention: (a.b)(t) = a(t) + sum over nonempty root-containing subtrees s of t of b(s) * prod_{v in t\\s} a(v)
is the character of "apply a, then b" (derived here from the Taylor expansion: two steps exact flow then Euler give
4/3 on the tree [.,.], which only this ordering reproduces; see CHECK.md 2.1). Effective order p:
E(t) = (alpha.beta)(t) - (beta.e)(t) = 0 for |t| <= p, beta(.) = 0, e(t) = 1/gamma(t).
Residual reported: max over all trees with |t| <= p of gamma(t)|E(t)|.

Usage: python3 mpcheck.py FILE [FILE ...]          (method files: a i j v [im], b i v [im], beta TREE v [im])
       python3 mpcheck.py --perturb I J EPS FILE    (negative control: a_IJ += EPS, beta re-solved)
"""
import sys, re, itertools
import mpmath as mp

mp.mp.dps = 150
P = 7


def canon(t):
    return tuple(sorted(canon(c) for c in t))


def addleaf(t):
    yield canon(t + ((),))
    for k, c in enumerate(t):
        for c2 in addleaf(c):
            yield canon(t[:k] + (c2,) + t[k + 1:])


TREES = {1: [()]}
for n in range(2, P + 1):
    TREES[n] = sorted({u for t in TREES[n - 1] for u in addleaf(t)})
ALL = [t for n in range(1, P + 1) for t in TREES[n]]
ORDER = {t: n for n in TREES for t in TREES[n]}


def gamma(t):
    g = ORDER[t]
    for c in t:
        g *= gamma(c)
    return g


def osub(t):
    """all (s, forest) with s a nonempty root-containing subtree of t (canonical), forest = list of cut trees"""
    opts = []
    for c in t:
        o = [(None, [c])] + [(s, f) for (s, f) in osub(c)]
        opts.append(o)
    out = []
    for combo in itertools.product(*opts):
        s = canon(tuple(x[0] for x in combo if x[0] is not None))
        f = [v for x in combo for v in x[1]]
        out.append((s, f))
    return out


OSUB = {t: osub(t) for t in ALL}


def comp(a, b, t):
    """character of 'a first, then b' on tree t; a, b dicts on trees (a(empty) = b(empty) = 1)"""
    v = a[t]
    for s, f in OSUB[t]:
        term = b[s]
        for u in f:
            term *= a[u]
        v += term
    return v


def parse_tree(st):
    """'[[][]]' -> canonical tuple; '[]' = single vertex"""
    pos = 0

    def rec():
        nonlocal pos
        assert st[pos] == '['
        pos += 1
        ch = []
        while st[pos] == '[':
            ch.append(rec())
        assert st[pos] == ']'
        pos += 1
        return tuple(ch)
    t = rec()
    assert pos == len(st), st
    return canon(t)


def read_method(fn):
    A = {}; b = {}; beta = {}; hdr = []
    for l in open(fn):
        if l.startswith('#'):
            hdr.append(l); continue
        w = l.split()
        if not w:
            continue
        val = mp.mpc(mp.mpf(w[-2]), mp.mpf(w[-1])) if (w[0] in 'ab' and len(w) == (5 if w[0] == 'a' else 4)) or \
            (w[0] == 'beta' and len(w) == 4) else mp.mpf(w[-1])
        if w[0] == 'a':
            A[(int(w[1]), int(w[2]))] = val
        elif w[0] == 'b':
            b[int(w[1])] = val
        elif w[0] == 'beta':
            beta[parse_tree(w[1])] = val
    s = max(b)
    M = mp.matrix(s, s)
    for (i, j), v in A.items():
        assert j < i, 'not strictly lower'
        M[i - 1, j - 1] = v
    bv = [b[i] for i in range(1, s + 1)]
    m = re.search(r'c_(\d+) = c_(\d+)', ''.join(hdr))
    rep = (int(m.group(1)), int(m.group(2))) if m else None
    return M, bv, beta, rep, hdr


def weights(A, s):
    """Phi[t] = list over stages of the internal elementary weights; APhi[t] = A Phi[t]"""
    Phi = {}; APhi = {}
    for t in ALL:
        ph = [mp.mpf(1)] * s
        for c in t:
            ph = [ph[i] * APhi[c][i] for i in range(s)]
        Phi[t] = ph
        APhi[t] = [mp.fsum(A[i, k] * ph[k] for k in range(s)) for i in range(s)]
    return Phi, APhi


def residuals(alpha, beta):
    e = {t: mp.mpf(1) / gamma(t) for t in ALL}
    return {t: gamma(t) * (comp(alpha, beta, t) - comp(beta, e, t)) for t in ALL}


def solve_beta(alpha):
    """beta(.) = 0; for n = 3..P, beta on trees of order n-1 from the order-n equations (affine; least squares,
    normal equations at 150 digits). beta on order-P trees = 0 (it cancels)."""
    beta = {t: mp.mpf(0) for t in ALL}
    e = {t: mp.mpf(1) / gamma(t) for t in ALL}
    for n in range(3, P + 1):
        unk = TREES[n - 1]; eqs = TREES[n]

        def Evec():
            return [gamma(t) * (comp(alpha, beta, t) - comp(beta, e, t)) for t in eqs]
        for u in unk:
            beta[u] = mp.mpf(0)
        E0 = Evec()
        M = mp.matrix(len(eqs), len(unk))
        for k, u in enumerate(unk):
            beta[u] = mp.mpf(1)
            Ek = Evec()
            for r in range(len(eqs)):
                M[r, k] = Ek[r] - E0[r]
            beta[u] = mp.mpf(0)
        MH = M.H
        x = mp.lu_solve(MH * M, -(MH * mp.matrix(E0)))
        for k, u in enumerate(unk):
            beta[u] = x[k]
    return beta


def check(fn, perturb=None):
    A, b, bst, rep, hdr = read_method(fn)
    s = len(b)
    if perturb:
        i, j, eps = perturb
        A[i - 1, j - 1] += eps
    Phi, APhi = weights(A, s)
    alpha = {t: mp.fsum(b[i] * Phi[t][i] for i in range(s)) for t in ALL}
    c = [mp.fsum(A[i, k] for k in range(s)) for i in range(s)]
    out = {}
    # stored beta (beta(.) = 0; order-P trees absent -> 0)
    bs = {t: mp.mpf(0) for t in ALL}
    missing = [t for t in ALL if 2 <= ORDER[t] <= P - 1 and t not in bst]
    for t, v in bst.items():
        bs[t] = v
    out['nbeta_stored'] = len(bst); out['beta_missing'] = len(missing)
    out['res_stored_beta'] = max(abs(v) for v in residuals(alpha, bs).values()) if not missing else None
    bo = solve_beta(alpha)
    R = residuals(alpha, bo)
    out['res_own_beta'] = max(abs(v) for v in R.values())
    out['worst_tree_order'] = ORDER[max(R, key=lambda t: abs(R[t]))]
    out['beta_diff'] = max(abs(bo[t] - bs[t]) for t in ALL if 2 <= ORDER[t] <= P - 1)
    ri, rj = rep
    out['ci_cj'] = abs(c[ri - 1] - c[rj - 1])
    out['other_gap'] = min(abs(c[k] - c[l]) for k in range(s) for l in range(k) if (l + 1, k + 1) != (ri, rj))
    out['rd'] = max(abs(A[ri - 1, k] - A[rj - 1, k]) for k in range(s))
    out['sd'] = max(abs(APhi[t][ri - 1] - APhi[t][rj - 1]) for t in ALL if ORDER[t] <= P - 1)
    out['sd_order1_3'] = [max(abs(APhi[t][ri - 1] - APhi[t][rj - 1]) for t in TREES[n]) for n in (1, 2, 3)]
    d1 = [mp.fsum(b[k] * A[k, j] for k in range(s)) + b[j] * c[j] - b[j] for j in range(s)]
    out['D1'] = max(abs(x) for x in d1)
    out['sumb-1'] = abs(mp.fsum(b) - 1)
    tall = ()
    for _ in range(P - 1):
        tall = (tall,)
    out['tall*7!-1'] = abs(alpha[canon(tall)] * mp.factorial(P) - 1)
    co = 0
    for n in range(1, P + 1):
        if max(abs(alpha[t] - mp.mpf(1) / gamma(t)) for t in TREES[n]) < mp.mpf(10) ** -40:
            co = n
        else:
            break
    out['classical_order'] = co
    out['maxAb'] = max([abs(A[i, k]) for i in range(s) for k in range(s)] + [abs(x) for x in b])
    out['maxim'] = max([abs(mp.im(A[i, k])) for i in range(s) for k in range(s)] + [abs(mp.im(x)) for x in b])
    out['c'] = [mp.nstr(mp.re(x), 6) for x in c]
    return s, rep, out


if __name__ == '__main__':
    a = sys.argv[1:]
    pert = None
    if a[0] == '--perturb':
        pert = (int(a[1]), int(a[2]), mp.mpf(a[3])); a = a[4:]
    print('trees per order:', [len(TREES[n]) for n in range(1, P + 1)], 'total', len(ALL))
    for fn in a:
        s, rep, o = check(fn, pert)
        f = lambda x: mp.nstr(x, 3) if x is not None else 'n/a'
        print('%s: s %d rep c_%d = c_%d%s' % (fn.split('/')[-1], s, rep[0], rep[1],
              '' if not pert else ' PERTURBED a_%d%d += %s' % (pert[0], pert[1], mp.nstr(pert[2], 3))))
        print('   residual (stored beta) %s  (own beta) %s [worst tree order %d]  |own - stored beta| %s  beta stored on %d trees'
              % (f(o['res_stored_beta']), f(o['res_own_beta']), o['worst_tree_order'], f(o['beta_diff']), o['nbeta_stored']))
        print('   |c_i - c_j| %s  other gaps >= %s  rd %s  sd %s  sd by order 1..3 %s' % (
            f(o['ci_cj']), f(o['other_gap']), f(o['rd']), f(o['sd']), [f(x) for x in o['sd_order1_3']]))
        print('   D(1) defect %s  |sum b - 1| %s  |7! b A^6 1 - 1| %s  classical order %d  max|A,b| %s  max|Im| %s'
              % (f(o['D1']), f(o['sumb-1']), f(o['tall*7!-1']), o['classical_order'], f(o['maxAb']), f(o['maxim'])))
        print('   c (real parts):', ' '.join(o['c']))
        sys.stdout.flush()
