"""Checker A (seff7_search): independent effective-order residual (own trees, own composition by vertex subsets),
compared with the author's eo7.jl residual (output of eval_eo7.jl) and evaluated in mpmath at stored methods.
Usage: python3 fo_check.py EVAL.json TABDIR METHODFILE...
Definitions (own code, not eob.py): trees = sorted tuples of children; Phi(t)_i = prod_children (A Phi(c))_i;
alpha(t) = sum_i b_i Phi(t)_i (bilinear, no conjugation); e(t) = 1/gamma(t);
(chi*psi)(t) = sum over root-containing, parent-closed vertex subsets U of a labeled copy of t (U empty included)
of chi(forest t minus U) psi(tree on U)  ("chi first, then psi"), with chi(empty) = psi(empty) = 1;
E(t) = (alpha*beta)(t) - (beta*e)(t); row = gamma(t) E(t); beta(.) = 0."""
import sys, json, itertools, random
import mpmath as mp


def trees_upto(n):
    by = {1: [()]}
    for m in range(2, n + 1):
        out = set()
        # multisets of children with total order m-1
        def parts(rem, minkey, acc):
            if rem == 0:
                out.add(tuple(sorted(acc)))
                return
            for k in range(1, rem + 1):
                for c in by[k]:
                    key = (k, c)
                    if minkey is None or key >= minkey:
                        parts(rem - k, key, acc + [c])
        parts(m - 1, None, [])
        by[m] = sorted(out)
    return by


def order(t):
    return 1 + sum(order(c) for c in t)


def gamma(t):
    g = order(t)
    for c in t:
        g *= gamma(c)
    return g


def labeled(t):
    """vertex list: parent[v], children lists; vertex 0 = root"""
    par, ch = [-1], [[]]
    def add(tt, v):
        for c in tt:
            w = len(par); par.append(v); ch.append([]); ch[v].append(w)
            add(c, w)
    add(t, 0)
    return par, ch


def subtree_at(ch, v, keep=None):
    kids = [w for w in ch[v] if keep is None or w in keep]
    return tuple(sorted(subtree_at(ch, w, keep) for w in kids))


def cuts(t):
    """list of (forest as list of trees, trunk tree or None)"""
    par, ch = labeled(t)
    n = len(par)
    res = [([t], None)]
    for mask in range(1, 1 << n):
        if not mask & 1:
            continue
        U = {v for v in range(n) if mask >> v & 1}
        if any(par[v] not in U for v in U if v != 0):
            continue
        forest = [subtree_at(ch, v) for v in range(n) if v not in U and par[v] in U]
        res.append((forest, subtree_at(ch, 0, U)))
    return res


def compose(chi, psi, t, C):
    acc = 0
    for forest, trunk in C[t]:
        p = 1
        for f in forest:
            p = p * chi(f)
        acc += p * (1 if trunk is None else psi(trunk))
    return acc


def alpha_fn(A, b, T):
    s = len(b)
    Phi = {}
    def phi(t):
        if t in Phi:
            return Phi[t]
        v = [1] * s
        for c in t:
            pc = phi(c)
            Apc = [sum(A[i][j] * pc[j] for j in range(s)) for i in range(s)]
            v = [v[i] * Apc[i] for i in range(s)]
        Phi[t] = v
        return v
    return {t: sum(b[i] * phi(t)[i] for i in range(s)) for t in T}


def residual(A, b, beta, T, C, one=1):
    al = alpha_fn(A, b, T)
    e = {t: one / gamma(t) for t in T}
    bf = lambda u: beta.get(u, 0)
    return {t: gamma(t) * (compose(lambda u: al[u], bf, t, C) - compose(bf, lambda u: e[u], t, C)) for t in T}


def residual_other(A, b, beta, T, C, one=1):
    """other product order: (beta*alpha) - (e*beta)"""
    al = alpha_fn(A, b, T)
    e = {t: one / gamma(t) for t in T}
    bf = lambda u: beta.get(u, 0)
    return {t: gamma(t) * (compose(bf, lambda u: al[u], t, C) - compose(lambda u: e[u], bf, t, C)) for t in T}


def table_trees(D):
    tr = []
    for ch in D['children']:
        tr.append(tuple(sorted(tr[c - 1] for c in ch)))
    return tr


def dec(x, cplx):
    return complex(x[0], x[1]) if cplx else x


def parse_bracket(s):
    s = s.strip()
    assert s[0] == '[' and s[-1] == ']'
    inner, depth, cur, kids = s[1:-1], 0, '', []
    for ch in inner:
        cur += ch
        depth += {'[': 1, ']': -1}.get(ch, 0)
        if depth == 0 and cur:
            kids.append(parse_bracket(cur)); cur = ''
    return tuple(sorted(kids))


def main():
    ev = json.load(open(sys.argv[1]))
    tabdir = sys.argv[2]
    by = trees_upto(7)
    T7 = [t for m in range(1, 8) for t in by[m]]
    print('trees of order 1..7:', [len(by[m]) for m in range(1, 8)], 'total', len(T7))
    C = {t: cuts(t) for t in T7}
    tabs = {}
    worst = {}
    for case in ev:
        D = tabs.setdefault(case['tab'], json.load(open(tabdir + '/' + case['tab'])))
        TT = table_trees(D)
        assert sorted(TT) == sorted(T7) and len(set(TT)) == 85
        cplx = case['cplx']
        A = [[dec(x, cplx) for x in row] for row in case['A']]
        b = [dec(x, cplx) for x in case['b']]
        s = len(b)
        beta = {TT[k - 1]: dec(v, cplx) for k, v in zip(case['btrees'], case['beta'])}
        assert all(2 <= order(t) <= 6 for t in beta) and len(beta) == 36
        R = residual(A, b, beta, T7, C)
        Ro = residual_other(A, b, beta, T7, C)
        # beta on order-7 trees cancels: add random values, recompute
        rnd = random.Random(5)
        beta7 = dict(beta); beta7.update({t: rnd.gauss(0, 1) for t in by[7]})
        R7 = residual(A, b, beta7, T7, C)
        jr = [dec(x, cplx) for x in case['resid']]
        nE = case['nE']
        rowtrees = [TT[r['tree'] - 1] for r in D['rows']]
        assert sorted(rowtrees) == sorted(T7)
        scale = max(abs(R[t]) for t in T7)
        d1 = max(abs(jr[i] - R[t]) for i, t in enumerate(rowtrees))
        d2 = max(abs(jr[i] - Ro[t]) for i, t in enumerate(rowtrees))
        d7 = max(abs(R7[t] - R[t]) for t in T7)
        line = '%-22s max|row| %.3e  max|eo7 - own(alpha*beta - beta*e)| %.2e  vs other order %.2e  beta7 effect %.1e' % (
            case['name'], scale, d1, d2, d7)
        # tableau structure
        c = [sum(A[i]) for i in range(s)]
        strict = max(abs(A[i][j]) for i in range(s) for j in range(i, s))
        line += '  upper/diag max %.0e' % strict
        if case['mode'] == 'd1':
            d1def = max(abs(sum(b[i] * (A[i][j] + (c[j] - 1) * (i == j)) for i in range(s))) for j in range(s))
            line += '  D(1) defect %.1e sum b-1 %.1e c_s-1 %.1e' % (d1def, abs(sum(b) - 1), abs(c[-1] - 1))
        if case['delta'] > 0 or case['R'] > 0:
            pen = []
            for i in range(s):
                for j in range(i + 1, s):
                    g = abs(c[i] - c[j]); pen.append(0 if g >= case['delta'] else case['delta'] / g - 1)
            for i in range(1, s):
                for j in range(i):
                    x = abs(A[i][j]); pen.append(0 if x <= case['R'] else x / case['R'] - 1)
            for i in range(s):
                x = abs(b[i]); pen.append(0 if x <= case['R'] else x / case['R'] - 1)
            dp = max(abs(jr[nE + k] - pen[k]) for k in range(len(pen)))
            line += '  penalty rows %d (nonzero %d) max diff %.1e' % (len(pen), sum(p > 0 for p in pen), dp)
            assert len(jr) == nE + len(pen)
        print(line)
    # stored methods in mpmath, own residual
    mp.mp.dps = 160
    for fn in sys.argv[3:]:
        A, b, beta, s = {}, {}, {}, 0
        for l in open(fn):
            w = l.split()
            if not w or w[0].startswith('#'):
                continue
            if w[0] == 'a':
                A[(int(w[1]), int(w[2]))] = mp.mpf(w[3]); s = max(s, int(w[1]))
            elif w[0] == 'b':
                b[int(w[1])] = mp.mpf(w[2]); s = max(s, int(w[1]))
            elif w[0] == 'beta':
                beta[parse_bracket(w[1])] = mp.mpf(w[2])
        Am = [[A.get((i + 1, j + 1), mp.mpf(0)) for j in range(s)] for i in range(s)]
        bm = [b[i + 1] for i in range(s)]
        p = 7 if '_p7_' in fn else 6
        Tp = [t for t in T7 if order(t) <= p]
        Rm = residual(Am, bm, beta, Tp, C, one=mp.mpf(1))
        c = [sum(r) for r in Am]
        gap = min(abs(c[i] - c[j]) for i in range(s) for j in range(i))
        # negative control: a_32 perturbed by 1e-8
        Ap = [r[:] for r in Am]; Ap[2][1] += mp.mpf('1e-8')
        Rp = residual(Ap, bm, beta, Tp, C, one=mp.mpf(1))
        extra = '  (a_32 + 1e-8: %s)' % mp.nstr(max(abs(Rp[t]) for t in Tp), 3)
        print('%s: s=%d p=%d max gamma|E| over |t|<=%d: %s  gap %s  max|A,b| %s%s' % (fn.split('/')[-1], s, p, p,
              mp.nstr(max(abs(Rm[t]) for t in Tp), 3), mp.nstr(gap, 3),
              mp.nstr(max([abs(x) for r in Am for x in r] + [abs(x) for x in bm]), 4), extra))


if __name__ == '__main__':
    main()
