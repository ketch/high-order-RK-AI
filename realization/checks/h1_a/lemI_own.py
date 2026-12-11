"""lemI_own.py (checker A of realization/h1): own test of Lemma I and H_J of h1/NOTES.md, Section 4, written from the NOTES text.
Spaces: chains E_n(xi) as in growth14 NOTES 3.2, built with the independent code of checks/growth14_a/myclosure.py (not h1 code).
W1 := Q_1(W) = W + JW + tW (dim x + b).  A functional f on W1 is its vector of values phi on a basis of W1.
  L_c = {f: f(Jw) = 0, f((t-c)w) = 0 for w in W}
  N_c = {f: f((t-c)w) = 0 for w in W, f(J .)|_W = l|_W for some l in L_c}
  Lemma I holds  <=>  sum_c dim N_c = rank of the restrictions to W of all N_c.
Field Q: the special nodes (L_c != 0) are the roots of the gcd of the b x b minors of M(c) = [lambda_l((t-c)w_i)] (lambda_l a
basis of Lambda = (JW)^perp); every irreducible factor must be linear (asserted), so every special node is rational and found.
Field GF(P): all c in F_P.
Also reported: H_J (W + JW = W1), dim(W + tW) - x.
Usage:
  python3 -B lemI_own.py one P|Q k "[(xi,j0,L),...]"
  python3 -B lemI_own.py fam P|Q k0 k1 nchmax xmin2 [maxcount] [stride]   chains as in h1_lemI.py (xi in 0,3,7,11, j0 in -2..3,
          L in 0..3, xi = 0 only with j0 < 0); only spaces with b >= 2 and x >= 2b-1 (or x >= xmin2 if given > 0 for b = 2 too)."""
import sys, os, ast, itertools
from fractions import Fraction
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, '..', 'growth14_a'))
import myclosure as MC

def setup(F, k, chains):
    W, W1cut, D = MC.spaces(F, k, chains)
    if not W or MC.has_monomial(F, W, D): return None
    Jw = [MC.pad(MC.opJ(F, w[:D - 1]), D) for w in W]
    Tw = [MC.pad(MC.opT(F, w[:D - 1]), D) for w in W]
    return setup_vec(F, W, Jw, Tw)

def setup_vec(F, W, Jw, Tw):
    Q1 = MC.echelon(F, W + Jw + Tw)[0]
    x, n1 = len(W), len(Q1)
    Ic = [MC.coords(F, Q1, w) for w in W]
    Jc = [MC.coords(F, Q1, v) for v in Jw]
    Tc = [MC.coords(F, Q1, v) for v in Tw]
    hj = MC.rank(F, W + Jw) == n1
    wt = MC.rank(F, W + Tw) - x
    return x, n1, Ic, Jc, Tc, hj, wt

def setup_play(F, W):
    """W: basis of U_j in checker B's game representation (index i = coefficient of t^i), padded by one entry"""
    n = len(W[0]) + 1
    W = [list(w) + [0] for w in W]
    Jw = [[0] + [F.norm(F.frac(1, i + 1) * a) for i, a in enumerate(w[:-1])] for w in W]
    Tw = [[0] + list(w[:-1]) for w in W]
    if any(MC.rank(F, W + [[int(i == m) for i in range(n)]]) == len(W) for m in range(n)): return None   # monomial in W
    return setup_vec(F, W, Jw, Tw)

def dot(F, u, v): return F.norm(sum(a * b for a, b in zip(u, v)))

def Lc(F, c, n1, Ic, Jc, Tc):
    rows = [list(j) for j in Jc] + [[F.norm(t - c * i) for t, i in zip(T, I)] for T, I in zip(Tc, Ic)]
    return MC.kernel(F, rows, n1)

def Nc(F, c, n1, Ic, Jc, Tc, L):
    m = len(L); rows = []
    for I, J, T in zip(Ic, Jc, Tc):
        rows.append([F.norm(t - c * i) for t, i in zip(T, I)] + [0] * m)
        rows.append(list(J) + [F.norm(-dot(F, l, I)) for l in L])
    return MC.echelon(F, [v[:n1] for v in MC.kernel(F, rows, n1 + m)])[0]

def special_nodes_Q(n1, Ic, Jc, Tc):
    import sympy
    F = MC.Field(0)
    Lam = MC.kernel(F, [list(j) for j in Jc], n1)
    b = len(Lam); c = sympy.symbols('c')
    M = sympy.Matrix([[sympy.Rational(dot(F, l, T)) - c * sympy.Rational(dot(F, l, I)) for I, T in zip(Ic, Tc)] for l in Lam])
    g = sympy.Integer(0)
    for cols in itertools.combinations(range(M.shape[1]), b):
        g = sympy.gcd(g, sympy.expand(M[:, list(cols)].det()))
        if g != 0 and sympy.Poly(g, c).degree() == 0: return []
    assert g != 0, 'all b x b minors vanish identically: L_c != 0 for every c'
    nodes = []
    for fac, _ in sympy.factor_list(g)[1]:
        p = sympy.Poly(fac, c)
        assert p.degree() == 1, 'non-rational special node: %s' % fac
        a1, a0 = p.all_coeffs()
        nodes.append(Fraction(int(sympy.fraction(-a0 / a1)[0]), int(sympy.fraction(-a0 / a1)[1])))
    return nodes

def test(F, k, chains, S=None):
    S = setup(F, k, chains) if S is None else S
    if S is None: return None
    x, n1, Ic, Jc, Tc, hj, wt = S
    b = n1 - x
    nodes = special_nodes_Q(n1, Ic, Jc, Tc) if F.P == 0 else range(F.P)
    sumL = sumN = 0; allN = []; used = []
    for c in nodes:
        L = Lc(F, c, n1, Ic, Jc, Tc)
        if not L: continue
        N = Nc(F, c, n1, Ic, Jc, Tc, L)
        used.append((c, len(L), len(N)))
        sumL += len(L); sumN += len(N); allN += N
    rW = MC.rank(F, [[dot(F, h, I) for I in Ic] for h in allN]) if allN else 0
    rN = MC.rank(F, allN) if allN else 0
    return dict(x=x, b=b, sumL=sumL, sumN=sumN, rankN=rN, rankW=rW, lemI=(sumN == rW), direct=(sumN == rN), HJ=hj, wt=wt,
                nodes=[(str(c), a, d) for c, a, d in used])

if __name__ == '__main__':
    mode = sys.argv[1]; P = sys.argv[2]; F = MC.Field(0 if P == 'Q' else int(P))
    if mode == 'play':
        sys.path.insert(0, os.path.join(here, '..', 'relaxed_games_b'))
        import random
        from chk_search7 import random_play_states
        k, npl, seed = map(int, sys.argv[3:6]); cnt = {}; seen = set()
        rng = random.Random(seed)
        for p in range(npl):
            for s_, U in enumerate(random_play_states(k, F.P, rng), 1):
                for j in range(k - 1):
                    A = U[j]
                    if not A: continue
                    key = (j, tuple(map(tuple, MC.echelon(F, A)[0])))
                    if key in seen: continue
                    seen.add(key)
                    S = setup_play(F, A)
                    if S is None or S[1] - S[0] < 2: continue
                    r = test(F, k, None, S)
                    t = (r['b'], r['x'] >= 2 * r['b'] - 1, r['lemI'], r['direct'], r['HJ'])
                    cnt[t] = cnt.get(t, 0) + 1
                    if r['x'] >= 2 * r['b'] - 1 and not (r['lemI'] and r['HJ'] and r['direct']):
                        print('EXCEPTION play', p, 's', s_, 'j', j, r, flush=True)
        print('key (b, x >= 2b-1, Lemma I, sum of N_c direct, H_J): count')
        for t in sorted(cnt, key=str): print(t, cnt[t])
    elif mode == 'one':
        k = int(sys.argv[3]); ch = ast.literal_eval(sys.argv[4])
        print('field', P, 'k', k, ch, test(F, k, ch), flush=True)
    else:
        k0, k1, nchmax, xmin2 = map(int, sys.argv[3:7])
        maxcount = int(sys.argv[7]) if len(sys.argv) > 7 else 10 ** 9
        stride = int(sys.argv[8]) if len(sys.argv) > 8 else 1
        cnt = {}; seen = set(); n = 0; idx = 0
        for k in range(k0, k1 + 1):
            for nch in range(1, nchmax + 1):
                for xis in itertools.combinations((0, 3, 7, 11), nch):
                    for js in itertools.product(range(-2, 4), repeat=nch):
                        if any(xi == 0 and j0 >= 0 for xi, j0 in zip(xis, js)): continue
                        for Ls in itertools.product(range(0, 4), repeat=nch):
                            ch = list(zip(xis, js, Ls))
                            S = setup(MC.Field(31), k, ch)   # cheap prefilter on x, b (mod 31); exact values recomputed below
                            if S is None: continue
                            x, n1 = S[0], S[1]; b = n1 - x
                            if b < 2 or not (x >= 2 * b - 1 or (b == 2 and xmin2 > 0 and x >= xmin2)): continue
                            kk = (k, tuple(map(tuple, MC.echelon(MC.Field(31), MC.spaces(MC.Field(31), k, ch)[0])[0])))
                            if kk in seen: continue
                            seen.add(kk)
                            idx += 1
                            if idx % stride: continue
                            try:
                                r = test(F, k, ch)
                            except ValueError:
                                continue
                            if r is None: continue
                            key = (k, r['x'], r['b'], r['sumN'], r['rankW'], str(r['nodes']))
                            t = (r['b'], r['x'] >= 2 * r['b'] - 1, r['lemI'], r['direct'], r['HJ'])
                            cnt[t] = cnt.get(t, 0) + 1
                            if not r['lemI'] or not r['HJ'] or not r['direct']:
                                print('EXCEPTION k', k, ch, r, flush=True)
                            n += 1
                            if n >= maxcount: break
                        if n >= maxcount: break
                    if n >= maxcount: break
                if n >= maxcount: break
            if n >= maxcount: break
        print('tested', n, '(stride %d)' % stride)
        print('key (b, x >= 2b-1, Lemma I, sum of N_c direct, H_J): count')
        for t in sorted(cnt, key=str): print(t, cnt[t])
