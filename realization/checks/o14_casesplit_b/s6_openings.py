"""README Section 6, 'Excluding the ten orbits by the openings': independent recomputation at new primes.

For each of the ten algebraic orbits of the dependent A2 branch (factors from s6_a2dep.py), choose a prime
p >= 3001 (README used 1009/1013) with a simple root w0 of the factor, w0 != 0,1, unit leading coefficient.
Compute the dependent quintic f and the unique partner g modulo p (rank 4 of the eight rows, rank 5 with the
coupling row), and run the eight opening tests {I, II} x {alpha, beta} x {F2, F4} at BOTH ends:
  R : rank[v, tv, Jv, h, th, Jh (, J^2 q in beta)] <= 5 in V_6
  F4: rank[v, tv, Jv, Jh] <= 3;  F2: rank[v, tv, Jv, h, th] <= 4 and B(J^2 h, (s - (1-a)) u) = 0
  II: (c^5 v(Y) - Y^3 (6Y^2 - 15Yc + 10c^2) v(c)) / (c Y (Y - c)) = 0
with the opening nodes c, Y, X as points of P^1 (fixed multidegrees from the homogenized q, h), and decide
emptiness over the algebraic closure of F_p chart by chart with msolve (Groebner basis = [1]).
A char-0 solution would reduce to a solution at the degree-one place (all objects integral, projective nodes),
so 'empty' at the place proves emptiness over the number field (argument of README Section 6, re-derived).
Own code; msolve (laptop build) only decides emptiness over F_p.
Usage: python3 s6_openings.py
"""
import itertools, os, subprocess, tempfile
import sympy as sp
from lib import t, J, B
from s6_a2dep import readme_shape, tests, minors, analyse

MSOLVE = os.environ.get('MSOLVE', 'msolve')
w, r = sp.symbols('w r')
c0, c1, Y0, Y1, X0, X1, s = sp.symbols('c0 c1 Y0 Y1 X0 X1 s')

def modp(x, p):
    x = sp.Rational(x)
    return int(x.p * pow(int(x.q), -1, p)) % p

def rank_mod(M, p):
    """rank and right-kernel basis of an integer/rational sympy Matrix modulo p (own Gaussian elimination)."""
    A = [[modp(M[i, j], p) for j in range(M.cols)] for i in range(M.rows)]
    rows, cols = len(A), len(A[0])
    piv = []; rI = 0
    for cI in range(cols):
        pr = next((i for i in range(rI, rows) if A[i][cI] % p), None)
        if pr is None:
            continue
        A[rI], A[pr] = A[pr], A[rI]
        inv = pow(A[rI][cI], -1, p)
        A[rI] = [x * inv % p for x in A[rI]]
        for i in range(rows):
            if i != rI and A[i][cI]:
                fct = A[i][cI]
                A[i] = [(x - fct * y) % p for x, y in zip(A[i], A[rI])]
        piv.append(cI); rI += 1
    free = [cI for cI in range(cols) if cI not in piv]
    ker = []
    for fc in free:
        v = [0] * cols; v[fc] = 1
        for i, pc in enumerate(piv):
            v[pc] = (-A[i][fc]) % p
        ker.append(v)
    return len(piv), ker

def coeffvec(poly, lo=1, hi=6):
    P = sp.Poly(sp.expand(poly), t)
    return [P.coeff_monomial(t**k) for k in range(lo, hi + 1)]

def msolve_empty(eqs, vars_, p):
    """True if the affine system has no zero over the algebraic closure of F_p."""
    eqs = [sp.Poly(e, *vars_, modulus=p) if vars_ else sp.Poly(e, s, modulus=p) for e in eqs]
    eqs = [e for e in eqs if not e.is_zero]
    if not eqs:
        return False
    if any(e.is_ground for e in eqs):
        return True
    if not vars_:
        return False
    used = [v for v in vars_ if any(e.degree(v) > 0 for e in eqs)]
    lines = [','.join(str(v) for v in used), str(p)]
    strs = []
    for e in eqs:
        ex = str(sp.Poly(e.as_expr(), *used, modulus=p).as_expr()).replace('**', '^').replace(' ', '')
        assert '(' not in ex, ex
        strs.append(ex)
    lines.append(',\n'.join(strs))
    with tempfile.TemporaryDirectory() as d:
        fi, fo = os.path.join(d, 'in.ms'), os.path.join(d, 'out.ms')
        open(fi, 'w').write('\n'.join(lines) + '\n')
        subprocess.run([MSOLVE, '-f', fi, '-o', fo, '-g', '2'], check=True, capture_output=True)
        out = open(fo).read()
    body = out[out.index('['):].replace(' ', '').replace('\n', '')
    return body.startswith('[1]')

def opening_tests(v, a, u, p):
    """eight tests for an end with quintic v (coefficients mod p), central node a, partner quintic u."""
    res = {}
    # pi: rows R with R [v tv Jv] = [e1 e2 e3]
    S = sp.Matrix([coeffvec(x) for x in (v, t * v, J(v))]).T
    rk, _ = rank_mod(S, p)
    assert rk == 3, 'v, tv, Jv dependent at the place'
    # complete to invertible: solve via sympy over GF(p)
    Sm = sp.Matrix(6, 3, lambda i, j: modp(S[i, j], p))
    # choose 3 extra unit columns to make 6x6 invertible
    for extra in itertools.combinations(range(6), 3):
        Fm = Sm.row_join(sp.Matrix(6, 3, lambda i, j: 1 if i == extra[j] else 0))
        if Fm.det() % p:
            break
    R = Fm.inv_mod(p)
    def pi(poly):
        cv = sp.Matrix(coeffvec(poly))
        out = R * cv
        return [sp.expand(out[i]) for i in range(3, 6)]
    for op in ('I', 'II'):
        if op == 'I':
            q = t**2 * (c1 * t - c0)**2
            groups = [(c0, c1)]
        else:
            q = t * (c1 * t - c0) * (2 * c1 * t - c0) * (Y1 * t - Y0) / 2
            groups = [(c0, c1), (Y0, Y1)]
        for ab in ('alpha', 'beta'):
            gr = list(groups)
            if ab == 'alpha':
                h = J(q)
            else:
                h = sp.expand((X1 * t - X0) * q)
                gr.append((X0, X1))
            cols = [pi(h), pi(t * h), pi(J(h))] + ([pi(J(J(q)))] if ab == 'beta' else [])
            Mx = sp.Matrix(cols).T  # 3 x 3 or 3 x 4
            Req = [sp.expand(Mx.extract([0, 1, 2], list(cc)).det()) for cc in itertools.combinations(range(Mx.cols), 3)]
            extra = []
            if op == 'II':
                vc = sp.Poly(v, t).all_coeffs()[::-1]
                vY = sum(vc[i] * Y0**i * Y1**(5 - i) for i in range(len(vc)))
                vC = sum(vc[i] * c0**i * c1**(5 - i) for i in range(len(vc)))
                num = sp.expand(c0**5 * c1**2 * vY - Y0**3 * (6 * Y0**2 * c1**2 - 15 * Y0 * Y1 * c0 * c1 + 10 * Y1**2 * c0**2) * vC)
                qq, rr = sp.div(num, sp.expand(c0 * Y0 * (Y0 * c1 - Y1 * c0)), c0, c1, Y0, Y1)
                assert rr == 0
                extra.append(sp.expand(qq))
            for flag in ('F2', 'F4'):
                if flag == 'F4':
                    eqs = Req + pi(J(h)) + extra
                else:
                    Mh = sp.Matrix([pi(h), pi(t * h)]).T
                    eqs = Req + [sp.expand(Mh.extract(list(rr_), [0, 1]).det()) for rr_ in itertools.combinations(range(3), 2)] + extra
                    ushift = sp.expand((t - (1 - a)) * u)   # partner in its own time (variable t inside B's second slot)
                    eqs.append(sp.expand(B(J(J(h)), ushift)))
                empty_all = True
                for chart in itertools.product((0, 1), repeat=len(gr)):
                    sub = {}; affv = []
                    for (h0, h1), fin in zip(gr, chart):
                        if fin:
                            nm = sp.Symbol(str(h0)[0]); sub[h0] = nm; sub[h1] = 1; affv.append(nm)
                        else:
                            sub[h0] = 1; sub[h1] = 0
                    ce = [sp.expand(e.subs(sub)) for e in eqs]
                    ce = [sp.Poly(e, *(affv or [s])).as_expr() for e in ce]
                    ce = [sp.expand(sum(modp(cf, p) * sp.Mul(*[vv**k for vv, k in zip(affv or [s], mon)])
                                        for mon, cf in sp.Poly(e, *(affv or [s])).terms())) for e in ce]
                    if not msolve_empty(ce, affv, p):
                        empty_all = False
                        break
                res[f'{op}-{ab}-{flag}'] = empty_all
    return res

def poly_from_coeffs(cf):
    return sum(cf[i] * t**(i + 1) for i in range(len(cf)))

def orbits():
    out = []
    for m in range(1, 5):
        for n in range(m + 1, 6):
            fr, D = readme_shape(m, n)
            M = tests(fr, w)
            M = sp.Matrix(M.rows, M.cols, lambda i, j: sp.factor(sp.together(M[i, j])))
            den = sp.lcm([sp.denom(sp.together(x)) for x in M])
            Mp = (M * den).applyfunc(sp.expand)
            mins5 = [x for x in minors(Mp, 5) if x != 0]
            if mins5:
                g = 0
                for x in mins5:
                    g = sp.gcd(g, x)
                for fac, mult in sp.factor_list(g)[1]:
                    if sp.Poly(fac, w).degree() > 0 and fac not in (w, w - 1):
                        out.append(('nonzero', m, n, fac))
    for (m, n, r0) in ((1, 4, -165), (1, 5, -165), (2, 5, -110)):
        out.append(('zero', m, n, r0))
    return out

def run():
    total_ok = True
    sel = os.environ.get('ORBITS')
    obs = orbits()
    if sel:
        obs = [obs[int(i)] for i in sel.split(',')]
    for kind, m, n, fac in obs:
        if kind == 'nonzero':
            deg = sp.Poly(fac, w).degree()
            p = 3001
            while True:
                p = sp.nextprime(p)
                P = sp.Poly(fac, w, modulus=p)
                if P.degree() != deg:
                    continue
                dP = P.diff(w)
                roots = [x for x in range(2, p) if P.eval(x) == 0 and dP.eval(x) != 0]
                if roots:
                    w0 = roots[0]; break
            fr, _ = readme_shape(m, n)
            num = sp.expand(fr * w**10)
            fm = sp.expand(sum(modp(cf, p) * pow(w0, mon[0], p) * t**mon[1] for mon, cf in sp.Poly(num, w, t).terms()) * pow(pow(w0, 10, p), -1, p))
            f = sp.expand(sum((sp.Poly(fm, t).coeff_monomial(t**i) % p) * t**i for i in range(1, 6)))
            a_left = w0
        else:
            deg = 1; p = 3001; w0 = 0
            f = t**m + (fac % p) * t**n
            a_left = 0
        M8 = tests(f, w0)
        rk8, ker = rank_mod(M8, p)
        cpl = sp.Matrix([[B(J(f), t**j) for j in range(1, 6)]])
        rk9, _ = rank_mod(M8.col_join(cpl), p)
        if not (rk8 == 4 and rk9 == 5 and len(ker) == 1):
            print(f'{kind} ({m},{n}) deg {deg} p={p}: rank condition fails at the place ({rk8},{rk9}); skipped')
            total_ok = False
            continue
        g = poly_from_coeffs(ker[0])
        left = opening_tests(f, a_left, g, p)
        right = opening_tests(g, (1 - a_left) % p, f, p)
        lall, rall = all(left.values()), all(right.values())
        total_ok = total_ok and (lall or rall)
        print(f'{kind} ({m},{n}) factor degree {deg}: p = {p}, root {w0}; ranks 8 rows {rk8}, with coupling {rk9}; '
              f'left end fails all 8: {lall}; right end fails all 8: {rall}')
        if not (lall and rall):
            print('    left :', {k: ('empty' if v else 'NONEMPTY') for k, v in left.items()})
            print('    right:', {k: ('empty' if v else 'NONEMPTY') for k, v in right.items()})
    print('every orbit excluded at one end:', total_ok)

if __name__ == '__main__':
    run()
