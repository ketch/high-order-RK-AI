"""Check B, part (d): every root of e is excluded (README Sec. 8 'Checking the finite orbits',
the eight opening tests of README Sec. 6 at the opposite end, and the Sec. 6 lifting argument).
Own code, written from the README text; it does not import the ChatGPT programs.

Usage: python orbits_b.py E_FILE [PMIN]
  E_FILE  b-eliminant e(b), integer coefficients in ascending order (copy of b1/b1_e.txt)
  PMIN    smallest prime used for the places (default 5003; the author used 1009-1031 and 3001-3023)

Steps (labels refer to what each step proves):
 1. [X] factor e over Q; check F_5(beta) != 0 for every factor.
 2. [X] P1(b,k): the factor of the 5x5 middle-moment determinant (rows (a,d) = (0,1),(1,1),(0,2),(1,2),(0,3)),
        own construction, compared with the author's P1.
 3. [X] orbit structure: for each factor a(b), a prime p with a simple root B of a mod p and P1(B,k)
        irreducible of degree 10 mod p => P1(beta,k) irreducible over Q(beta) => the pairs (beta,kappa)
        with a(beta) = 0 = P1(beta,kappa) form ONE Galois orbit over Q (linear a: factor P1(B,k) over Q).
 4. [X] at a degree-one place (prime p >= PMIN, simple root B of a, simple root K of P1(B,k), K != 0,1):
        Hensel lifting gives a point (beta~,kappa~) of the orbit in Z_p^2.  Partner g0 = kernel of the six
        middle rows (rank 4 mod p required).  The eight opening tests (I/II x alpha/beta x F2/F4) of the
        opposite end: full column rank of the multihomogeneous Macaulay matrix mod p in some multidegree.
 5. Controls: [M] planted-zero control (each generator shifted by its value at a random point: the
        Macaulay test must then never report full rank); [M] encoding control at the endpoint end.
"""
import sys, itertools as it, random
from fractions import Fraction as Fr
from math import factorial
import flint
import sympy as S

b_, k_, t_ = S.symbols('b k t')
random.seed(20261211)

# ---------------------------------------------------------------- shape F (m = 1), README Sec. 8
def Fcoef_sym():
    Fc = [S.Integer(0)] * 6
    Fc[1] = S.Integer(1)
    for i in range(1, 5):
        Fc[i + 1] = S.expand(Fc[i] * (i - 5) * (i + 8 - b_) / ((i + 1) * i))
    return Fc

FC = Fcoef_sym()
F5 = FC[5]


def Fcoef_mod(B, p):
    out = []
    for z in FC:
        z = S.Rational(z.subs(b_, B)) if z.free_symbols else S.Rational(z)
        out.append(int(z.p) * pow(int(z.q), -1, p) % p)
    return out


def middle_entry(a, d, i, j):
    # B(t^a J^d t^i, t^j) = i!/(i+d)! * (i+d+a)! j!/(i+d+a+j+1)!
    return Fr(factorial(i) * factorial(i + d + a) * factorial(j), factorial(i + d) * factorial(i + d + a + j + 1))


ROWS6 = [(a, d) for d in (1, 2, 3) for a in range(0, 4 - d)]         # six middle moments
ROWS5 = [(0, 1), (1, 1), (0, 2), (1, 2), (0, 3)]                       # rows of the curve P_1


def curve_P1():
    f = [FC[i] * k_**(5 - i) for i in range(6)]
    M = S.Matrix([[sum(f[i] * middle_entry(a, d, i, j) for i in range(1, 6)) for j in range(1, 6)] for a, d in ROWS5])
    det = S.factor_list(M.det(method='berkowitz'))
    keep = [q for q, e in det[1] if q.has(b_) and q.has(k_)]
    assert len(keep) == 1, det
    for q, e in det[1]:
        assert q == keep[0] or q == k_ or (not q.has(k_) and S.rem(F5, q, b_) == 0), q
    P = S.Poly(keep[0], b_, k_)
    print('[X] middle determinant factors (deg_b, deg_k, mult):',
          [(S.degree(q, b_), S.degree(q, k_), e) for q, e in det[1]], 'constant', det[0], flush=True)
    return P


def red(x, p):
    x = Fr(x)
    return x.numerator * pow(x.denominator, -1, p) % p


# ---------------------------------------------------------------- polynomial helpers (lists, index = power of t)
def padd(u, v):
    n = max(len(u), len(v))
    return [(u[i] if i < len(u) else 0) + (v[i] if i < len(v) else 0) for i in range(n)]


def pscale(u, s):
    return [s * a for a in u]


def tmul(u):
    return [0] + list(u)


def lin(u, x):            # (t - x) u
    return padd(tmul(u), pscale(u, -x))


def Jint(u, p):           # integral from 0
    return [0] + [u[i] * pow(i + 1, -1, p) for i in range(len(u))]


def pev(u, x):
    s = 0
    for a in reversed(u):
        s = s * x + a
    return s


def pairing(u, w, p):     # B(u,w) = sum u_i w_j i! j!/(i+j+1)!
    s = 0
    for i, a in enumerate(u):
        for j, bb in enumerate(w):
            if (not isinstance(bb, int) or bb) and (not isinstance(a, int) or a):
                s = s + a * bb * red(Fr(factorial(i) * factorial(j), factorial(i + j + 1)), p)
    return s


# ---------------------------------------------------------------- the eight opening tests at one end
def nullspace_mod(rows, ncols, p):
    M = flint.nmod_mat(len(rows), ncols, [x % p for r in rows for x in r], p)
    r = M.rank()
    if r != ncols - 1:
        return r, None
    # kernel by rref
    R = M.rref()[0]
    piv = []
    for i in range(R.nrows()):
        for j in range(ncols):
            if int(R[i, j]) != 0:
                piv.append(j)
                break
    free = [j for j in range(ncols) if j not in piv][0]
    v = [0] * ncols
    v[free] = 1
    for i, j in enumerate(piv):
        v[j] = (-int(R[i, free])) % p
    for rr in rows:
        assert sum(x * y for x, y in zip(rr, v)) % p == 0
    return r, v


def make_tests(v, other, p, state, lev, flag):
    """Generators (nmod_mpoly, prescribed multidegree) of one opening test at the end with quintic v
    (coefficients of t^0..t^5 mod p, v_0 = 0); other = the polynomial whose J pairs with J^2 h in F2."""
    names = ['c'] + (['Y'] if state == 'II' else []) + (['X'] if lev == 'beta' else [])
    ctx = flint.nmod_mpoly_ctx.get(tuple(names), modulus=p)
    g = dict(zip(names, ctx.gens()))
    one = ctx.from_dict({(0,) * len(names): 1})
    c = g['c']
    if state == 'I':
        q = lin(lin([0, 0, one], c), c)                                  # t^2 (t-c)^2
    else:
        q = lin(lin(lin([0, one], c), c * pow(2, -1, p)), g['Y'])        # t (t-c)(t-c/2)(t-Y)
    h = Jint(q, p) if lev == 'alpha' else lin(q, g['X'])
    full = {'c': 2, 'Y': 1, 'X': 1}
    dh = tuple(full[n] for n in names) if lev == 'beta' else tuple({'c': 2, 'Y': 1}[n] for n in names)
    dq = tuple({'c': 2, 'Y': 1, 'X': 0}[n] for n in names)
    # projection V_6 -> V_6 / <v, tv, Jv>: coefficients of t^1..t^6
    vv = [x % p for x in v] + [0] * 3
    cols = [vv[1:7], tmul(vv)[1:7], Jint(vv, p)[1:7]]
    M = flint.nmod_mat(6, 3, [cols[j][i] % p for i in range(6) for j in range(3)], p)
    assert M.rank() == 3
    # pivot rows: first 3 rows (of 6) forming an invertible minor, chosen greedily
    piv = None
    for comb in it.combinations(range(6), 3):
        sub = flint.nmod_mat(3, 3, [cols[j][i] % p for i in comb for j in range(3)], p)
        if sub.det() != 0:
            piv = comb
            break
    rest = [i for i in range(6) if i not in piv]
    sub = flint.nmod_mat(3, 3, [cols[j][i] % p for i in piv for j in range(3)], p)
    sinv = sub.inv()
    # pi(u)_r = u_r - sum_j cols[j][r] * (sinv u_piv)_j   (kernel exactly <v,tv,Jv>)
    def proj(u):
        u = list(u) + [0] * 8
        assert all((x == 0) for x in u[7:]) and (u[0] == 0)
        u = u[1:7]
        coef = [sum(int(sinv[j, l]) * u[piv[l]] for l in range(3)) for j in range(3)]
        return [u[r] - sum(cols[j][r] * coef[j] for j in range(3)) for r in rest]
    vecs = [(proj(h), dh), (proj(tmul(h)), dh), (proj(Jint(h, p)), dh)]
    if lev == 'beta':
        vecs.append((proj(Jint(Jint(q, p), p)), dq))
    gens = []
    def add(d):
        return tuple(sum(x) for x in zip(*d))
    for comb in it.combinations(range(len(vecs)), 3):
        A = [vecs[i][0] for i in comb]
        det = (A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1]) - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
               + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0]))
        gens.append((det, add([vecs[i][1] for i in comb])))
    if flag == 'F4':
        for x in vecs[2][0]:
            gens.append((x, dh))
    else:
        a0, a1 = vecs[0][0], vecs[1][0]
        for i, j in it.combinations(range(3), 2):
            gens.append((a0[i] * a1[j] - a0[j] * a1[i], add([dh, dh])))
        gens.append((pairing(Jint(Jint(h, p), p), Jint(other, p), p), dh))
    if state == 'II':
        Y = g['Y']
        vpoly = [x % p for x in v]
        num = c**5 * pev(vpoly, Y) - Y**3 * (6 * Y * Y - 15 * Y * c + 10 * c * c) * pev(vpoly, c)
        if num != 0:
            qq, rr = divmod(num, c * Y * (Y - c))
            assert rr == 0
            gens.append((qq, tuple(5 if n == 'c' else 3 if n == 'Y' else 0 for n in names)))
    out = []
    for gg, d in gens:
        if isinstance(gg, int):
            gg = one * gg
        if gg == 0:
            continue
        assert all(a <= b for a, b in zip(gg.degrees(), d)), (gg.degrees(), d)
        out.append((gg, d))
    return out, names, ctx


def macaulay_full_rank(gens, dims, p):
    base = list(it.product(*(range(D + 1) for D in dims)))
    col = {e: i for i, e in enumerate(base)}
    rows = []
    for gg, d in gens:
        if any(a > D for a, D in zip(d, dims)):
            return None
        terms = gg.to_dict()
        for s in it.product(*(range(D - a + 1) for a, D in zip(d, dims))):
            r = {}
            for e, co in terms.items():
                r[col[tuple(x + y for x, y in zip(e, s))]] = int(co)
            rows.append(r)
    nc = len(base)
    if len(rows) < nc:
        return False
    M = flint.nmod_mat(len(rows), nc, p)
    for i, r in enumerate(rows):
        for j, co in r.items():
            M[i, j] = co
    return M.rank() == nc


def excluded(gens, n, p, maxcols=1500):
    if not gens:
        return None
    base = tuple(max(d[i] for g, d in gens) for i in range(n))
    for s in range(0, 6):
        for extra in it.product(range(s + 1), repeat=n):
            if max(extra) != s and s:
                continue
            dims = tuple(a + e for a, e in zip(base, extra))
            ncol = 1
            for D in dims:
                ncol *= D + 1
            if ncol > maxcols:
                continue
            if macaulay_full_rank(gens, dims, p):
                return dims
    return None


def planted_control(gens, names, ctx, p, dims):
    """Shift every generator by its value at a random affine point: the point is then a common zero,
    so no multidegree may give full rank.  Returns True if the code correctly reports no full rank."""
    pt = [random.randrange(1, p) for _ in names]
    sh = []
    for gg, d in gens:
        val = int(gg(*pt)) if len(names) > 1 else int(gg(pt[0]))
        sh.append((gg - val, d))
    return not macaulay_full_rank(sh, dims, p)


TESTS = [(s, l, f) for s in ('I', 'II') for l in ('alpha', 'beta') for f in ('F2', 'F4')]


def run_end(v, other, p, label, controls=True):
    bad = []
    report = []
    for state, lev, flag in TESTS:
        gens, names, ctx = make_tests(v, other, p, state, lev, flag)
        dims = excluded(gens, len(names), p)
        if dims is None:
            bad.append(state + '-' + lev + ' ' + flag)
            report.append((state, lev, flag, 'NOT excluded', len(gens)))
            continue
        ctl = planted_control(gens, names, ctx, p, dims) if controls else None
        if controls:
            assert ctl, 'planted control failed'
        report.append((state, lev, flag, 'excluded at multidegree', dims, 'generators', len(gens), 'planted control ok', ctl))
    for r in report:
        print('   ', label, *r, flush=True)
    return bad


# ---------------------------------------------------------------- main
def main():
    efile = sys.argv[1]
    pmin = int(sys.argv[2]) if len(sys.argv) > 2 else 5003
    eco = [int(x) for x in open(efile).read().split()]
    e = flint.fmpz_poly(eco)
    print('e: degree', e.degree(), flush=True)
    cont, fac = e.factor()
    print('[X] e = content * product: content', cont, 'factors (degree, multiplicity):',
          [(f.degree(), m) for f, m in fac], flush=True)
    for f, m in fac:
        if f.degree() == 1:
            print('    linear factor', f, flush=True)
        # F_5 != 0 at the roots: gcd with F_5 numerator
        F5num = flint.fmpz_poly([int(x) for x in reversed(S.Poly(F5 * 120, b_).all_coeffs())])
        assert f.gcd(F5num).degree() == 0
    print('[X] no factor of e shares a root with F_5 = (b-9)(b-10)(b-11)(b-12)/120', flush=True)
    P1 = curve_P1()
    # compare with the author's P1 (in b1_polys.txt as polynomial in b, kc), if present
    try:
        for line in open('b1_polys.txt'):
            if line.startswith('P1 '):
                A = S.Poly(S.sympify(line[3:].replace('^', '**')).subs(S.Symbol('kc'), k_), b_, k_)
                print('    P1 equal to the author\'s up to sign:', A == P1 or A == -P1, flush=True)
    except FileNotFoundError:
        pass
    P1d = {(int(i), int(j)): int(a) for (i, j), a in P1.terms()}
    degk = max(j for i, j in P1d)
    lck = [a for (i, j), a in P1d.items() if j == degk]
    print('    P1 degrees (b,k):', P1.degree_list(), 'leading coefficient in k:', lck, flush=True)
    assert len(lck) == 1 and P1.degree(k_) == 10

    def P1_at_b(B, p):
        co = [0] * (degk + 1)
        for (i, j), a in P1d.items():
            co[j] = (co[j] + a * pow(B, i, p)) % p
        return flint.nmod_poly(co, p)

    def simple_roots(poly, p):
        out = []
        for h, mlt in poly.factor()[1]:
            if mlt == 1 and h.degree() == 1:
                out.append(int((-int(h[0]) * pow(int(h[1]), -1, p)) % p))
        return out

    summary = []
    for f, mlt in fac:
        fco = [int(x) for x in f.coeffs()]
        dg = f.degree()
        # 3. orbit structure
        if dg == 1:
            B = Fr(-fco[0], fco[1])
            Pk = S.Poly(sum(a * S.Rational(B.numerator, B.denominator)**i * k_**j for (i, j), a in P1d.items()), k_)
            fl = S.factor_list(Pk)
            print('[X] factor b -', B, ': P1(B,k) factors over Q (degree, mult):',
                  [(S.degree(q, k_), e2) for q, e2 in fl[1]], flush=True)
            orbit_note = 'P1(%s,k) over Q: %s' % (B, [(S.degree(q, k_), e2) for q, e2 in fl[1]])
            # each irreducible factor H(k) is an orbit; handle all with places below
            Hs = [q for q, e2 in fl[1] if q not in (k_, k_ - 1)]
        else:
            found = None
            for p in S.primerange(100, 400000):
                if fco[-1] % p == 0 or lck[0] % p == 0:
                    continue
                for B in simple_roots(flint.nmod_poly([x % p for x in fco], p), p):
                    Pk = P1_at_b(B, p)
                    if Pk.degree() == 10:
                        fl = Pk.factor()[1]
                        if len(fl) == 1 and fl[0][1] == 1 and fl[0][0].degree() == 10:
                            found = (p, B)
                            break
                if found:
                    break
            assert found, 'no irreducibility prime for factor of degree %d' % dg
            print('[X] factor of degree', dg, ': P1(B,k) irreducible of degree 10 mod', found[0], 'at simple root B =',
                  found[1], '=> one Galois orbit of degree', 10 * dg, flush=True)
            orbit_note = 'one orbit of degree %d (irreducible mod %d)' % (10 * dg, found[0])
            Hs = [None]
        # 4. places and tests
        for H in Hs:
            done = False
            for p in S.primerange(pmin, 400000):
                if fco[-1] % p == 0 or lck[0] % p == 0:
                    continue
                if dg == 1:
                    Bs = [red(Fr(-fco[0], fco[1]), p)]
                else:
                    Bs = simple_roots(flint.nmod_poly([x % p for x in fco], p), p)
                for B in Bs:
                    if H is None:
                        Ks = simple_roots(P1_at_b(B, p), p)
                    else:
                        Hd = S.Poly(H, k_).all_coeffs()[::-1]
                        Hm = flint.nmod_poly([red(Fr(int(S.Rational(x).p), int(S.Rational(x).q)), p) for x in Hd], p)
                        if Hm.degree() != S.degree(H, k_):
                            continue
                        Ks = [K for K in simple_roots(Hm, p) if K in simple_roots(P1_at_b(B, p), p)]
                    Ks = [K for K in Ks if K not in (0, 1)]
                    for K in Ks:
                        Fm = Fcoef_mod(B, p)
                        fphys = [Fm[i] * pow(K, 5 - i, p) % p for i in range(6)]
                        rows = [[red(sum(Fr(fphys[i]) * middle_entry(a, d, i, j) for i in range(1, 6)), p) for j in range(1, 6)]
                                for a, d in ROWS6]
                        r, g0 = nullspace_mod(rows, 5, p)
                        if g0 is None:
                            if r == 5:
                                print('    place', (p, B, K), ': middle rows of rank 5 mod p, no partner', flush=True)
                            continue
                        g0 = [0] + g0
                        print('[X] orbit (factor degree %d%s) place p=%d B=%d K=%d: six middle rows rank 4, partner g0 =' %
                              (dg, '' if H is None else ', H degree %d' % S.degree(H, k_), p, B, K), g0[1:], flush=True)
                        bad = run_end(g0, fphys, p, 'opposite end')
                        print('    opposite end: tests NOT excluded:', bad, flush=True)
                        bad_end = run_end(fphys, g0, p, 'endpoint end', controls=False)
                        print('    endpoint end (for comparison only): tests NOT excluded:', bad_end, flush=True)
                        summary.append((dg, orbit_note, (p, B, K), bad, bad_end))
                        done = True
                        break
                    if done:
                        break
                if done:
                    break
            assert done
    print('SUMMARY (factor degree, orbit, place, opposite-end tests not excluded, endpoint-end tests not excluded):', flush=True)
    for s in summary:
        print('   ', s, flush=True)
    assert all(not s[3] for s in summary)
    print('[X] every orbit: the opposite end fails all eight opening tests', flush=True)


if __name__ == '__main__':
    main()
