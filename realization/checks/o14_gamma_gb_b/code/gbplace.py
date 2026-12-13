"""CHECK B, gamma Gb: the place, the forced scale residue, and the right-end tests (own code, python-flint).

    python3 gbplace.py ELIMFILE [p k0 ...]

ELIMFILE: the eliminant in k written by step2.sing / step2b.sing (Singular).  Default place: p = 1000039 and the
root k0 = 794614 of R named in ChatGPT's README; further (p, k0) pairs may be given.
Prints, at each place: the factorization of the eliminant over Q (degrees), irreducibility of R, simplicity of the
root, the guards, the polynomials in c and their gcd (the scale residue), whether some minor keeps degree 6 in c
with a nonzero leading coefficient (integrality of c), the ranks of U, U_7, U' and the three tests."""
import sys, re, time
from math import lcm
from flint import fmpz_poly, nmod_poly
from gblib import Field, testA, quadratic_B, testB_at, testP_at, factor_degrees, check_K, KC

t0 = time.time()


def read_poly_k(fn):
    """parse a Singular univariate polynomial in k with rational coefficients; returns integer coefficients
    (entry i: k^i) after clearing denominators"""
    from fractions import Fraction
    s = open(fn).read().replace('\n', '').replace(' ', '')
    terms = re.findall(r'([+-]?[^+-]+)', s)
    co = {}
    for tm in terms:
        m = re.fullmatch(r'([+-]?)(\d+(?:/\d+)?)?\*?(k(?:\^?(\d+))?)?', tm)
        assert m, tm
        sign = -1 if m.group(1) == '-' else 1
        c = Fraction(m.group(2)) if m.group(2) else Fraction(1)
        e = (int(m.group(4)) if m.group(4) else 1) if m.group(3) else 0
        co[e] = co.get(e, 0) + sign * c
    n = max(co)
    from math import lcm as L
    den = 1
    for v in co.values():
        den = L(den, v.denominator)
    return [int(co.get(i, 0) * den) for i in range(n + 1)]


def main():
    fn = sys.argv[1]
    places = [(1000039, 794614)]
    if len(sys.argv) > 2:
        a = [int(x) for x in sys.argv[2:]]
        places = list(zip(a[::2], a[1::2]))
    E = read_poly_k(fn)
    Ez = fmpz_poly(E)
    cont, fac = Ez.factor()
    print('eliminant: degree', Ez.degree(), 'content', cont)
    print('factors over Q (degree, multiplicity):', sorted((f.degree(), m) for f, m in fac))
    big = [f for f, m in fac if f.degree() > 1]
    assert len(big) == 1
    R = big[0]
    small = [f for f, m in fac if f.degree() <= 1]
    print('R: degree', R.degree(), '(fmpz_poly.factor gives one factor of multiplicity',
          [m for f, m in fac if f == R][0], '); small factors:', [str(f) for f in small])
    Rc = [int(R[i]) for i in range(R.degree() + 1)]
    print('R leading coefficient', Rc[-1], 'constant', Rc[0])
    for p, k0 in places:
        place(p, k0, Rc)
    print('total seconds %.1f' % (time.time() - t0))


def place(p, k0, Rc):
    print('\n==== place p = %d, k0 = %d' % (p, k0))
    Rp = nmod_poly([c % p for c in Rc], p)
    assert Rp.degree() == len(Rc) - 1, 'leading coefficient of R divisible by p'
    roots = [int(f[0]) * pow(int(f[1]), -1, p) % p * (p - 1) % p for f, m in Rp.factor()[1] if f.degree() == 1]
    print('roots of R in F_p:', sorted(roots))
    assert Rp(k0) == 0, 'k0 is not a root of R mod p'
    assert Rp.derivative()(k0) != 0, 'k0 is not a simple root'
    print('k0 is a simple root of R mod p: R(k0) = 0, R\'(k0) =', int(Rp.derivative()(k0)))
    # ---- data at the residue, base field
    F1 = Field(p, 1)
    k = F1(k0)
    d = F1(36) * k**4 - F1(432) * k**3 + F1(801) * k**2 - F1(315) * k + F1(31)
    P = F1(-2) * k * (F1(306) * k**3 - F1(669) * k**2 + F1(361) * k - F1(39))
    S = ((F1(11682) * k**3 - F1(135441) * k**2 + F1(206868) * k + F1(24123)) * P
         + (F1(198594) * k**3 - F1(353550) * k**2 + F1(123619) * k + F1(105261)) * d) / F1(83669)
    guards = {'k': k, 'k-1': k - 1, 'cubic': F1(18) * k**3 - F1(39) * k**2 + F1(25) * k - F1(3), 'd': d, 'P': P}
    print('guards nonzero mod p:', {a: b != 0 for a, b in guards.items()})
    assert all(b != 0 for b in guards.values())
    s, pp = S / d, P / d
    print('s, p mod p:', int(s), int(pp), '; s^2-4p nonzero:', s * s - F1(4) * pp != 0)
    print('note: 83669 = %d mod p is a unit; all other denominators used are 2..7' % (83669 % p))

    def unit_data(F, k, s, pp):
        half = F.one / F(2)
        q = F.mul(F.mul([F.zero, F.one], [-F.one, F.one]), F.mul([-half, F.one], [-k, F.one]))   # t(t-1)(t-1/2)(t-k)
        m = [pp, -s, F.one]
        g = F.J(F.J(q)); b = F.mul(m, q); Jq = F.J(q)
        mJq = F.mul(m, Jq)
        chk = F.lin((F.one, F.J(b)), (-F.one, mJq), (F.one, F.mul(F.D(m), g)), (-F(2), F.J(g)))
        assert all(x == 0 for x in chk), 'identity Jb = mJq - m\'g + 2Jg'
        return q, m, g, b, Jq, mJq

    q, m, g, b, Jq, mJq = unit_data(F1, k, s, pp)
    # ---- the scale: six-row minors of g, tg, Jg, mJq, b, K(ct)/c on powers 1..7, as polynomials in c
    rows5 = [F1.pad(x, 8)[1:] for x in (g, F1.T(g), F1.J(g), mJq, b)]
    polys = []
    lead_ok = []
    for j0 in range(7):                       # deleted column (power j0+1)
        cols = [j for j in range(7) if j != j0]
        co = [0] * 7                          # coefficient of c^e, e = 0..6
        for pos, j in enumerate(cols):        # expand along the K row (last row, position pos)
            sub = [[r[jj] for jj in cols if jj != j] for r in rows5]
            sign = 1 if (5 + pos) % 2 == 0 else -1
            co[j] = (co[j] + sign * KC[j + 1] * int(F1.det(sub))) % p    # K(ct)/c: t^{j+1} has c^j
        pl = nmod_poly(co, p)
        polys.append(pl)
        lead_ok.append(pl.degree() == 6)
    print('degrees in c of the 7 minors at k0:', [pl.degree() for pl in polys])
    print('minors of degree 6 in c (unit leading coefficient at the place, so c is integral):',
          [i for i, x in enumerate(lead_ok) if x])
    assert any(lead_ok)
    G = polys[0]
    for pl in polys[1:]:
        G = G.gcd(pl)
    assert G.degree() == 1, 'gcd in c has degree %d' % G.degree()
    c0 = (-int(G[0]) * pow(int(G[1]), -1, p)) % p
    print('gcd of the minors in c:', G, '-> forced residue c =', c0)
    assert c0 != 0
    # ---- physical coordinates, in an extension field holding the roots of K/t and of the quadratic
    Kdeg = factor_degrees(p, KC[1:])
    D = lcm(2, *[dd for dd, mm in Kdeg])
    print('K/t mod p: factor degrees', Kdeg, '; working field F_{p^%d}' % D)
    F = Field(p, D)
    assert check_K(F)
    k = F(k0); c = F(c0)
    s = F(int(s)); pp = F(int(pp))
    q, m, g, b, Jq, mJq = unit_data(F, k, s, pp)
    phys = lambda f: [x / c**j for j, x in enumerate(f)]       # f(t/c)
    U = [phys(g), phys(b)]
    gens = [phys(x) for x in (g, F.T(g), F.J(g), mJq, b, F.T(b), F.J(b))] + [F.K()]
    rU = F.rank([F.pad(x, 8) for x in U])
    B7, piv7 = F.rref([F.pad(x, 8) for x in gens])
    print('rank U =', rU, ' rank of the U_7 generators (g,tg,Jg,mJq,b,tb,Jb,K) =', len(piv7), 'pivot powers', [j for j in piv7])
    assert rU == 2 and len(piv7) == 5
    # the same with U + tU + JU + K only
    assert F.rank([F.pad(x, 8) for x in U + [F.T(u) for u in U] + [F.J(u) for u in U] + [F.K()]]) == 5
    PM = F.pairing_matrix(B7, 6)
    rPM = F.rank(PM)
    Up = F.rightker(PM, 6)
    Up = [[F.zero] + v for v in Up]
    print('rank of the pairing matrix U_7 x V_6:', rPM, '; dim U\' =', len(Up))
    assert rPM == 4 and len(Up) == 2
    # ---- testA
    vA, infoA = testA(F, Up)
    print('testA (right type A) fits:', vA, infoA)
    # ---- testB
    (Q0, Q1, Q2), rows, co = quadratic_B(F, U, B7)
    print('testB quadratic Q(y) = %s + %s y + %s y^2' % (Q0, Q1, Q2))
    assert Q2 != 0
    disc = Q1 * Q1 - F(4) * Q0 * Q2
    print('Q2 != 0 (no root at infinity, roots integral); discriminant nonzero:', disc != 0)
    ys = F.roots([Q0, Q1, Q2])
    assert sum(mm for _, mm in ys) == 2
    for y, mm in ys:
        vB, infoB = testB_at(F, U, rows, y)
        print('  root y (mult %d): testB fits: %s, %s' % (mm, vB, {a: (str(v) if a == 'a1a4-a2a3' else v) for a, v in infoB.items()}))
        assert infoB.get('a1a4-a2a3', F.zero) != 0
    # ---- testP
    Ys = F.roots(KC[1:])
    assert sum(mm for _, mm in Ys) == 6
    resP = [testP_at(F, U, Y) for Y, mm in Ys]
    print('testP (right P4): fits at some root of K/t:', any(v is True for v, _ in resP), [i['rank(U,K/(t-Y))'] for _, i in resP])
    print('verdict at this place: testA %s, testB %s, testP %s' % (
        vA, [testB_at(F, U, rows, y)[0] for y, _ in ys], any(v is True for v, _ in resP)))


if __name__ == '__main__':
    main()
