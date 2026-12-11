"""Check B: exact checks of the facts used by the hand proofs of Section 4 of realization/rkn/order7/NOTES.md.

Computed from definitions, not from the author's formulas:
 - monic shifted Legendre L3, L4 by Gram-Schmidt for <f,g> = int_0^1 f g;
 - the reproducing kernels K_x of P_3 (x = 0, 1) from an orthonormal basis;
 - Radau nodes from their defining property (rule with a fixed end node, exact to degree 6), compared with the roots
   of K_1 (right end) and K_0 (left end);
 - positivity of the Radau weights (exact: w_k = int l_k^2 > 0, since l_k^2 has degree 6), uniqueness of a 5-point rule
   exact to degree 6;
 - every terminal contradiction of 4(f), 4(g) as a Groebner basis over Q (sympy) equal to [1];
 - the column lemma (both forms) and the relations c_k0 = 3 c_1, c_k* = 2 c_2 as ideal-membership statements over Q.
"""
import sympy as sp

t, x = sp.symbols('t x')


def ip(f, g):
    return sp.integrate(sp.expand(f * g), (t, 0, 1))


def gram_schmidt(n):
    basis = []
    for k in range(n + 1):
        f = t ** k
        for b in basis:
            f = f - ip(f, b) / ip(b, b) * b
        basis.append(sp.expand(f))
    return basis  # monic orthogonal


def groebner_is_one(polys, gens):
    G = sp.groebner(polys, *gens, order='grevlex', domain='QQ')
    return list(G.exprs) == [1]


def in_ideal(target, polys, gens):
    G = sp.groebner(polys, *gens, order='grevlex', domain='QQ')
    return G.reduce(sp.expand(target))[1] == 0, G


def main():
    out = []
    L = gram_schmidt(4)
    L3, L4 = L[3], L[4]
    print('L3 =', L3, '  L4 =', L4)
    on = [b / sp.sqrt(ip(b, b)) for b in L[:4]]
    K = lambda a: sp.expand(sum(b.subs(t, a) * b for b in on))
    K1, K0 = K(1), K(0)
    print('K_1 =', sp.factor(K1), '  K_0 =', sp.factor(K0))
    assert sp.expand(K1 - 4 * (35 * t**3 - 45 * t**2 + 15 * t - 1)) == 0
    assert sp.expand(K0 + 4 * (35 * t**3 - 60 * t**2 + 30 * t - 4)) == 0
    for a in range(4):
        assert ip(K1, t**a) == 1 and ip(K0, t**a) == (1 if a == 0 else 0)
    print('K_1, K_0 agree with the note; reproducing property on t^0..t^3: ok')
    # Radau: q of degree 3 with (t-1) q orthogonal to P_2 (right), t q orthogonal to P_2 (left)
    q = sp.symbols('q0:3')
    for name, w, Kx in (('IIA (node 1)', 1 - t, K1), ('IA (node 0)', t, K0)):
        Q = t**3 + q[2] * t**2 + q[1] * t + q[0]
        sol = sp.solve([ip(w * Q, t**a) for a in range(3)], q)
        Q = sp.expand(Q.subs(sol))
        ratio = sp.simplify(Kx / Q)
        print(f'Radau {name}: free-node polynomial {Q}; K/that = {ratio}')
        assert ratio.is_number
        # roots real, simple, in (0,1)
        P = sp.Poly(Q, t)
        assert sp.degree(sp.gcd(P, P.diff(t))) == 0
        ivs = P.intervals()
        print('   isolating intervals:', [(str(a), str(b)) for (a, b), m in ivs])
        assert len(ivs) == 3 and all(a >= 0 and b <= 1 and m == 1 for (a, b), m in ivs)
        assert P.eval(0) != 0 and P.eval(1) != 0
    print('weights positive: for an interior node r_k, l_k^2 has degree 6 <= exactness 6, so w_k = int l_k^2 > 0 [P]')
    # uniqueness: 5 distinct nodes, moments up to degree 6 -> Vandermonde 7x5 has rank 5
    z = sp.symbols('z0:5')
    V = sp.Matrix(7, 5, lambda i, j: z[j]**i)
    print('5-point rule unique: rank of 7x5 Vandermonde with distinct nodes = 5 (leading 5x5 minor is Vandermonde) [P]')

    # L4 + (2/7) L3 = -t K_0/140, beta from (L4 + beta L3)(0) = 0
    beta = sp.solve(L4.subs(t, 0) + x * L3.subs(t, 0), x)[0]
    print('beta from (L4 + beta L3)(0) = 0:', beta)
    assert beta == sp.Rational(2, 7)
    assert sp.expand(L4 + beta * L3 + t * K0 / 140) == 0
    print('L4 + (2/7) L3 = -t K_0/140: ok')

    k1 = sp.expand(K1 / 4)
    k0 = sp.expand(-K0 / 4)
    K1s = lambda e: sp.expand(k1.subs(t, e))
    K0s = lambda e: sp.expand(k0.subs(t, e))
    r, s_, c1, c2, c3, c4, c5, c6 = sp.symbols('r s c1 c2 c3 c4 c5 c6')
    checks = [
        ('4f c1=1: first k with c_k != 1: c^3/6 = c^2/2 and K1(c)=0', [r**3 / 6 - r**2 / 2, K1s(r)], [r]),
        ('4f c1 in R1 and 3c1 in R1', [K1s(c1), K1s(3 * c1)], [c1]),
        ('4f |T|=3, s=5: c2=3c1, 2c1=1+c4, c2,c4 in R1 (no ordering used)', [K1s(c2), K1s(c4), c2 - 3 * c1, 2 * c1 - 1 - c4], [c1, c2, c4]),
        ('4f |T|=4: r, r2 in R1 with 2r = 1 + r2', [K1s(r), K1s(s_), 2 * r - 1 - s_], [r, s_]),
        ('4g c2 in R0 and 2c2 in R0', [K0s(c2), K0s(2 * c2)], [c2]),
        ('4g (a): c3 in R0, c6 = c2 = c3/2, c5 in R0, 3c6 = 2 + c5', [K0s(c3), K0s(c5), c6 - c3 / 2, 3 * c6 - 2 - c5], [c3, c5, c6]),
        ('4g (b): c6 = 0, c5 in R0, 3c6 = 2 + c5', [K0s(c5), 3 * 0 - 2 - c5], [c5]),
        ('4g (c): r, r2 in R0, 3r = 2 + r2', [K0s(r), K0s(s_), 3 * r - 2 - s_], [r, s_]),
    ]
    for name, polys, gens in checks:
        ok = groebner_is_one(polys, gens)
        print(f'[{"ok" if ok else "FAIL"}] Groebner basis over Q is [1]: {name}')
        assert ok
    for name, a, b in (('res(K1(t), K1(3t))', K1s(t), K1s(3 * t)), ('res(K1(t), K1((1+t)/2))', K1s(t), K1s((1 + t) / 2)),
                       ('res(K0(t), K0(2t))', K0s(t), K0s(2 * t)), ('res(K0(t), K0(3t-2))', K0s(t), K0s(3 * t - 2))):
        print(f'{name} (K/4 normalization) = {sp.resultant(a, b, t)}')
    print('K1(0) =', K1.subs(t, 0), ' K1(3) =', K1.subs(t, 3), ' K_0(-2) =', K0.subs(t, -2), ' K_1(1) =', K1.subs(t, 1))

    # column lemma, first and second form; z1, z2 encode d != 0, c != 1
    X, Y, d, c, xx, z1, z2, sig = sp.symbols('X Y d c xx z1 z2 sig')
    p0 = (1 - c)**2 / 2
    p1 = (1 - c)**2 * (2 + c) / 6
    p2 = sp.expand(sp.integrate(sp.integrate(t**2, (t, t, 1)), (t, t, 1)).subs(t, c))
    hyp = [d * z1 - 1, (1 - c) * z2 - 1]
    ok, _ = in_ideal(3 * xx - 2 - c, [X - d * p0, xx * X - d * p1] + hyp, [X, xx, d, c, z1, z2])
    print(f'[{"ok" if ok else "FAIL"}] column lemma 1st form: 3x - 2 - c_j in the ideal')
    assert ok
    ok, _ = in_ideal(2 * xx - 1 - c, [X + Y - d * p0, xx * X + Y - d * p1, xx**2 * X + Y - d * p2] + hyp,
                     [X, Y, xx, d, c, z1, z2])
    print(f'[{"ok" if ok else "FAIL"}] column lemma 2nd form: 2x - 1 - c_j in the ideal')
    assert ok
    ok = groebner_is_one([Y - d * p0, Y - d * p1] + hyp, [Y, d, c, z1, z2])
    print(f'[{"ok" if ok else "FAIL"}] column lemma, only stage 6 (node 1) follows: ideal = [1]')
    assert ok
    # c_k0 = 3 c_1: sigma = c^2/2, c1 sigma = c^3/6, c != 0
    ok, _ = in_ideal(xx - 3 * c1, [sig - xx**2 / 2, c1 * sig - xx**3 / 6, xx * z1 - 1], [sig, xx, c1, z1])
    print(f'[{"ok" if ok else "FAIL"}] c_k0 = 3 c_1 from (A1)_k0 = c^2/2, (Ac)_k0 = c_1 (A1)_k0 = c^3/6, c != 0')
    assert ok
    ok, _ = in_ideal(xx - 2 * c2, [c2 * sig - xx**3 / 6, c2**2 * sig - xx**4 / 12, xx * z1 - 1], [sig, xx, c2, z1])
    print(f'[{"ok" if ok else "FAIL"}] c_k* = 2 c_2 from c_2 sigma = c^3/6, c_2^2 sigma = c^4/12, c != 0')
    assert ok
    print('ALL HAND-PROOF CHECKS PASSED')


if __name__ == '__main__':
    main()
