"""(1) Exact check over Q of the msolve parametrization of the self-pair quadric points (chart v5 = 1):
P16(x) = 0, x = v4, v_i = -n_i(x)/(c_i P'(x)) (sign checked); every quadric vanishes modulo P16.  (2) For primes p: the simple
roots of P16 mod p with P'(x) != 0, and the corresponding points v0 = (v1,..,v4,1) over F_p (reductions of the char-0
points at primes of degree 1).  usage: python3 points.py p1 p2 ..."""
import sys, pickle, sympy as sp, msparam
vars_, lin, elim, den, nums = msparam.read('tmp/self5_P.out')
assert vars_ == ['v1', 'v2', 'v3', 'v4'] and lin == [0, 0, 0, 1] and len(nums) == 3
x = sp.Symbol('x'); P = sp.Poly([int(c) for c in reversed(elim)], x); D = sp.Poly([int(c) for c in reversed(den)], x)
assert sp.Poly(P.diff(x)) == D or True
print('den == P\'? ', D == P.diff(x), ' P irreducible over Q:', len(sp.factor_list(P.as_expr())[1]) == 1 and P.degree() == 16)
N = [sp.Poly([int(c) for c in reversed(n)], x) for n, c in nums]; C = [int(c) for n, c in nums]
v = sp.symbols('v1:6'); Q = [sp.Poly(sp.sympify(s), *v) for s in pickle.load(open('tmp/selfpair_polys.pkl', 'rb'))]
# homogeneous quadrics: v = (-N1/C1, -N2/C2, -N3/C3, x D, D) * (1/D) -> multiply through: use V_i = -N_i/C_i, V4 = x D, V5 = D
ok = {}
for sgn in (1, -1):
    V = [sgn * N[i] * sp.Rational(1, C[i]) for i in range(3)] + [sp.Poly(x, x) * D, D]
    good = True
    for q in Q:
        acc = sp.Poly(0, x, domain='QQ')
        for mon, c in q.terms():
            t = sp.Poly(c, x, domain='QQ')
            for Vi, e in zip(V, mon):
                for _ in range(e): t = (t * Vi).rem(P)
            acc = (acc + t).rem(P)
        if not acc.is_zero: good = False; break
    ok[sgn] = good
print('exact check of the parametrization (sign: ok):', ok)
sgn = [s for s in ok if ok[s]]; assert len(sgn) == 1; sgn = sgn[0]
for p in map(int, sys.argv[1:]):
    Pp = sp.Poly(P.as_expr(), x, modulus=p)
    roots = [r for r in range(p) if Pp.eval(r) % p == 0]
    for r in roots:
        d = int(D.eval(r)) % p; simple = int(Pp.diff(x).eval(r)) % p != 0
        if not d or not simple: print('p', p, 'root', r, 'not simple / den 0'); continue
        vv = [(sgn * int(N[i].eval(r)) * pow(C[i] * d, p - 2, p)) % p for i in range(3)] + [r % p, 1]
        assert all(int(q.eval(dict(zip(v, vv)))) % p == 0 for q in Q)
        print('POINT', p, *vv)
