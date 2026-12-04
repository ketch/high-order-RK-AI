"""Independent symbolic-nu elimination for Step 4 of cgpt/right-cut-proof-A.md (proof checker, 2026-12-04).
Encoding (mine, independent of pa2/symA.py): L(t^k) = k!/((nu+1)...(nu+k+1)) (the weight (1-t)^nu/nu!), J = int_0^t;
p from the moment equations by exact linear solve, scaled by its common denominator; q = quotient of p by (t-y),
remainder p(y); row 1 with an explicit unknown c8 (I_{j+1} = c8 I_j, j = 0,1,2); rows 2-4 with G_j = L(J^j g).
Every equation is replaced by its numerator after combining fractions; the discarded denominators are printed
(they must have no root nu >= 0). Lex Groebner basis with nu last; the basis elements free of the other
variables generate the elimination ideal in Q[nu].
usage: python check_A_sym.py fam tail     (fam 0 geometric, 1 only m4, 2 only m1; tail 0..3; tail 4 = row 1 via the three minors, no c8)"""
import sys, time
import sympy as sp
t, x, y, c8, nu = sp.symbols("t x y c8 nu")
a = sp.symbols("a0:4")
mu = lambda k: sp.factorial(k) / sp.rf(nu + 1, k + 1)
def L(f):
    P = sp.Poly(sp.expand(f), t)
    return sp.together(sum(co * mu(k) for (k,), co in P.terms()))
def Jj(f, j):
    for _ in range(j):
        f = sp.integrate(f, (t, 0, t))
    return sp.expand(f)
fam, tail = int(sys.argv[1]), int(sys.argv[2])
mv, h = [([1, x, x**2, x**3], t * (t - x) * (2 * t - x)), ([0, 0, 0, 1], t * (t - x)), ([1, 0, 0, 0], t**2 * (t - x))][fam]
pg = sum(a[i] * t**i for i in range(4))
sol = sp.solve([L(pg * t**(i + 1)) - mv[i] for i in range(4)], a, dict=True)[0]
coef = [sp.factor(sp.together(sol[ai])) for ai in a]
D = sp.lcm([sp.denom(cf) for cf in coef])
p = sp.expand(sum(sp.cancel(coef[i] * D) * t**i for i in range(4)))
dropped = [("p scale", sp.factor(D))]
q, rem = sp.div(p, t - y, t)
eqs_raw = [rem, L(q * Jj(h, 2))]
g = sp.expand((t - y) * h)
G = [L(Jj(g, j)) for j in range(4)]
I = [L(t**j * g) for j in range(4)]
eqs_raw += [[I[1] - c8 * I[0], I[2] - c8 * I[1], I[3] - c8 * I[2]], [G[1], G[2]], [G[2], G[3]], [G[3], y - 1],
            [I[0] * I[2] - I[1]**2, I[1] * I[3] - I[2]**2, I[0] * I[3] - I[1] * I[2]]][tail]
eqs = []
for e in eqs_raw:
    num, den = sp.fraction(sp.factor(sp.together(e)))
    dropped.append(("den", den))
    eqs.append(sp.expand(num))
gens = ((c8,) if tail == 0 else ()) + (y, x, nu)
t0 = time.time()
B = sp.groebner(eqs, *gens, order="lex", domain=sp.QQ)
elim = [sp.factor(b) for b in B.exprs if b.free_symbols <= {nu}]
bad = []
for e in elim:
    for fac, _ in sp.factor_list(e)[1]:
        for r in sp.Poly(fac, nu).real_roots():
            if r >= 0 and r == int(r):
                bad.append(r)
dden = sorted({str(sp.factor(d)) for _, d in dropped if d != 1})
print(f"fam {fam} tail {tail} time {time.time()-t0:.1f}s elim: {elim}  nonneg integer roots: {bad}  dropped factors: {dden}", flush=True)
