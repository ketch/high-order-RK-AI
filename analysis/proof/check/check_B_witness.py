"""Exact test of step 2 of cgpt/right-cut-proof-B.md (the table for E) on the two exact (6,6) witnesses
(analysis/moments/witness_66_{234,345}.py), proof checker 2026-12-04. For a point of G(r;6,6) the
'right-cut' combinations vanishing on stages 2..6 are the combinations y of right words (|w| <= 3) with
sum y_w wc = 0 (all stages); their exact polynomials form E, and b plays the role of u_x. Expected:
supp(m) = {1,2} (pattern {3,4,5}) -> E = span{t^3, t^4}; supp(m) = {1,5} (pattern {2,3,4}) -> E = span{t^2, t^3}.
Also: irreducibility, dim P W_5(A_{1:6}) (Lemma W bound <= 2), and the moment vectors m1..m5."""
import sys, itertools, runpy, io, contextlib
import sympy as sp
sys.path.insert(0, "/Users/user/Research/Projects/2026_high_order_exact_RK/analysis/proof/check")
from check_red_rank import words
t = sp.symbols("t")
for name in ("witness_66_345", "witness_66_234"):
    with contextlib.redirect_stdout(io.StringIO()):
        g = runpy.run_path(f"/Users/user/Research/Projects/2026_high_order_exact_RK/analysis/moments/{name}.py")
    A = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in row] for row in g["A"]])
    b = sp.Matrix([sp.Rational(x.numerator, x.denominator) for x in g["b"]])
    c = A * sp.ones(6, 1); C = sp.diag(*c)
    def vv(w):
        v = c
        for z in reversed(w):
            v = A * v if z == "A" else C * v
        return v
    def im(w):
        f = t
        for z in reversed(w):
            f = sp.integrate(f, (t, 0, t)) if z == "A" else t * f
        return sp.expand(f)
    irr = sp.Matrix.hstack(*[vv(w)[1:, :] for w in words(4)]).rank()
    mom = [(b.T * C**(k - 1) * c)[0] for k in range(1, 6)]
    W3 = list(words(3))
    cons = sp.Matrix.vstack(*[((vv(w) / sp.Poly(im(w), t).LC() - C**len(w) * c)[1:6, :]).T for w in W3 if "A" in w])
    dW5 = 5 - cons.rank()
    V = sp.Matrix.hstack(*[vv(w) for w in W3])
    Hc = sp.Matrix([[sp.Poly(im(w), t).coeff_monomial(t**k) for w in W3] for k in range(1, 5)])
    Y = V[1:, :].nullspace()
    E = sp.Matrix.hstack(*[Hc * y for y in Y]) if Y else sp.zeros(4, 0)
    Erref = E.T.rref()[0]
    Erows = [list(Erref.row(i)) for i in range(Erref.rows) if any(Erref.row(i))]
    print(f"{name}: c = {list(c)}; irreducible rank {irr}/5; moments m1..m5 = {mom}; dim P W5(A) = {dW5}")
    print(f"   dim E = {len(Erows)}; E basis (coefficients of t, t^2, t^3, t^4): {Erows}")
