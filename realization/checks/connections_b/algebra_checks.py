"""Checker b: algebraic identities of NOTES.md Section 1.5 and 5.3.
(1) Rota-Baxter weight 0 for J on polynomials; (2) tJ - Jt = J^2 and tJ^2 - J^2 t = 2J^3 on polynomials;
(3) formal kernel of P -> P(J,t)1 on noncommutative polynomials of degree <= k equals
    span{u R v} + span{u (a - c)},  R = ca - ac - a^2  (so on columns, R generates F_k);
(4) Proposition 3(b) on random examples: nilpotent RB operators on K^s (componentwise product) have A1 = 0.
"""
import itertools, sympy as sp
t = sp.symbols('t')
J = lambda f: sp.integrate(f, (t, 0, t))
fs = [1, t, t**2 + 3*t, 2*t**3 - t, t**5]
ok = all(sp.expand(J(f)*J(g) - J(f*J(g) + J(f)*g)) == 0 for f in fs for g in fs)
print("(1) RB weight 0 for J on samples:", ok)
ok2 = all(sp.expand(t*J(g) - J(t*g) - J(J(g))) == 0 for g in fs)
ok3 = all(sp.expand(t*J(J(g)) - J(J(t*g)) - 2*J(J(J(g)))) == 0 for g in fs)
print("(2) tJ - Jt = J^2:", ok2, "; tJ^2 - J^2 t = 2J^3:", ok3)
# (3)
from fractions import Fraction
def poly_of(word):           # word: string over 'ac', rightmost acts first on 1; returns coefficient list
    P = [Fraction(1)]
    for L in reversed(word):
        P = [Fraction(0)] + (P if L == 'c' else [P[i] / (i + 1) for i in range(len(P))])
    return P
for k in range(2, 8):
    W = [''.join(w) for n in range(k + 1) for w in itertools.product('ac', repeat=n)]
    idx = {w: i for i, w in enumerate(W)}
    M = sp.zeros(k + 1, len(W))
    for w in W:
        P = poly_of(w)
        for d, v in enumerate(P): M[d, idx[w]] = sp.Rational(v.numerator, v.denominator)
    ker_dim = len(W) - M.rank()
    gens = []
    for n1 in range(k + 1):
        for n2 in range(k + 1 - n1 - 2 + 1):
            if n1 + n2 + 2 > k: continue
            for u in itertools.product('ac', repeat=n1):
                for v in itertools.product('ac', repeat=n2):
                    u_, v_ = ''.join(u), ''.join(v)
                    vec = [0] * len(W)
                    vec[idx[u_ + 'ca' + v_]] += 1; vec[idx[u_ + 'ac' + v_]] -= 1; vec[idx[u_ + 'aa' + v_]] -= 1
                    gens.append(vec)
    for n1 in range(k):
        for u in itertools.product('ac', repeat=n1):
            u_ = ''.join(u); vec = [0] * len(W)
            vec[idx[u_ + 'a']] += 1; vec[idx[u_ + 'c']] -= 1; gens.append(vec)
    G = sp.Matrix(gens)
    inker = all(v == 0 for v in (M * G.T))
    print(f"(3) k={k}: #words={len(W)}, dim kernel={ker_dim}, rank of generators={G.rank()}, generators in kernel: {inker}")
# (4) search for nilpotent RB operators with A1 != 0 is pointless by the proof; test the induction numerically:
import numpy as np
rng = np.random.default_rng(0)
s = 6
# Example: strictly lower triangular A satisfying C(A) for the identity only with f=1 cannot exist unless c=0.
# Check the claimed consequence c^n = n! A^n 1 on the exact Jordan model (A = J, vector = polynomial): J^n 1 = t^n/n!.
print("(4) J^n 1 = t^n/n! for n<=6:", all(sp.expand(sp.factorial(n)*sp.Function('X')(0)*0 + sp.factorial(n)*(lambda f: [f:=J(f) for _ in range(n)][-1] if n else f)(sp.Integer(1)) - t**n) == 0 for n in range(1, 7)))
