"""Admissible weights (1-t)^nu q(t) at (5,5) for symbolic nu > -1 (proof NOTES Sec. 2b).
Input: the weight-free (5,5) moment classification (FINDINGS 21, mod one prime): admissible (m1..m4) are
(i) point masses m_k = m x^(k-1), all nonzero; (ii) m3 = m4 = 0, m1 m2 != 0; (iii) m2 = m3 = 0, m1 m4 != 0;
(iv) (m1,0,0,0); (v) (0,m2,0,0); and possibly (vi) (0,0,0,m4) (pattern {1,2,3} not decided).
Moments of (1-t)^nu t^a, up to the common factor Gamma(nu+1): a!/((nu+1)...(nu+a+1)).
Output: for q in W_1 nothing is admissible; for q in W_2 exactly five weights (3 point masses, (ii), (iii))."""
import itertools
import sympy as sp

nu, x = sp.symbols("nu x")
mu = lambda a: sp.factorial(a) / sp.prod([nu + i for i in range(1, a + 2)])
for deg in (1, 2):
    M = sp.Matrix([[mu(k + i) for i in range(deg + 1)] for k in range(1, 5)])  # rows m1..m4, columns q_i
    print(f"--- q in W_{deg}")
    for name, rows in [("(ii) m3=m4=0", [2, 3]), ("(iii) m2=m3=0", [1, 2]), ("(iv) m2=m3=m4=0", [1, 2, 3]),
                       ("(v) m1=m3=m4=0", [0, 2, 3]), ("(vi) m1=m2=m3=0", [0, 1, 2])]:
        S = M.extract(rows, list(range(deg + 1)))
        if S.rows == S.cols:
            print(name, "det:", sp.factor(S.det()))
        elif S.rows > S.cols:
            print(name, "minors:", [sp.factor(S.extract(list(r), list(range(deg + 1))).det())
                                    for r in itertools.combinations(range(S.rows), S.cols)])
        else:
            ns = S.nullspace()[0]; ns = sp.simplify(ns / ns[-1])
            print(name, "q:", [sp.factor(v) for v in ns], "moments:", [sp.factor(sp.simplify(v)) for v in M * ns])
    P = sp.Matrix.hstack(M, -sp.Matrix([1, x, x**2, x**3]))  # M q = m (1,x,x^2,x^3)
    if deg == 2:
        print("(i) point-mass nodes: det =", sp.factor(P.det()))
    else:
        mins = [sp.expand(sp.numer(sp.together(P.extract(list(r), [0, 1, 2]).det()))) for r in itertools.combinations(range(4), 3)]
        print("(i) point mass, Groebner basis of the 3x3 minors in (x, nu):",
              [sp.factor(g) for g in sp.groebner(mins, x, nu, order="lex").exprs])
