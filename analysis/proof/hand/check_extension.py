"""Test of HAND.md Sec. 5 (extension): a random point u of Sp_N(p-1,s-1) with c_i != 1 is extended to a
point (b, A) of Sp_n(p,s) with c_s = 1 and D(1)_n, by the explicit formulas; all spine words are checked
exactly. Cases (p,s) = (4,5) and (5,9) (enough stages for a random A to admit u),
with n = 0, 1, 2."""
import itertools, random
import sympy as sp
t = sp.symbols('t')
def words(L):
    for l in range(L + 1):
        yield from itertools.product("AC", repeat=l)
def image(w):
    f = t
    for op in reversed(w):
        f = sp.integrate(f, (t, 0, t)) if op == "A" else t * f
    return f
def vec(A, c, w):
    v = list(c)
    for op in reversed(w):
        v = [sum(A[i][j] * v[j] for j in range(len(c))) for i in range(len(c))] if op == "A" else [c[i] * v[i] for i in range(len(c))]
    return v
def L(m, f):
    return sp.integrate((1 - t)**m / sp.factorial(m) * f, (t, 0, 1))
random.seed(1)
for (p, s, n) in [(4, 5, 0), (4, 5, 1), (5, 9, 0), (5, 9, 2)]:
    N, S = n + 1, s - 1
    # random strictly lower A on S stages (rational), then solve the Sp_N(p-1,S) conditions for u (linear in u);
    # keep only cases where the linear system is consistent: choose u to fit, retrying random A.
    for attempt in range(200):
        A = [[sp.Rational(random.randint(-9, 9), random.randint(1, 9)) if j < i else 0 for j in range(S)] for i in range(S)]
        c = [sum(r) for r in A]
        if any(ci == 1 for ci in c[1:]):
            continue
        u = sp.symbols(f'u2:{S + 1}')
        uu = [0] + list(u)
        eqs = [sum(uu[i] * vec(A, c, w)[i] for i in range(S)) - L(N, image(w)) for w in words(p - 3)]
        sol = sp.solve(eqs, u, dict=True)
        if sol:
            uu = [0] + [sol[0].get(x, x).subs({y: 1 for y in u}) for x in u]
            break
    else:
        print("no u found for", (p, s, n)); continue
    b = [0] + [N * uu[i] / (1 - c[i]) for i in range(1, S)]
    b12 = L(n, t) - sum(b[i] * c[i] for i in range(S))
    assert b12 != 0
    row = [0] * S
    for i in range(1, S):
        row[i] = (uu[i] - sum(b[j] * A[j][i] for j in range(i + 1, S))) / b12
    row[0] = 1 - sum(row[1:])
    A2 = [r + [0] for r in A] + [row + [0]]
    c2 = [sum(r) for r in A2]
    b2 = b + [b12]
    assert c2[-1] == 1
    for i in range(1, s):   # D(1) on stages 2..s
        assert sp.simplify(sum(b2[j] * A2[j][i] for j in range(s)) - (1 - c2[i]) * b2[i] / N) == 0
    bad = [w for w in words(p - 2) if sp.simplify(sum(b2[i] * vec(A2, c2, w)[i] for i in range(s)) - L(n, image(w))) != 0]
    print((p, s, n), "extension satisfies all", sum(1 for _ in words(p - 2)), "spine words" if not bad else f"FAILS {bad}")
