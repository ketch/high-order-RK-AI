"""Q6 Levels, alpha: independence of N_7, theta N_7, N_9 on V_5 (moments on t^1..t^5).
N_7(t^j) = F_j; theta N_7(t^j) = j F_j; N_9(t^1) = z (free), N_9(t^j) = j F_{j-1} (j >= 2) since N_9 o J = N_7."""
import sympy as sp
k, d, z = sp.symbols('k d z')
def rows(F):
    r1 = [F(j) for j in range(1, 6)]
    r2 = [j*F(j) for j in range(1, 6)]
    r3 = [z] + [j*F(j - 1) for j in range(2, 6)]
    return sp.Matrix([r1, r2, r3])
FI = lambda j: j + (d if j == 1 else 0)
a = k**3*(6*k**2 - 15*k + 10)
FII = lambda j: k**j - a
for nm, F in [('I', FI), ('II', FII)]:
    M = rows(F)
    # 3x3 minors on columns 2..5 only (independent of z) and all
    from itertools import combinations
    mins = [sp.factor(M[:, list(c)].det()) for c in combinations(range(5), 3)]
    G = None
    for m in mins:
        if m != 0:
            G = m if G is None else sp.gcd(G, m)
    print(nm, 'gcd of 3x3 minors:', sp.factor(G))
    minsz = [sp.factor(M[:, list(c)].det()) for c in combinations(range(1, 5), 3)]
    Gz = None
    for m in minsz:
        if m != 0:
            Gz = m if Gz is None else sp.gcd(Gz, m)
    print(nm, 'gcd of 3x3 minors on t^2..t^5 (no z):', sp.factor(Gz))
