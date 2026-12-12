# Exploration: structure of the moment rows of the I-alpha source identity (checker B).
# Polynomials are coefficient lists [a0, a1, ..., a7] in t.  B(t^i, t^j) = i! j!/(i+j+1)!.
import sympy as sp
from math import factorial

N = 9  # coefficients up to t^8

def Bmon(i, j):
    return sp.Rational(factorial(i) * factorial(j), factorial(i + j + 1))

def B(f, g):
    return sp.expand(sum(f[i] * g[j] * Bmon(i, j) for i in range(len(f)) for j in range(len(g)) if f[i] != 0 and g[j] != 0))

def J(f):
    out = [0] * (len(f) + 1)
    for i, a in enumerate(f):
        out[i + 1] = a / sp.Integer(i + 1)
    return out

def der(f):
    return [sp.Integer(i) * f[i] for i in range(1, len(f))] + [0]

def mulT(f):
    return [0] + list(f)

def add(*fs):
    L = max(len(f) for f in fs)
    return [sp.expand(sum((f[i] if i < len(f) else 0) for f in fs)) for i in range(L)]

def scal(a, f):
    return [sp.expand(a * x) for x in f]

K = [0, 1, -27, 225, -825, 1485, -1287, 429]
Kp = der(K)

def Dop(z, f):
    # D_z f = (t - z) f' + z f'(0) K'
    fp = der(f)
    return add(mulT(fp), scal(-z, fp), scal(z * fp[0], Kp))

def mom(f, j):
    return B(J(f), [0] * j + [1])

if __name__ == "__main__":
    # checks of K
    for j in range(1, 7):
        assert B(K, [0] * j + [1]) == 0
    assert Kp[0] == 1 and sum(K) == 1
    kappa = B(K, [1])
    print("kappa =", kappa)
    # B(K', g) = kappa g'(0) for g in V_6
    gs = sp.symbols("g1:7")
    g = [0] + list(gs)
    assert sp.expand(B(Kp, g) - kappa * der(g)[0]) == 0
    print("[X] B(K',g) = kappa g'(0) on V_6")
    # moment matrix and inverse
    M = sp.Matrix(6, 6, lambda j, i: sp.Rational(factorial(i + 1) * factorial(j + 1), factorial(i + j + 4)))
    # check M against mom()
    for i in range(6):
        e = [0] * (i + 2); e[i + 1] = 1
        for j in range(6):
            assert mom(e, j + 1) == M[j, i]
    print("[X] moment matrix entries i!j!/(i+j+2)!, det =", M.det())
    # recurrence m_j(D_z f) = j(1-z) m_{j-1}(f) - (j+2) m_j(f), j>=1
    z, y, s, beta = sp.symbols("z y s beta")
    f = [0] + list(sp.symbols("f1:7"))
    for j in range(1, 7):
        lhs = mom(Dop(z, f), j)
        rhs = j * (1 - z) * mom(f, j - 1) - (j + 2) * mom(f, j)
        assert sp.expand(lhs - rhs) == 0, j
    print("[X] m_j(D_z f) = j(1-z) m_{j-1}(f) - (j+2) m_j(f), j = 1..6")
