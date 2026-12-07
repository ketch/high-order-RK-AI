"""Checks for CHECK.md. Run in this directory: python3 check.py (a few seconds, exact arithmetic)."""
import glob
import itertools
import sympy as sp

# 1. Both tables
assert [(3*p + 1)//2 for p in range(11, 21)] == [17, 18, 20, 21, 23, 24, 26, 27, 29, 30]
T = {p: (5*(p//2) - 11 if p % 2 == 0 else 5*(p//2) - 8) for p in range(11, 21)}
assert list(T.values()) == [17, 19, 22, 24, 27, 29, 32, 34, 37, 39]
for p in range(11, 200):                       # the count, from the stated dimensions
    q = p//2
    assert q - 1 <= p - 5
    E = q + 1 + 2*q - 5
    if p % 2 == 0:
        assert q - 1 >= 5 and E + 2*(q-1) - 5 == 5*q - 11
    else:
        assert E + 1 + 2*q - 5 == E + 2*q - 4 == 5*q - 8
print("tables and count: ok")

# 2. eq:quad and eq:cubic, with the recursion eq:rec and the formulas eq:three
lam, chi, xi, be, ga, ep, th, j, a = sp.symbols("lam chi xi be ga ep th j a")
am, ap = (j-th)*a/xi, xi*a/(j+1-th)            # a_{j-2}, a_j in terms of a = a_{j-1}
rel = (j+1)*lam*a - chi*lam*am - be*a - ga*ap
assert sp.simplify(rel*(j+1-th)/a - ((lam*(j+1) - lam*chi/xi*(j-th) - be)*(j+1-th) - ga*xi)) == 0
for J in range(2, 8):
    f = sp.factorial
    rel = ((J+1)*lam*xi**J/f(J) - chi*lam*xi**(J-1)/f(J-1)
           - be*xi**J/f(J) - ga*xi**(J+1)/f(J+1) - ep*xi**(J+2)/f(J+2))
    cub = (lam*xi*(J+1) - lam*chi*J - be*xi)*(J+1)*(J+2) - ga*xi**2*(J+2) - ep*xi**3
    assert sp.expand(rel*f(J+2)/xi**(J-1) - cub) == 0
n1 = lambda i: xi**(i+2)/sp.factorial(i+2)
n2 = lambda i: xi**(i+1)/sp.factorial(i+1)
n3 = lambda i: xi**i/sp.factorial(i)
for i in range(1, 8):                          # eq:three satisfies eq:shift, theta = -1, also for j = 1
    assert n2(i+1) == n1(i) and n3(i+1) == n2(i)
    assert sp.expand((i+1)*n2(i+1) - xi*n2(i) + n1(i)) == 0
    assert sp.expand((i+1)*n3(i+1) - xi*n3(i)) == 0
print("Steps 3, 4, 5: ok")


# 3. dim F_k of the stored 14-stage tableaux, from the definition of F_k by residuals
def add(basis, v, P):
    v = [x % P for x in v]
    for piv, w in basis:
        if v[piv]:
            m = v[piv]
            v = [(x - m*y) % P for x, y in zip(v, w)]
    for i, x in enumerate(v):
        if x:
            inv = pow(x, -1, P)
            basis.append((i, [y*inv % P for y in v]))
            return True
    return False


def dims(A, C, z, P, kmax):
    n = len(z)
    mA = lambda v: [sum(A[i][l]*v[l] for l in range(n)) % P for i in range(n)]
    mC = lambda v: [C[i]*v[i] % P for i in range(n)]
    assert mA(z) == mC(z)
    basis, gens, out, pw = [], [], [0], [z]
    for k in range(2, kmax+1):
        pw.append(mC(pw[-1]))                  # pw[i] = C^i z
        new = [g(v) for v in gens for g in (mA, mC)]
        Ck = mC(pw[-1])
        new.append([(x - pow(k, -1, P)*y) % P for x, y in zip(mA(pw[-1]), Ck)])
        gens = gens + [v for v in new if add(basis, v, P)]
        out.append(len(basis))
    return out


files = [glob.glob(f"../order10_short/tableau_F{P}_*.txt") for P in (13, 73, 463, 1231)]
assert all(len(f) == 1 for f in files)
for (name,), P in zip(files, (13, 73, 463, 1231)):
    n = 14
    A = [[0]*n for _ in range(n)]
    vec = {s: [None]*n for s in ("c", "eta", "b")}
    for line in open(name):
        t = line.split()
        if t[0] == "#":
            continue
        if t[0] == "a":
            A[int(t[1])-1][int(t[2])-1] = int(t[3]) % P
        else:
            vec[t[0]][int(t[1])-1] = int(t[2]) % P
    c, eta, b = vec["c"], vec["eta"], vec["b"]
    assert all(A[i][l] == 0 for i in range(n) for l in range(i, n))
    for L in range(10):                        # all words of length <= 9
        for w in itertools.product("XY", repeat=L):
            v, co = eta, 1
            for d, s in enumerate(w, 1):       # the first letter applied acts on degree d-1
                if s == "X":
                    v = [sum(A[i][l]*v[l] for l in range(i)) % P for i in range(n)]
                    co = co*pow(d, -1, P) % P
                else:
                    v = [c[i]*v[i] % P for i in range(n)]
            assert (sum(x*y for x, y in zip(b, v)) - co*pow(L+1, -1, P)) % P == 0
    d = dims(A, c, eta, P, 9)
    Ar = [[A[n-1-l][n-1-i] for l in range(n)] for i in range(n)]
    r = dims(Ar, [(1-x) % P for x in c[::-1]], b[::-1], P, 9)     # asserts h = 0
    print(f"F_{P}: dim F_1..F_9 = {d}, reflection {r}")
    assert d[5] == r[5] == 7
print("order 10 tableaux: ok")
