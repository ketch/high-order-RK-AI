"""Own construction of the eight central bilinear forms of A2 (interior/README.md, Branch 3):
pair L f, L x f, L J f, L x^2 f, L x J f, J^2 f, x J^2 f, J^3 f with g, L = x - w,
B(x^i, x'^j) = i! j! / (i+j+1)!, f = sum_{i=1..5} f_i x^i, g = sum_{j=1..5} g_j x'^j.
Polynomials in w are lists of Fractions (index = power of w).
A[r][i][j] = coefficient of f_i g_j in form r (r = 0..7, i, j = 0..4 for exponents 1..5)."""
from fractions import Fraction as Fr
from math import factorial

def Bm(i, j):
    return Fr(factorial(i) * factorial(j), factorial(i + j + 1))

# polynomial in x with coefficients that are w-polys: dict exp -> list
def wadd(a, b):
    n = max(len(a), len(b)); return [(a[k] if k < len(a) else 0) + (b[k] if k < len(b) else 0) for k in range(n)]
def wscale(a, c): return [c * x for x in a]
def wmulw(a): return [Fr(0)] + list(a)          # multiply by w

def xmul(p):  return {e + 1: c for e, c in p.items()}
def Jop(p):   return {e + 1: [x / (e + 1) for x in c] for e, c in p.items()}
def Lop(p):   # (x - w) p
    out = {}
    for e, c in p.items():
        out[e + 1] = wadd(out.get(e + 1, [Fr(0)]), c)
        out[e] = wadd(out.get(e, [Fr(0)]), wscale(wmulw(c), -1))
    return out

def forms_of_monomial(i):
    f = {i: [Fr(1)]}
    return [Lop(f), Lop(xmul(f)), Lop(Jop(f)), Lop(xmul(xmul(f))), Lop(xmul(Jop(f))),
            Jop(Jop(f)), xmul(Jop(Jop(f))), Jop(Jop(Jop(f)))]

def pair(p, j):  # B(p(x), x'^j) as w-poly
    out = [Fr(0)]
    for e, c in p.items():
        out = wadd(out, wscale(c, Bm(e, j)))
    return out

def central_matrix():
    A = [[[None] * 5 for _ in range(5)] for _ in range(8)]
    for i in range(1, 6):
        fl = forms_of_monomial(i)
        for r in range(8):
            for j in range(1, 6):
                A[r][i - 1][j - 1] = pair(fl[r], j)
    return A

def weval(a, w):
    return sum(c * w ** k for k, c in enumerate(a))

if __name__ == '__main__':
    A = central_matrix()
    for r in range(8):
        print(r, max(len(A[r][i][j]) for i in range(5) for j in range(5)) - 1)
