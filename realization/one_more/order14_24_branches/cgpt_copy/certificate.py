"""Homogeneous rank certificates for the mixed pair. Variables are f_1,...,f_5."""
import itertools as it
import math
import os
import subprocess
import tempfile
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

import sympy as S

HERE = Path(__file__).resolve().parent
X = S.symbols("f1:6")
R = S.QQ.poly_ring(*X).ring
F = [R.zero, *R.gens]
K = [0, 1, -27, 225, -825, 1485, -1287, 429]


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum(((-1)**j * a * det([r[:j]+r[j+1:] for r in rows[1:]])
                for j,a in enumerate(rows[0]) if a), R.zero)


def column(i, shift):
    j = i-shift
    return F[j] if 0 <= j < len(F) else R.zero


def common(kernel=K):
    rows = []
    for i in range(1, 8):
        jj = column(i, 2) * Q(1, i*(i-1)) if i >= 3 else R.zero
        rows.append([column(i, k) for k in range(3)] + [jj, R(kernel[i])])
    return [det([rows[i] for i in I]) for I in it.combinations(range(7), 5)]


def moments():
    return [sum((F[i] * Q(math.factorial(i)*math.factorial(j), math.factorial(i+j+3))
                for i in range(1,6)), R.zero) for j in range(7)]


def geometric_minors(terms):
    a,b,c,d = terms
    return [a*c-b*b, b*d-c*c, a*d-b*c]


def ialpha():
    m = moments()
    return geometric_minors([m[j] * Q(1, j*(j-1)) for j in range(3,7)])

def integer_poly(pol):
    L = math.lcm(*(int(a.denominator) for a in pol.values()))
    coeff = {e: int(a*L) for e,a in pol.items()}
    d = math.gcd(*coeff.values())
    return {e: a//d for e,a in coeff.items()}


@lru_cache(None)
def mons(deg,n=5):
    if n == 1:
        return [(deg,)]
    return [(a,)+v for a in range(deg+1) for v in mons(deg-a,n-1)]


def rank_test(equations,D,p):
    basis = {e:i for i,e in enumerate(mons(D))}
    rows = 0
    data = []
    for eq in equations:
        if not eq:
            continue
        z = integer_poly(eq)
        h = sum(next(iter(z)))
        if h <= D:
            mul = mons(D-h)
            data.append(([(e,a%p) for e,a in z.items() if a%p],mul))
            rows += len(mul)
    if rows*len(basis)>30000000:
        raise ValueError("matrix exceeds allocation budget")
    with tempfile.TemporaryFile(dir=HERE,mode="w+") as matrix:
        print(rows,len(basis),p,file=matrix)
        for terms,mul in data:
            for u in mul:
                def entries():
                    for e,a in terms:
                        k=tuple(map(int.__add__,u,e))
                        yield f"{basis[k]} {a}"
                print(len(terms)," ".join(entries()),file=matrix)
        matrix.seek(0)
        rank=int(subprocess.check_output([os.environ["RANK_EXE"]],stdin=matrix))
    print(f"degree {D}: {rows} x {len(basis)}, rank modulo {p} = {rank}",flush=True)
    return rank==len(basis)


if __name__=="__main__":
    import sys
    D = int(sys.argv[1]) if len(sys.argv)>1 else 8
    print("I-alpha",flush=True)
    rank_test(common()+ialpha(),D,1009)
