"""Singular input for the caterpillar conditions of ERK (p, s) or DIRK (p, s) with a_11 = 0 [for exact dimensions, X].

Usage: python3 gen_sing.py KIND P S [endO] [decomp] > file.sing
KIND: erk (A strictly lower), dirkO (A lower, a_11 = 0), dirk (A lower).
endO: add c_s = 1 and a_ss = 0.  decomp: also minimal associated primes (minAssGTZ) and their dimensions.
Words ending in C are dropped (same column as the word ending in A). c = A 1 is substituted.
"""
import itertools
import sys
from fractions import Fraction

import sympy as sp


def main():
    kind, p, s = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    endO = "endO" in sys.argv[4:]
    decomp = "decomp" in sys.argv[4:]
    A = sp.zeros(s, s)
    names = []
    for i in range(s):
        for j in range(i + 1):
            if j == i and (kind == "erk" or (kind == "dirkO" and i == 0) or (endO and i == s - 1)):
                continue
            v = sp.Symbol(f"a{i + 1}_{j + 1}")
            A[i, j] = v
            names.append(v)
    b = [sp.Symbol(f"b{i + 1}") for i in range(s)]
    names += b
    one = sp.ones(s, 1)
    c = A * one
    eqs = []
    words = [()]
    for L in range(1, p):
        words += [w for w in itertools.product("AC", repeat=L) if w[-1] == "A"]
    for w in words:
        v = one
        f = {0: Fraction(1)}
        for x in reversed(w):
            if x == "A":
                v = A * v
                f = {k + 1: q / (k + 1) for k, q in f.items()}
            else:
                v = sp.Matrix([c[i] * v[i] for i in range(s)])
                f = {k + 1: q for k, q in f.items()}
        val = sum(q / (k + 1) for k, q in f.items())
        e = sp.expand(sum(b[i] * v[i] for i in range(s)) - sp.Rational(val.numerator, val.denominator))
        eqs.append(e)
    if endO:
        eqs.append(sp.expand(c[s - 1] - 1))
    vs = ",".join(str(x) for x in names)
    print(f"// {kind} p={p} s={s} endO={endO}: {len(names)} unknowns, {len(eqs)} equations")
    print(f"ring r = 0, ({vs}), dp;")
    print("option(redSB);")
    print("ideal I = " + ",\n".join(str(e).replace("**", "^") for e in eqs) + ";")
    print("ideal G = std(I);")
    print('"dim:"; dim(G);')
    print('"is one:"; G[1] == 1;')
    if decomp:
        print('LIB "primdec.lib";')
        print("list L = minAssGTZ(G);")
        print('"number of minimal primes:"; size(L);')
        print('int i; for (i = 1; i <= size(L); i++) { "prime", i, "dim", dim(std(L[i])); L[i]; }')
    print("quit;")


if __name__ == "__main__":
    main()
