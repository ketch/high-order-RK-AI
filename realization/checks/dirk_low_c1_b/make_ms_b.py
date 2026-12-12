"""Check B: msolve inputs for DIRK order conditions (own code).

Unknowns: a_ij (1 <= j <= i <= s, row by row), b_1..b_s, plus extra variables for the added equations.
Equations: gamma(t) * sum_i b_i Phi_i(t) - 1 = 0 for all rooted trees t with |t| <= p (integer coefficients),
plus the extra equations given on the command line.
Polynomials are expanded with sympy and written term by term with coefficients reduced modulo the prime
(to the range [0, prime)); the writer asserts that no parenthesis appears in the file.

Usage: python3 make_ms_b.py s p prime OUTFILE [extra ...]
extra: inv11        t*a11 - 1
       invb1        u*b1 - 1
       invb2        u*b2 - 1
       invass       v*a_ss - 1
       invcs1       v*(c_s - 1) - 1
       c2c3         c_2*c_3
"""
import sys
import sympy as sp
from trees_b import build_trees


def system(s, p, extras):
    avars = {(i, j): sp.Symbol(f"a{i}{j}") for i in range(1, s + 1) for j in range(1, i + 1)}
    bvars = [sp.Symbol(f"b{i}") for i in range(1, s + 1)]
    A = sp.zeros(s, s)
    for (i, j), v in avars.items():
        A[i - 1, j - 1] = v
    trees, gam, by_order = build_trees(p)
    g, u = [], []
    for (o, ch) in trees:
        v = sp.ones(s, 1)
        for c in ch:
            v = v.multiply_elementwise(u[c])
        v = v.applyfunc(sp.expand)
        g.append(v)
        u.append((A * v).applyfunc(sp.expand))
    eqs = []
    for n in range(1, p + 1):
        for t in by_order[n]:
            eqs.append(sp.expand(gam[t] * sum(bvars[i] * g[t][i] for i in range(s)) - 1))
    variables = [avars[(i, j)] for i in range(1, s + 1) for j in range(1, i + 1)] + bvars
    c = [sum(A[i, j] for j in range(s)) for i in range(s)]
    t_, u_, v_ = sp.symbols("t u v")
    for e in extras:
        if e == "inv11":
            eqs.append(t_ * avars[(1, 1)] - 1); variables.append(t_) if t_ not in variables else None
        elif e == "invb1":
            eqs.append(u_ * bvars[0] - 1); variables.append(u_)
        elif e == "invb2":
            eqs.append(u_ * bvars[1] - 1); variables.append(u_)
        elif e == "invass":
            eqs.append(v_ * avars[(s, s)] - 1); variables.append(v_)
        elif e == "invcs1":
            eqs.append(sp.expand(v_ * (c[s - 1] - 1) - 1)); variables.append(v_)
        elif e == "c2c3":
            eqs.append(sp.expand(c[1] * c[2]))
        else:
            raise ValueError("unknown extra " + e)
    if len(set(variables)) != len(variables):
        raise ValueError("variable added twice")
    return eqs, variables


def fmt_poly(e, variables, prime):
    P = sp.Poly(e, *variables)
    terms = []
    for mon, coef in P.terms():
        coef = int(coef)
        cm = coef % prime
        if cm == 0:
            continue
        factors = []
        for var, ex in zip(variables, mon):
            if ex == 1:
                factors.append(str(var))
            elif ex > 1:
                factors.append(f"{var}^{ex}")
        if not factors:
            terms.append(str(cm))
        elif cm == 1:
            terms.append("*".join(factors))
        else:
            terms.append(str(cm) + "*" + "*".join(factors))
    if not terms:
        return None
    return "+".join(terms)


def main():
    s, p, prime, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    extras = sys.argv[5:]
    if not sp.isprime(prime) or prime >= 2 ** 31:
        raise ValueError("prime must be a prime below 2^31")
    eqs, variables = system(s, p, extras)
    polys = [fmt_poly(e, variables, prime) for e in eqs]
    polys = [q for q in polys if q is not None]
    text = ",".join(str(v) for v in variables) + "\n" + str(prime) + "\n" + ",\n".join(polys) + "\n"
    assert "(" not in text and ")" not in text, "parenthesis in msolve input"
    assert "**" not in text
    with open(out, "x") as f:   # never overwrite
        f.write(text)
    print(f"{out}: s={s} p={p} prime={prime} extras={extras}: {len(variables)} variables, {len(polys)} equations")


if __name__ == "__main__":
    main()
