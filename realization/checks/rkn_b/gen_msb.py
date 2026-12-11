"""Write RKN order conditions as an msolve input file (checker B's own generator; uses rknb trees).
Usage: python3 gen_msb.py p n cond prime out.ms [options]
  cond = lin  (conditions of y'' = M(t) y: caterpillar trees = words in A, C)  or  full (all trees)
  prime = 0: characteristic 0 (integer coefficients kept)
  options: rowsum (abar 1 = c^2/2), bhat0 (bbar = b(1-c)), eta        generalized tableau: words applied to a free column eta (lin only)
           bhatnz=i   add z*(b_i - d_i (1 - c_i)) - 1  (b_i != d_i (1-c_i))
           fix:var=val  fix a variable to an integer value (e.g. fix:c1=0)
All polynomials are expanded with sympy; integer coefficients reduced modulo the prime; no parentheses written.
"""
import sys
import sympy as sp
from fractions import Fraction as Fr
import rknb

p, n, cond, prime, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5]
opts = sys.argv[6:]
use_eta = 'eta' in opts
A = [[sp.Symbol(f"a{i+1}{j+1}") if j < i else 0 for j in range(n)] for i in range(n)]
c = [sp.Symbol(f"c{i+1}") for i in range(n)]
d = [sp.Symbol(f"d{i+1}") for i in range(n)]
b = [sp.Symbol(f"b{i+1}") for i in range(n)]
eta = [sp.Symbol(f"e{i+1}") for i in range(n)] if use_eta else [1] * n
varlist = [A[i][j] for i in range(n) for j in range(i)] + c + d + b + (eta if use_eta else [])
extra = []
for o in opts:
    if o.startswith('bhatnz='):
        i = int(o.split('=')[1]) - 1
        z = sp.Symbol('z')
        varlist.append(z)
        extra.append(z * (b[i] - d[i] * (1 - c[i])) - 1)
    elif o.startswith('fix:'):
        nm, val = o[4:].split('=')
        sym = sp.Symbol(nm)
        q = Fr(val)
        extra.append(q.denominator * sym - q.numerator)
    elif o == 'rowsum':
        extra += [2 * sum(A[i][j] for j in range(i)) - c[i] ** 2 for i in range(n)]
    elif o == 'bhat0':
        extra += [b[i] - d[i] * (1 - c[i]) for i in range(n)]
    elif o == 'eta':
        pass
    else:
        raise SystemExit('unknown option ' + o)

memo = {}
def Phi(u):
    if u in memo:
        return memo[u]
    k, ch = u
    if use_eta:
        assert len(ch) <= 1
    v = [c[i] ** k * (eta[i] if not ch else 1) for i in range(n)]
    for w in ch:
        pw = Phi(w)
        v = [v[i] * sum(A[i][j] * pw[j] for j in range(i)) for i in range(n)]
    memo[u] = v
    return v

polys = []
for r in range(1, p + 1):
    for u in rknb.trees_of_order(r):
        if cond == 'lin' and not rknb.is_caterpillar(u):
            continue
        assert cond in ('lin', 'full')
        g = rknb.gam_d(u)
        polys.append(g.denominator * sum(d[i] * Phi(u)[i] for i in range(n)) - g.numerator)
        if r <= p - 1:
            g = rknb.gam_b(u)
            polys.append(g.denominator * sum(b[i] * Phi(u)[i] for i in range(n)) - g.numerator)
polys += extra

def fmt(e):
    P = sp.Poly(sp.expand(e), *varlist)
    terms = []
    for mon, coef in P.terms():
        coef = int(coef) % prime if prime > 0 else int(coef)
        if coef == 0:
            continue
        fac = [str(coef)] if coef != 1 or all(m == 0 for m in mon) else []
        if coef < 0:
            fac = ([str(coef)] if coef != -1 or all(m == 0 for m in mon) else ['-1'])
        for v, m in zip(varlist, mon):
            if m == 1:
                fac.append(str(v))
            elif m > 1:
                fac.append(f"{v}^{m}")
        terms.append("*".join(fac))
    return "+".join(terms).replace("+-", "-") if terms else "0"

lines = [fmt(e) for e in polys]
lines = [l for l in lines if l != "0"]
txt = ",\n".join(lines)
assert '(' not in txt and ')' not in txt
with open(out, 'w') as f:
    f.write(",".join(str(v) for v in varlist) + "\n" + str(prime) + "\n" + txt + "\n")
print(f"{out}: {len(varlist)} variables, {len(lines)} polynomials, max degree "
      f"{max(sp.Poly(sp.expand(e), *varlist).total_degree() for e in polys)}")
