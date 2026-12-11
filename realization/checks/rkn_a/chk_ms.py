"""Checker A: independent generation of the msolve inputs of NOTES.md Sections 3.8-3.9 (conditions of linear
problems y'' = M(t) y), and comparison with the author's inputs.

Conditions (from my tree code chk_trees.py, HNW Theorem 14.12 restricted to the 'linear' SN-trees):
   d . Phi(tau) = 1/gamma,  rho <= p;     b . Phi(tau) = 1/((rho+1) gamma),  rho <= p-1.
Structure options (comma-separated):  bhat0 : b_i = d_i (1 - c_i);   rho0 : sum_i d_i abar_ij = d_j (1-c_j)^2 / 2;
   cK=V : node c_K = integer V;   Rij : c_j := c_i.
Usage:
   python3 chk_ms.py gen p n prime out.ms [options]
   python3 chk_ms.py cmp prime file1.ms file2.ms     (same set of polynomials up to nonzero scalars mod prime?)
"""
import sys
import sympy as sp
from chk_trees import fat_trees, gamma_fat, is_lin
from chk_exact65 import phi_sym


def gen(p, n, prime, out, opts):
    A = [[sp.Integer(0)] * n for _ in range(n)]
    av = []
    for i in range(n):
        for j in range(i):
            A[i][j] = sp.Symbol(f'a{i+1}_{j+1}'); av.append(A[i][j])
    c = [sp.Symbol(f'c{i+1}') for i in range(n)]
    d = [sp.Symbol(f'd{i+1}') for i in range(n)]
    b = [sp.Symbol(f'b{i+1}') for i in range(n)]
    sub_c = {}
    bhat0 = rho0 = False
    for o in [x for x in opts.split(',') if x]:
        if o == 'bhat0':
            bhat0 = True
        elif o == 'rho0':
            rho0 = True
        elif o.startswith('R'):
            sub_c[int(o[2]) - 1] = ('node', int(o[1]) - 1)
        else:
            k, v = o.split('=')
            sub_c[int(k[1:]) - 1] = ('int', int(v))
    # resolve node substitutions
    cc = list(c)
    for k, (kind, v) in sub_c.items():
        cc[k] = sp.Integer(v) if kind == 'int' else c[v]
    for _ in range(3):
        cc = [x.subs({c[k]: cc[k] for k in sub_c}) for x in cc]
    bb = [d[i] * (1 - cc[i]) for i in range(n)] if bhat0 else list(b)
    polys = []
    for m in range(1, p + 1):
        for F in fat_trees(m):
            if not is_lin(F):
                continue
            v = phi_sym(F, A, cc)
            g = gamma_fat(F)
            polys.append(sp.expand(g * sum(d[i] * v[i] for i in range(n)) - 1))
            if m <= p - 1:
                polys.append(sp.expand((m + 1) * g * sum(bb[i] * v[i] for i in range(n)) - 1))
    if rho0:
        for j in range(n):
            polys.append(sp.expand(2 * sum(d[i] * A[i][j] for i in range(n)) - d[j] * (1 - cc[j]) ** 2))
    polys = [q for q in polys if q != 0]
    used = set().union(*[q.free_symbols for q in polys])
    vars_ = [x for x in av + c + d + b if x in used]
    lines = []
    for q in polys:
        P = sp.Poly(q, *vars_, modulus=prime)
        terms = []
        for mon, co in P.terms():
            co = int(co) % prime
            if co == 0:
                continue
            mm = '*'.join(f'{x}^{k}' if k > 1 else f'{x}' for x, k in zip(vars_, mon) if k > 0)
            terms.append(f'{co}*{mm}' if mm else f'{co}')
        if terms:
            lines.append('+'.join(terms))
    lines = list(dict.fromkeys(lines))
    s = ',\n'.join(lines)
    assert '(' not in s and ')' not in s
    with open(out, 'w') as f:
        f.write(','.join(str(x) for x in vars_) + '\n' + f'{prime}\n' + s + '\n')
    print(f'{out}: {len(vars_)} variables, {len(lines)} polynomials, characteristic {prime}')


def load(fn, prime):
    L = open(fn).read().split('\n')
    vars_ = sorted(sp.symbols(L[0].strip()), key=str)
    body = '\n'.join(L[2:]).replace('^', '**')
    polys = [x for x in body.replace('\n', '').split(',') if x.strip()]
    out = set()
    for q in polys:
        P = sp.Poly(sp.sympify(q), *vars_, modulus=prime)
        if P.is_zero:
            continue
        out.add(tuple(P.monic().terms()))
    return set(str(v) for v in vars_), out


if __name__ == '__main__':
    if sys.argv[1] == 'gen':
        gen(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6] if len(sys.argv) > 6 else '')
    else:
        prime = int(sys.argv[2])
        v1, s1 = load(sys.argv[3], prime)
        v2, s2 = load(sys.argv[4], prime)
        print('variables equal:', v1 == v2, sorted(v1 ^ v2))
        print(f'polynomials: {len(s1)} vs {len(s2)}; same sets up to scalars: {s1 == s2}; only in first {len(s1 - s2)}, only in second {len(s2 - s1)}')
