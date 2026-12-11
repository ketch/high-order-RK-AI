"""Compare two msolve input files over the same prime: same variables (as a set) and the same set of polynomials up
to nonzero scalar factors?  Usage: python3 cmp7.py file1.ms file2.ms"""
import sys
import sympy as sp


def read(fn):
    lines = open(fn).read().split('\n')
    vars_ = lines[0].split(',')
    prime = int(lines[1])
    body = ''.join(lines[2:])
    assert '(' not in body and ')' not in body
    syms = sp.symbols(vars_)
    loc = {v: s for v, s in zip(vars_, syms)}
    polys = set()
    for t in body.split(','):
        t = t.strip()
        if not t:
            continue
        P = sp.Poly(sp.parse_expr(t.replace('^', '**'), local_dict=loc), *sorted(syms, key=str), modulus=prime)
        if P.is_zero:
            continue
        P = P.monic()
        polys.add(tuple(sorted(P.terms())))
    return set(vars_), prime, polys


v1, p1, s1 = read(sys.argv[1])
v2, p2, s2 = read(sys.argv[2])
same = v1 == v2 and p1 == p2 and s1 == s2
print(f'{sys.argv[1].split("/")[-1]} vs {sys.argv[2].split("/")[-1]}: vars {len(v1)}/{len(v2)} equal={v1 == v2}, '
      f'polys {len(s1)}/{len(s2)}, only1={len(s1 - s2)}, only2={len(s2 - s1)} -> {"SAME" if same else "DIFFERENT"}')
