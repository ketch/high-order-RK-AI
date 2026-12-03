"""Compare my msolve inputs with the analyzer's (proof checker).

Mine use a{i}_{j} (all j >= 1) and u{i}; theirs use c{i}, a{i}_{j} (j >= 2) and b{i}.  Substitute
a{i}_1 = c{i} - sum_{j>=2} a{i}_{j} and u{i} = b{i} into mine, normalize every polynomial (divide by
the coefficient of its leading term in a fixed order), and compare the two sets of polynomials.
Weight-unknown names (al, q0, ...) are taken to be the same in both.
"""
import re
import sys

import sympy as sp


def read_ms(path):
    txt = open(path).read().strip().split('\n')
    names = txt[0].split(',')
    char = int(txt[1])
    body = ''.join(txt[2:])
    polys = [x for x in body.split(',') if x.strip()]
    syms = {n: sp.Symbol(n) for n in names}
    out = [sp.expand(sp.sympify(x.replace('^', '**'), locals=syms)) for x in polys]
    return names, char, out


def normalize(e, gens):
    P = sp.Poly(e, *gens)
    lc = P.coeffs()[0]
    return sp.expand(P.as_expr() / lc)


def main(mine, theirs):
    n1, ch1, P1 = read_ms(mine)
    n2, ch2, P2 = read_ms(theirs)
    sub = {}
    for n in n1:
        m = re.fullmatch(r'a(\d+)_1', n)
        if m:
            i = int(m.group(1))
            others = [sp.Symbol(x) for x in n2 if re.fullmatch(rf'a{i}_\d+', x)]
            sub[sp.Symbol(n)] = sp.Symbol(f'c{i}') - sum(others)
        m = re.fullmatch(r'u(\d+)', n)
        if m:
            sub[sp.Symbol(n)] = sp.Symbol(f'b{m.group(1)}')
    gens = [sp.Symbol(x) for x in n2]
    A = {sp.srepr(normalize(sp.expand(e.xreplace(sub)), gens)) for e in P1}
    B = {sp.srepr(normalize(e, gens)) for e in P2}
    print(f'{mine} vs {theirs}: mine {len(P1)} polys ({len(A)} distinct), theirs {len(P2)} '
          f'({len(B)} distinct); char {ch1}/{ch2}; identical sets: {A == B}; '
          f'only mine {len(A - B)}, only theirs {len(B - A)}')
    return A == B


if __name__ == '__main__':
    ok = True
    for pair in sys.argv[1:]:
        a, b = pair.split(':')
        ok &= main(a, b)
    print('ALL IDENTICAL' if ok else 'DIFFERENCES FOUND')
