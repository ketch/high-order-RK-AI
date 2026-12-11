"""Write the c-free caterpillar system (see cfree.jl) as an msolve input file over GF(P).

Unknowns: c_i, b_i for the stages on levels 1..L (widths n_1..n_L), and a_i_j for level(j) < level(i).
Equations: den(w) * (b w c) - num(w) = 0 for every word w in A, C with |w| <= p-2, where
tau(w) = num/den = int_0^1 Q_{wC}. (With b_1 = 1 - sum b_i and a_i1 = c_i - sum_j a_ij this is exactly linear order p
for an explicit method with stage 1 at level 0.) Polynomials are written fully expanded (no parentheses), with
coefficients reduced modulo P (msolve caveats in the project CLAUDE.md).

Options: --fix name=value,... substitutes rationals for unknowns (reduced mod P).
Usage: python3 gen_ms.py p widths P out.ms [--fix ...]
"""
import sys
from fractions import Fraction
from itertools import product


def main():
    p = int(sys.argv[1]); widths = [int(x) for x in sys.argv[2].split(',')]; P = int(sys.argv[3]); out = sys.argv[4]
    fix = {}
    if '--fix' in sys.argv:
        for kv in sys.argv[sys.argv.index('--fix') + 1].split(','):
            k, v = kv.split('='); fix[k] = Fraction(v)
    lev = [L + 1 for L, n in enumerate(widths) for _ in range(n)]; s = len(lev)
    names = [f'c{i+1}' for i in range(s)] + [f'b{i+1}' for i in range(s)]
    apos = [(i, j) for i in range(s) for j in range(s) if lev[j] < lev[i]]
    names += [f'a{i+1}_{j+1}' for i, j in apos]
    idx = {n: k for k, n in enumerate(names)}
    free = [n for n in names if n not in fix]
    fidx = {n: k for k, n in enumerate(free)}

    def var(name):  # polynomial for an unknown (dict: monomial tuple of free-var indices -> coeff mod P)
        if name in fix:
            v = fix[name]; return {(): v.numerator * pow(v.denominator, -1, P) % P} if v != 0 else {}
        return {(fidx[name],): 1}

    def mul(f, g):
        h = {}
        for m1, a in f.items():
            for m2, b in g.items():
                m = tuple(sorted(m1 + m2)); h[m] = (h.get(m, 0) + a * b) % P
        return {m: v for m, v in h.items() if v}

    def add(f, g):
        h = dict(f)
        for m, v in g.items():
            h[m] = (h.get(m, 0) + v) % P
        return {m: v for m, v in h.items() if v}

    cvar = [var(f'c{i+1}') for i in range(s)]; bvar = [var(f'b{i+1}') for i in range(s)]
    avar = {(i, j): var(f'a{i+1}_{j+1}') for i, j in apos}
    # words built by prepending letters; column vectors of polynomials; Q polys as Fraction lists
    words = [((), cvar, [Fraction(0), Fraction(1)])]
    frontier = list(words)
    for l in range(1, p - 1):
        new = []
        for w, col, q in frontier:
            # C * col
            new.append((('C',) + w, [mul(cvar[i], col[i]) for i in range(s)], [Fraction(0)] + q))
            # A * col
            acol = []
            for i in range(s):
                f = {}
                for j in range(s):
                    if (i, j) in avar and col[j]:
                        f = add(f, mul(avar[(i, j)], col[j]))
                acol.append(f)
            new.append((('A',) + w, acol, [Fraction(0)] + [q[k] / (k + 1) for k in range(len(q))]))
        words += new; frontier = new
    eqs = []
    for w, col, q in words:
        tau = sum(q[k] / (k + 1) for k in range(len(q)))
        f = {}
        for i in range(s):
            if col[i]:
                f = add(f, mul(bvar[i], col[i]))
        f = {m: v * tau.denominator % P for m, v in f.items()}
        f = add(f, {(): (-tau.numerator) % P})
        f = {m: v for m, v in f.items() if v}
        if not f:
            continue
        eqs.append(f)

    def fmt(f):
        terms = []
        for m, v in sorted(f.items(), key=lambda t: (-len(t[0]), t[0])):
            mon = '*'.join(free[k] if e == 1 else f'{free[k]}^{e}'
                           for k, e in sorted({k: m.count(k) for k in m}.items()))
            terms.append(f'{v}*{mon}' if mon else f'{v}')
        return '+'.join(terms)

    with open(out, 'w') as fh:
        fh.write(','.join(free) + '\n' + str(P) + '\n')
        fh.write(',\n'.join(fmt(f) for f in eqs) + '\n')
    txt = open(out).read(); assert '(' not in txt and ')' not in txt
    print(f'{out}: {len(free)} unknowns, {len(eqs)} equations, max degree {max(max(len(m) for m in f) for f in eqs)}')


main()
