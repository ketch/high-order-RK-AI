"""Independent generator for the weighted spine systems G(r; p, s) (proof checker, 2026-12-03).

Written from the definition in analysis/lower_bound/NOTES.md, Section 1, without using the analyzer's
generators:

    sum_{i=2..s} u_i (w c)_i = int_0^1 r(t) (w.t)(t) dt     for every word w in {A, C}, |w| <= p-2,

where A is strictly lower triangular with unknown entries a{i}_{j} (1 <= j < i <= s), c = A 1 (so
c_i = sum_j a{i}_{j}, NOT a separate unknown as in the analyzer's files), and u_2..u_s are the
weights (u_1 never occurs because c_1 = 0).  The exact image w.t applies the letters right to left
to the function t, with A -> (f -> int_0^t f) and C -> (f -> t f).

Variables are a{i}_{j} for all j >= 1 (no change of variables), u{i}, plus the weight's own
unknowns.  Each equation is multiplied by the lcm of its denominators; no parentheses are written.
"""
import itertools
import sys
from functools import reduce

import sympy as sp

t = sp.Symbol('t')


def words(maxlen):
    for L in range(maxlen + 1):
        for w in itertools.product('AC', repeat=L):
            yield ''.join(w)


def exact_image(w):
    f = sp.Poly(t, t, domain='QQ')
    for letter in reversed(w):
        if letter == 'A':
            f = f.integrate()          # antiderivative with zero constant term = int_0^t
        else:
            f = f * sp.Poly(t, t, domain='QQ')
    return f


def build(p, s, rcoef, extra=(), extra_vars=()):
    """rcoef: list of sympy expressions, r(t) = sum_k rcoef[k] t^k."""
    a = {(i, j): sp.Symbol(f'a{i}_{j}') for i in range(2, s + 1) for j in range(1, i)}
    u = {i: sp.Symbol(f'u{i}') for i in range(2, s + 1)}
    c = [sp.Integer(0)] + [sum(a[(i, j)] for j in range(1, i)) for i in range(2, s + 1)]
    wvars = sorted(set().union(*[sp.sympify(x).free_symbols for x in rcoef]) | set(extra_vars),
                   key=lambda v: v.name)
    varlist = [a[k] for k in sorted(a)] + [u[i] for i in range(2, s + 1)] + wvars
    eqs, ws = [], []
    for w in words(p - 2):
        v = list(c)
        for letter in reversed(w):
            if letter == 'A':
                v = [sum(a[(i, j)] * v[j - 1] for j in range(1, i)) if i >= 2 else sp.Integer(0)
                     for i in range(1, s + 1)]
            else:
                v = [c[i - 1] * v[i - 1] for i in range(1, s + 1)]
        lhs = sum(u[i] * v[i - 1] for i in range(2, s + 1))
        f = exact_image(w)
        rhs = 0
        for (m,), fm in f.terms():
            for k, rk in enumerate(rcoef):
                rhs += sp.Rational(fm) * sp.sympify(rk) / (k + m + 1)
        e = sp.expand(lhs - rhs)
        eqs.append(e)
        ws.append(w)
    for x in extra:
        eqs.append(sp.expand(sp.sympify(x)))
        ws.append('extra')
    return varlist, eqs, ws


def to_integer(e):
    num, den = sp.fraction(sp.together(e))
    return sp.expand(num)


def write_ms(path, varlist, eqs, char=0):
    lines = [','.join(v.name for v in varlist), str(char)]
    polys = []
    for e in eqs:
        pe = sp.Poly(to_integer(e), *varlist)
        cs = pe.coeffs()
        g = reduce(sp.igcd, [int(x) for x in cs])
        pe = sp.Poly(pe.as_expr() / g, *varlist)
        terms = []
        for mon, cf in pe.terms():
            cf = int(cf)
            fac = [f'{v.name}^{d}' if d > 1 else v.name for v, d in zip(varlist, mon) if d > 0]
            if fac:
                if cf == 1:
                    s_ = '*'.join(fac)
                elif cf == -1:
                    s_ = '-' + '*'.join(fac)
                else:
                    s_ = f'{cf}*' + '*'.join(fac)
            else:
                s_ = str(cf)
            terms.append(s_)
        txt = '+'.join(terms).replace('+-', '-')
        assert '(' not in txt and ')' not in txt and '/' not in txt
        polys.append(txt)
    with open(path, 'w') as fh:
        fh.write('\n'.join(lines) + '\n' + ',\n'.join(polys) + '\n')


# --------------------------------------------------------------------------------------------
# The systems re-checked.  Saturations T*(...) - 1 use a fresh variable T.
q0, q1, q2, al, T = sp.symbols('q0 q1 q2 al T')


def systems():
    S = {}
    # G(alpha - t; 5,5), alpha free
    S['ga_5_5'] = (5, 5, [al, -1], [], [])
    # G((alpha - t)(1-t); 5,5)
    S['ga1_5_5'] = (5, 5, sp.Poly(sp.expand((al - t) * (1 - t)), t).all_coeffs()[::-1], [], [])
    # G((alpha - t)(1-t)^2; 5,5)
    S['ga2_5_5'] = (5, 5, sp.Poly(sp.expand((al - t) * (1 - t) ** 2), t).all_coeffs()[::-1], [], [])
    # G((alpha - t)(1-t)^3; 5,5)
    S['ga3_5_5'] = (5, 5, sp.Poly(sp.expand((al - t) * (1 - t) ** 3), t).all_coeffs()[::-1], [], [])
    # W_1 charts on (5,5): r = 1 and r = q0 + t
    S['gw1_5_5_c0'] = (5, 5, [1], [], [])
    S['gw1_5_5_c1'] = (5, 5, [q0, 1], [], [])
    # G(alpha - t; 6,6), G((alpha-t)(1-t); 6,6)
    S['ga_6_6'] = (6, 6, [al, -1], [], [])
    S['ga1_6_6'] = (6, 6, sp.Poly(sp.expand((al - t) * (1 - t)), t).all_coeffs()[::-1], [], [])
    # W_3 charts on (6,6)
    S['gw3_6_6_c0'] = (6, 6, [1], [], [])
    S['gw3_6_6_c1'] = (6, 6, [q0, 1], [], [])
    S['gw3_6_6_c2'] = (6, 6, [q0, q1, 1], [], [])
    S['gw3_6_6_c3'] = (6, 6, [q0, q1, q2, 1], [], [])
    # Sp_j(6,6) for j = 1, 2, 3 (contained in the charts, but cheap)
    for j in (1, 2, 3):
        S[f'sp{j}_6_6'] = (6, 6, sp.Poly(sp.expand((1 - t) ** j), t).all_coeffs()[::-1], [], [])
    # positive controls: Sp_0(5,6), Sp_0(6,7) (real methods of order 5 with 6 stages and order 6
    # with 7 stages exist), and G(r;5,4) with r monic quartic (analyzer: not empty)
    S['ctl_sp0_5_6'] = (5, 6, [1], [], [])
    S['ctl_sp0_6_7'] = (6, 7, [1], [], [])
    q3 = sp.Symbol('q3')
    S['ctl_gw4_5_4_c4'] = (5, 4, [q0, q1, q2, q3, 1], [], [])
    # G(alpha - t; 6,7): should be NONempty (Sp_0(7,8) is empty but this system is larger)
    return S


if __name__ == '__main__':
    outdir = sys.argv[1]
    names = sys.argv[2:]
    S = systems()
    for name in names or S:
        p, s, rc, extra, ev = S[name]
        varlist, eqs, ws = build(p, s, rc, extra, ev)
        write_ms(f'{outdir}/{name}.ms', varlist, eqs)
        print(name, len(eqs), 'eqs', len(varlist), 'vars', flush=True)
