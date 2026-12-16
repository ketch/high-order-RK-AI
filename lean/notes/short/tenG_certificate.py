#!/usr/bin/env python3
"""Certificate for `tenG_cert` in lean/RKShort/Algebra/TenGeneric.lean (thm:ten, Step 5).

It replaces the Galois argument of short_proofs.tex, lines 1040-1050.

Vieta's relations for pi4 = t^4 - 2t^3 + (4/3)t^2 - (1/3)t + 1/42 in the unknowns alpha, beta, xi, xi'
generate an ideal I of Q[alpha, beta, xi, xi'] whose quotient has dimension 24 (the orderings of the
roots of pi4). Its lex Groebner basis (alpha > beta > xi > xi') is G1..G4. The polynomial
f = (beta - alpha) N - 2E (N, E as in tenN_eq, tenE_eq) is invertible modulo I; with g its inverse and
q1..q4 the quotients of f g - 1 by G,

    1 = g f - (q1 G1 + q2 G2 + q3 G3 + q4 G4),

an identity in Q[alpha, beta, xi, xi'] that Lean checks with `linear_combination`.

This file both computes and checks the certificate: it recomputes G (sympy's lex Groebner basis of
Vieta's relations, compared with the stored G1..G4 and their cofactors), g (by solving the linear system
for the inverse of f in the 24-dimensional quotient algebra) and q1..q4 (by reduction of f g - 1 modulo
G), then checks the identity exactly. The only stored inputs are the closed forms of N and E, which are
proved in Lean (tenN_eq, tenE_eq in TenExceptional.lean).

Usage: python3 tenG_certificate.py          (checks the identity, prints a summary)
       python3 tenG_certificate.py --lean   (also prints the Lean proof body of tenG_cert)
Needs only sympy. Exact rational arithmetic throughout.
"""
import re
import sys

import sympy as sp

x, xp, a, b = sp.symbols('xi xip alpha beta')
VARS = (a, b, x, xp)
R = sp.Rational

N = (42*x**2*xp**2 - 42*x**2*xp + 12*x**2 - 42*x*xp**2 + 48*x*xp - 15*x + 12*xp**2 - 15*xp + 5) / R(1260)
E = (70*x**2*xp**2 - 80*x**2*xp + 25*x**2 - 60*x*xp**2 + 75*x*xp - 25*x + 15*xp**2 - 20*xp + 7) / R(12600)

# Vieta's relations e_i - c_i (the hypotheses v1..v4 of tenG_cert)
v = [a + b + x + xp - 2,
     a*b + a*x + a*xp + b*x + b*xp + x*xp - R(4, 3),
     a*b*x + a*b*xp + a*x*xp + b*x*xp - R(1, 3),
     a*b*x*xp - R(1, 42)]

# The triangular basis G1..G4 (divided differences of pi4) and its cofactors in terms of v1..v4
G = [a + b + x + xp - 2,
     b**2 + b*x + b*xp - 2*b + x**2 + x*xp - 2*x + xp**2 - 2*xp + R(4, 3),
     x**3 + x**2*xp - 2*x**2 + x*xp**2 - 2*x*xp + R(4, 3)*x + xp**3 - 2*xp**2 + R(4, 3)*xp - R(1, 3),
     xp**4 - 2*xp**3 + R(4, 3)*xp**2 - R(1, 3)*xp + R(1, 42)]
G_COF = [[1, 0, 0, 0],
         [b + x + xp, -1, 0, 0],
         [x**2 + x*xp + xp**2, -(x + xp), 1, 0],
         [xp**3, -xp**2, xp, -1]]


def check_basis():
    for Gi, c in zip(G, G_COF):
        assert sp.expand(Gi - sum(ci * vi for ci, vi in zip(c, v))) == 0
    GB = sp.groebner(v, *VARS, order='lex')
    assert [sp.expand(p) for p in GB.exprs] == [sp.expand(p) for p in G], \
        "G is not the lex Groebner basis (in this order)"
    return GB


def certificate():
    GB = check_basis()
    f = sp.expand((b - a) * N - 2 * E)
    r = GB.reduce(f)[1]
    exps = [(0, i, j, k) for i in range(2) for j in range(3) for k in range(4)]
    mons = [b**i * x**j * xp**k for (_, i, j, k) in exps]

    def coords(p):
        d = dict(sp.Poly(p, *VARS).terms())
        assert all(m in exps for m in d), d
        return [d.get(m, 0) for m in exps]

    Mt = sp.Matrix([coords(GB.reduce(sp.expand(r * m))[1]) for m in mons]).T
    c = Mt.LUsolve(sp.Matrix(coords(sp.Integer(1))))
    g = sp.expand(sum(ci * m for ci, m in zip(c, mons)))
    # quotients with respect to G1..G4 (check_basis: GB.exprs is G, in this order)
    q, rem = GB.reduce(sp.expand(f * g - 1))
    assert rem == 0
    # the identity itself
    assert sp.expand(g * f - sum(qi * Gi for qi, Gi in zip(q, G)) - 1) == 0
    return f, g, q, Mt.det()


def lean(p):
    """Lean 4 syntax for a polynomial with rational coefficients in α, β, ξ, ξ'."""
    out = []
    for mon, cf in sp.Poly(sp.expand(p), *VARS).terms():
        num, den = sp.fraction(sp.Rational(cf))
        m = ' * '.join((f'{s} ^ {e}' if e > 1 else s)
                       for s, e in zip(['α', 'β', 'ξ', "ξ'"], mon) if e > 0)
        cs = f'{abs(num)}' + (f' / {den}' if den != 1 else '')
        t = f'({cs})' + (f' * {m}' if m else '')
        out.append(('- ' if num < 0 else '+ ') + t)
    s = ' '.join(out)
    return s[2:] if s.startswith('+ ') else '-' + s[1:]


def wrap(text, first, rest, width=100):
    """Break `text` before ' + ' / ' - ' into lines of at most `width` characters where possible."""
    chunks = re.split(r' (?=[+-] )', text)
    lines, cur = [], first + chunks[0]
    for c in chunks[1:]:
        if len(cur) + 1 + len(c) > width:
            lines.append(cur)
            cur = rest + c
        else:
            cur += ' ' + c
    lines.append(cur)
    return '\n'.join(lines)


if __name__ == '__main__':
    f, g, q, det = certificate()
    print('identity 1 = g f - sum q_i G_i checked (exact).')
    print('terms: g', len(sp.Add.make_args(g)), ' q', [len(sp.Add.make_args(sp.expand(qi))) for qi in q])
    print('norm of f (product over the 24 orderings):', det)
    if '--lean' in sys.argv:
        print('\n-- proof body of tenG_cert, after the haves G1..G4:')
        text = ('linear_combination (' + lean(g) + ') * hba'
                + ''.join(f' - ({lean(qi)}) * G{i + 1}' for i, qi in enumerate(q)))
        print('  have h1 : (1 : K) = 0 := by')
        print(wrap(text, '    ', '      '))
