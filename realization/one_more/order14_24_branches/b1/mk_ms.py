"""mk_ms.py POLYS NAMES VARS CHAR [A] > file.ms : msolve input from gen_b1.py output (expanded, no
parentheses).  For CHAR > 0 every integer coefficient is reduced modulo CHAR first: msolve
misreads integer coefficients above 2^63 in its input (found 2026-12-09, see NOTES.md).
With the extra argument A, the variable A and the equation A - X - 3Y + 7c - 2b are appended."""
import sys
import sympy as S
polys = dict(l.split(' ', 1) for l in open(sys.argv[1]).read().splitlines())
names = sys.argv[2].split(','); vs = sys.argv[3]; ch = int(sys.argv[4])
V = S.symbols(vs.replace(',', ' '))
out = []
for n in names:
    P = S.Poly(S.sympify(polys[n].replace('^', '**')), *V)
    terms = []
    for m, a in P.terms():
        a = int(a) % ch if ch else int(a)
        if a == 0:
            continue
        mono = '*'.join('%s^%d' % (v, e) for v, e in zip(V, m) if e)
        terms.append(('%d*%s' % (a, mono)) if mono else str(a))
    s = '+'.join(terms).replace('+-', '-')
    assert '(' not in s
    out.append(s)
extraA = len(sys.argv) > 5 and sys.argv[5] == 'A'
print(vs + (',A' if extraA else '')); print(ch)
print(',\n'.join(out + (['A-X-3*Y+7*c-2*b+5*T'] if extraA and 'T' in vs else ['A-X-3*Y+7*c-2*b'] if extraA else [])))
