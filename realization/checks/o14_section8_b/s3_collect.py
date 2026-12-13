"""Collect the candidate shape factors from my shapes_*.pkl files (plus the integers -5..2)."""
import pickle, sys
import sympy as S
b = S.Symbol('b')
files = {1: ['shapes1', 'tworoot1', 'alphaI', 'betaI', 'alphaII', 'quartic'],
         2: ['shapes2', 'tworoot2', 'tworoot2s'] + sys.argv[1:]}
lines = []
for m, names in files.items():
    seen = []
    for nm in names:
        d = pickle.load(open('shapes_%s.pkl' % nm, 'rb'))
        for key, fl in d.items():
            for q, e in fl:
                q = S.expand(S.sympify(q))
                if S.Poly(q, b).LC() < 0:
                    q = -q
                if q not in seen:
                    seen.append(q)
    for i in range(-5, 3):
        if b - i not in seen:
            seen.append(b - i)
    for q in seen:
        lines.append('%d\t%s' % (m, q))
    print('m', m, len(seen), 'factors, degrees', sorted(S.degree(q, b) for q in seen))
open('cands.txt', 'w').write('\n'.join(lines) + '\n')
