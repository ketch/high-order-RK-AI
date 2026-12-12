"""cmp_author_tables.py: compare own tables (tables/T_SCEN_80.txt from own_count.cpp) with the tables stored by the author in
constants_diag/res1/SCEN_S80_K2500.json (key T, T[g][h]); g, h >= 2 (the author's table starts at 2), g + h <= 80.
Also fits N(g,h) = A g^2 + B gh + C h^2 + D g + E h + F exactly on 10 <= g, h, g + h <= 40 (and <= 80), and prints N(8,8)."""
import json, sys
import numpy as np
from fractions import Fraction
for sc in ['none', 'stored', 'thm11', 'H1', 'capk', 'cap0', 'capkF', 'cap0F']:
    T = {}
    for l in open(f'tables/T_{sc}_80.txt'):
        g, h, n = map(int, l.split()); T[g, h] = n
    A = json.load(open(f'../../constants_diag/res1/{sc}_S80_K2500.json'))['T']
    diff = [(g, h, T[g, h], A[g][h]) for (g, h) in T if g >= 2 and h >= 2 and A[g][h] != T[g, h]]
    nA = sum(1 for (g, h) in T if g >= 2 and h >= 2)
    line = f'{sc:7s} pairs compared {nA}, differences {len(diff)} {diff[:5]}'
    for smax in (40, 80):
        P = [(g, h) for (g, h) in T if g >= 10 and h >= 10 and g + h <= smax]
        M = np.array([[g*g, g*h, h*h, g, h, 1] for g, h in P], float); y = np.array([T[p] for p in P], float)
        c = np.linalg.lstsq(M, y, rcond=None)[0]; cr = np.round(c).astype(int)
        res = max(abs(int(M[i] @ cr) - int(y[i])) for i in range(len(P)))
        line += f' | fit 10<=g,h, g+h<={smax} ({len(P)} pairs): A,B,C,D,E,F = {list(cr)}, max residual with rounded coefficients {res}'
    print(line, '| N(8,8) =', T[8, 8])
