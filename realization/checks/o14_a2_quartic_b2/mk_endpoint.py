"""Singular scripts for the endpoint fibres: the eleven generators with w = 0 or w = 1 substituted,
over Q: standard basis and an explicit cofactor certificate 1 = sum c_i F_i, verified by expansion.
Also msolve inputs for the deletion control (tenth form removed) at a prime."""
import sympy as sp
from forms import *
names = ['q2', 'q3', 'q4', 'r2', 'r3', 'r4', 'G', 'H', 'u']
fs = system()
for wv in [0, 1]:
    gens = [primitive_integer(sp.expand(F.subs(w, wv)), [g for g in GENS if g != w]) for F in fs] + [u * q[3] * r[3] - 1]
    s = [str(sp.expand(F)).replace('**', '^') for F in gens]
    assert all('(' not in x for x in s)
    L = [f'ring R = 0,({",".join(names)}),dp;', 'option(redSB);', 'ideal I = ' + ',\n'.join(s) + ';',
         'int t0 = timer;', 'ideal S = std(I); print("std:"); print(S);',
         'matrix L = lift(I, ideal(1));', 'poly chk = 0; int i; for (i=1;i<=size(I);i++) { chk = chk + I[i]*L[i,1]; }',
         'print("[X] certificate sum c_i F_i - 1 == 0:"); print(chk - 1 == 0);',
         'for (i=1;i<=size(I);i++) { print(sprintf("cofactor %s: degree %s, terms %s", i, deg(L[i,1]), size(L[i,1]))); }',
         f'write(":w endpoint_w{wv}_cofactors.txt", L);', 'print(sprintf("time s %s", timer - t0)); quit;']
    open(f'endpoint_w{wv}.sing', 'w').write('\n'.join(L) + '\n')
# deletion controls for msolve at 65521 (full w): delete tenth; delete ninth
gens = [l.strip() for l in open('gens11.txt') if l.strip()]
for tag, keep in [('no10', [i for i in range(11) if i != 9]), ('no9', [i for i in range(11) if i != 8])]:
    open(f'ms_{tag}_65521.ms', 'w').write('q2,q3,q4,r2,r3,r4,w,G,H,u\n65521\n' + ',\n'.join(gens[i] for i in keep) + '\n')
print('ok')
