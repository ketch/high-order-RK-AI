"""Equivalent formulation of the chart 'r has degree exactly d, monic' of G(r; p, s) with the weight
coefficients eliminated by exact linear algebra (proof checker).

E_w := L_w(u, A) - sum_k r_k M[w, k] = 0, with M[w, k] = int_0^1 t^k (w.t) dt rational.  Choose d+1
words S with M[S, :] invertible; then r = M_S^{-1} L_S, and the system is equivalent to
   L_w - M_w M_S^{-1} L_S = 0   (w not in S),     (M_S^{-1} L_S)_d = 1   (monic chart).
No weight unknowns remain.  usage: python3 gen_elim.py p s d out.ms
"""
import sys

import sympy as sp

import gencheck as g

p, s, d, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
R = sp.symbols(f'r0:{d + 1}')
varlist, eqs, ws = g.build(p, s, list(R))
avars = [v for v in varlist if v not in R]
M = sp.Matrix([[-sp.diff(e, rk) for rk in R] for e in eqs])      # rational constants
L = sp.Matrix([sp.expand(e + sum(M[i, k] * R[k] for k in range(d + 1))) for i, e in enumerate(eqs)])
assert all(not (L[i].free_symbols & set(R)) for i in range(len(eqs)))
# greedy choice of S
S = []
for i in range(len(eqs)):
    if M[S + [i], :].rank() > len(S):
        S.append(i)
    if len(S) == d + 1:
        break
MSinv = M[S, :].inv()
rL = MSinv * L[S, :]
new = [sp.expand(rL[d] - 1)]
for i in range(len(eqs)):
    if i in S:
        continue
    new.append(sp.expand(L[i] - (M[i, :] * rL)[0]))
g.write_ms(out, avars, new)
print(out, 'words S =', [ws[i] for i in S], len(new), 'eqs', len(avars), 'vars')
