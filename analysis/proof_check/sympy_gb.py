"""Second exact check (proof checker): reduced Groebner basis over QQ with sympy (pure rational
arithmetic, independent of msolve).  usage: python3 sympy_gb.py file.ms"""
import sys, time
import sympy as sp
from compare_ms import read_ms
names, ch, P = read_ms(sys.argv[1])
assert ch == 0
gens = [sp.Symbol(n) for n in names]
t0 = time.time()
G = sp.groebner(P, *gens, order='grevlex', domain='QQ', method=sys.argv[2] if len(sys.argv) > 2 else 'buchberger')
print(sys.argv[1], 'sympy GB over QQ:', 'UNIT IDEAL [1]' if list(G.exprs) == [1] else f'{len(G.exprs)} elements', f'{time.time()-t0:.1f}s', flush=True)
