"""Rewrite my msolve file in the variables c_i = sum_j a{i}_{j} (replacing a{i}_1), u_i kept.
This is an invertible linear change of variables, so the ideal's emptiness is unchanged."""
import re, sys
import sympy as sp
from compare_ms import read_ms
import gencheck as g
names, ch, P = read_ms(sys.argv[1])
sub, newnames = {}, []
for n in names:
    m = re.fullmatch(r'a(\d+)_1', n)
    if m:
        i = int(m.group(1))
        others = [sp.Symbol(x) for x in names if re.fullmatch(rf'a{i}_\d+', x) and x != n]
        sub[sp.Symbol(n)] = sp.Symbol(f'c{i}') - sum(others)
        newnames.append(f'c{i}')
newnames += [n for n in names if not re.fullmatch(r'a\d+_1', n)]
Q = [sp.expand(e.xreplace(sub)) for e in P]
g.write_ms(sys.argv[2], [sp.Symbol(n) for n in newnames], Q, int(ch))
