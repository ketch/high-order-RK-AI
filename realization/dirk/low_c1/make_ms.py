"""Write the DIRK order conditions (all rooted trees through order p, s stages) as an msolve input file.

usage: python3 make_ms.py p s out.ms [extra ...]
  extra: 'inv11'  add a variable t with t*a11 - 1 = 0 (a_11 != 0)
         'a<i><j>=0', 'b<i>=0': substitute zero
         'P=<int>': field characteristic written on line 2 (default 65521, as in all stored ms/*.ms files;
                    P=0 makes msolve -g 2 work modulo one random prime of its own choice, so it is refused)
         'invb1'    add u*b1-1    (b_1 != 0; new variable u)            [s = 4 files only]
         'inva44'   add v*a44-1   (a_44 != 0; new variable v)            [s = 4 files only]
         'invc4m1'  add v*a41+v*a42+v*a43+v*a44-v-1 (c_4 != 1; variable v) [s = 4 files only]
         'c2c3zero' add c_2 c_3 = 0, expanded
  The four extra equations are written as literal strings, exactly as they were first appended by hand to the
  stored files ms/p5s4_inv11_*.ms (2026-12-11); with them this script reproduces every stored .ms file byte for
  byte (added 2026-12-12 after check A, correction A-4).
Polynomials gamma(t) * b.Phi(t) - 1, fully expanded (msolve misreads parentheses; asserted absent).
Coefficients are asserted to be smaller than P and than 2^31 in absolute value (msolve 0.11 coefficient bug).
"""
import sys
import sympy as sp
from dirk_eval import tree_table

p, s, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
extra = sys.argv[4:]
P = 65521
for e in extra:
    if e.startswith('P='):
        P = int(e[2:])
if P == 0:
    sys.exit('P=0 refused: msolve -g 2 in characteristic 0 works modulo a single random prime')
KNOWN = {'inv11', 'invb1', 'inva44', 'invc4m1', 'c2c3zero'}
for e in extra:
    if not (e in KNOWN or e.startswith('P=') or e.endswith('=0')):
        sys.exit('unknown option ' + e)
if any(e in extra for e in ('invb1', 'inva44', 'invc4m1')):
    assert s == 4, 'invb1, inva44, invc4m1 are written for s = 4'
A = [[sp.Symbol('a%d%d' % (i + 1, j + 1)) if j <= i else 0 for j in range(s)] for i in range(s)]
b = [sp.Symbol('b%d' % (i + 1)) for i in range(s)]
subs = {}
for e in extra:
    if e.endswith('=0'):
        subs[sp.Symbol(e[:-2])] = 0
A = [[sp.sympify(x).subs(subs) for x in row] for row in A]
b = [x.subs(subs) for x in b]
order, gamma, left, right, kids = tree_table(p)
Phi = []
for k in range(len(order)):
    if k == 0:
        Phi.append([sp.Integer(1)] * s)
    else:
        L, R = Phi[left[k]], Phi[right[k]]
        g = [sp.expand(sum(A[i][j] * R[j] for j in range(i + 1))) for i in range(s)]
        Phi.append([sp.expand(L[i] * g[i]) for i in range(s)])
polys = [sp.expand(int(gamma[k]) * sum(b[i] * Phi[k][i] for i in range(s)) - 1) for k in range(len(order))]
vars_ = [A[i][j] for i in range(s) for j in range(i + 1) if A[i][j] != 0 and A[i][j].is_Symbol] + [x for x in b if x.is_Symbol]
if 'inv11' in extra:
    t = sp.Symbol('t'); vars_.append(t); polys.append(sp.expand(t * A[0][0] - 1))
polys = [q for q in polys if q != 0]
for q in polys:
    for co in sp.Poly(q, *vars_).coeffs():
        assert abs(int(co)) < min(P, 2 ** 31), (co, P)
texts = [str(q).replace('**', '^') for q in polys]
if 'c2c3zero' in extra:
    c2 = sum(A[1][j] for j in range(2)); c3 = sum(A[2][j] for j in range(3))
    texts.append(str(sp.expand(c2 * c3)).replace('**', '^'))
if 'invb1' in extra:
    vars_.append(sp.Symbol('u')); texts.append('u*b1-1')
if 'inva44' in extra:
    vars_.append(sp.Symbol('v')); texts.append('v*a44-1')
if 'invc4m1' in extra:
    vars_.append(sp.Symbol('v')); texts.append('v*a41+v*a42+v*a43+v*a44-v-1')
assert len(set(vars_)) == len(vars_), 'duplicate variable (use at most one of inva44, invc4m1)'
lines = [','.join(str(v) for v in vars_), str(P)]
body = ',\n'.join(texts)
assert '(' not in body and ')' not in body
with open(out, 'w') as f:
    f.write('\n'.join(lines) + '\n' + body + '\n')
print(len(vars_), 'variables,', len(texts), 'polynomials, characteristic', P, '; max degree of the order conditions', max(sp.Poly(q, *vars_).total_degree() for q in polys))
