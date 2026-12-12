"""Tower Q[u, v]/(u^2 - 2, v^2 - 2) (not a field: v = u or v = -u). Entries: the 4-stage order-4 family over Q(u)
(c2 = u/4, c3 = 1/2 + u/7), with b replaced by b + (v - u) w, w orthogonal to 1 and c. At the points v = u the
method has order 4; at v = -u the first failure is at order 3 (brute force below). In the tower ring the order-3
residual is a nonzero zero divisor, so the tool must not report a failure 'at every point'; by its README it stops
with exit status 2 (towers are not split). Writes ../adv/tower_zerodiv_residual.txt and runs the tool."""
import os, subprocess, sys, math, random
from fractions import Fraction as F
from bf import QQ, PolyMod, Evaluator
import cases as C

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, '..', '..', 'tools', 'spancheck', 'spancheck.py')
K = PolyMod(QQ, [F(-2), F(0), F(1)], point=math.sqrt(2))
u = K.gen()
A, b = C.rk4fam(K, K.mul(K.from_rat(F(1, 4)), u), K.add(K.from_rat(F(1, 2)), K.mul(K.from_rat(F(1, 7)), u)))
E = Evaluator(K, A, b)
from bf import trees_of_order
rows = [E.U(t) for n in (1, 2) for t in trees_of_order(n)]
w = C.nullspace(K, rows, 4)[0]


def kstr(e):
    return ' + '.join('(%s)%s' % (C.fmt(c), '*u^%d' % i if i else '') for i, c in enumerate(e) if c) or '0'


lines = ['# tower with a zero-divisor residual (check B adversarial test); see code/tower_zerodiv.py',
         'var u u^2 - 2', 'var v v^2 - 2']
for i in range(4):
    for j in range(4):
        if not K.is_zero(A[i][j]):
            lines.append('a %d %d %s' % (i + 1, j + 1, kstr(A[i][j])))
for i in range(4):
    # b_i + (v - u) w_i
    lines.append('b %d %s + (v - u)*(%s)' % (i + 1, kstr(b[i]), kstr(w[i])))
text = '\n'.join(lines) + '\n'
path = os.path.join(HERE, '..', 'adv', 'tower_zerodiv_residual.txt')
if os.path.exists(path):
    assert open(path).read() == text
else:
    open(path, 'x').write(text)
for sign, name in ((1, 'v = u'), (-1, 'v = -u')):
    bb = [K.add(b[i], K.mul(K.sub(K.mul(K.from_rat(sign), u), u), w[i])) for i in range(4)]
    q, fails, n = Evaluator(K, A, bb).first_failure(6)
    print('brute force at %s: first failing order %s (%d trees of that order fail)' % (name, q, len(fails)))
p = subprocess.run([sys.executable, TOOL, path, '6'], capture_output=True, text=True)
print('tool exit status %d' % p.returncode)
print(p.stdout + p.stderr)
