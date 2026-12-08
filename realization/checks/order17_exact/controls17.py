"""Negative controls. usage: controls17.py A17.pkl
(1) Krawczyk's test with a shifted center or a changed equation must fail. (2) One hidden equation is changed by 1e-30 and solved again; the tableau is built and all
trees are tested by spans: which orders and which splittings of the root fail. (3) The same for the mixings, the visible equations and single coefficients.
The splitting i|j: products of a forest with i and a forest with j vertices at the root; T: one subtree."""
import sys, pickle
import numpy as np
from fractions import Fraction as F
import a17, b17, spans17 as sp
from a17 import *
de, v, P0 = pickle.load(open(sys.argv[1], 'rb')); assert P0 == P; v = [Ball(x[0]) for x in v]; V, H = v[:66], v[66:]; e40, e30 = R('1e-40'), R('1e-30'); i0 = VN.index('z1')
put = lambda w: list(w[:i0])+[V[i0]]+list(w[i0:]); W = V[:i0]+V[i0+1:]; vis = lambda w: visible(put(w), de); G = visdata(V, de)
def attempt(name, f):
    try: f(); print(name, ': PASSED, so the control failed'); sys.exit(1)
    except ArithmeticError as e: print(name, ': rejected')
add = lambda f, i, e: (lambda w: (lambda q: q[:i]+[q[i]+e]+q[i+1:])(f(w)))
attempt('visible, center of c shifted by 1e-40, box 1e-60', lambda: krawczyk(vis, [x+(e40 if n == 'c' else 0) for n, x in zip([n for n in VN if n != 'z1'], W)], '1e-60'))
for i in (0, 12, 64): attempt('visible, 1e-40 added to equation %d, box 1e-60' % (i+1), lambda: krawczyk(add(vis, i, e40), W, '1e-60'))
hid = lambda q: hidden(G, q); attempt("hidden, center of r2 shifted by 1e-40, box 1e-70", lambda: krawczyk(hid, [H[0]+e40]+H[1:], '1e-70'))
for i in (0, 6, 7): attempt('hidden, 1e-40 added to "%s", box 1e-70' % EQN[i], lambda: krawczyk(add(hid, i, e40), H, '1e-70'))
tol = int(F(1, 10**150)*2**sp.Q); thr = int(F(1, 10**100)*2**sp.Q)
def test(name, M=None, An=None, bn=None):
    if M is not None: An, bn = b17.fixed(M)
    r, f = sp.trees(An, bn, 16, tol, log=None, splits=thr); bad = [k for k in sorted(r) if r[k] > thr]; print('%-44s orders that fail: %s' % (name, bad or 'none (1..17)'))
    for k in bad[:3]: print('        order %d:' % k, ', '.join('%s (%s)' % p for p in f.get(k, [])))
    sys.stdout.flush(); return An, bn
A0, b0 = test('unchanged', b17.build(G, H, None))
import io, contextlib
def newt(f, x):
    with contextlib.redirect_stdout(io.StringIO()): return newton(f, x, 5)
for i in range(8): test('changed: '+EQN[i], b17.build(G, newt(add(hid, i, e30), H), None))
test('hidden parameter r2 + 1e-30', b17.build(G, [H[0]+e30]+H[1:], None))
# one mixing changed: n^2 no longer in F_6
mix = Sys.mix
for q, nm in ((3, 'left mixing of 4, 5'), (5, 'left mixing of 6, 7')):
    Sys.mix = lambda s, th, i=3: mix(s, th+e30 if i == q and len(s.c) == 18 else th, i); test(nm+' + 1e-30', b17.build(G, H, None))
Sys.mix = mix
for i, j in ((19, 14), (34, 33)): A = A0.copy(); A[i, j] += int(F(1, 10**30)*2**sp.Q); test('a_%d,%d + 1e-30' % (i+1, j+1), None, A, b0)
