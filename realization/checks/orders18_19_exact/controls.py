"""Negative controls: every changed problem must fail. python3 controls.py"""
import time
from build import *
t0 = time.time(); q = lambda *a, **k: None; n = bad = 0
def must_fail(name, f):
    global n, bad; n += 1
    try: f(); bad += 1; print('   NOT DETECTED:', name)
    except (ArithmeticError, AssertionError) as ex: print('   %s: %s' % (name, ex))
G = all18(q); tb = G['tb']; op = open18(tb, log=q); print('order 18')
for i in (0, 3): must_fail('opening, center %d shifted by 1e-40' % i, lambda: open18(tb, log=q, shift=(i, '1e-40')))
for i in (0, 4, 9, 13, 19): must_fail('join, center %d shifted by 1e-40' % i, lambda: join18(tb, op, log=q, shift=(i, '1e-40')))
def eq18(i):
    F = lambda z: [x+(R('1e-40') if l == i else 0) for l, x in enumerate(G['F'](z))]; b.krawczyk(F, G['Z'], R('1e-120'), q)
for i in (0, 2, 5, 7, 10, 14, 18, 19): must_fail('join, 1e-40 added to equation %d' % i, lambda: eq18(i))
def left(key, i=None):
    g = dict(G)
    if i is None: g[key] = g[key]+R('1e-40')
    else: g[key] = list(g[key]); g[key][i] = g[key][i]+R('1e-40')
    halves(18, g, log=q)
for key, i in (('e', None), ('k', None), ('x8', None), ('xs', 0), ('xs', 1), ('X', None), ('r3', 0), ('r3', 1), ('r3', 2), ('r4', 0), ('r4', 3), ('y', 1), ('y', 3), ('D', None)): must_fail('halves, %s %s changed by 1e-40' % (key, '' if i is None else i+1), lambda: left(key, i))
G = all19(q); tb = G['tb']; print('order 19')
must_fail('opening, center 2 shifted by 1e-40', lambda: open19(tb, log=q, shift=(2, '1e-40')))
must_fail('stage 22, s_3 changed by 1e-40, old center', lambda: b.krawczyk(lambda z: (lambda T, p: [ev(J(f), z[0])+sum((a*ev(J(f), x) for a, x in zip(z[1:], G['xs'])), R(0)) for f in (T, p, sh(p), sh(p, 2), sh(p, 3))]+[sum((a*(x-z[0])*s for a, x, s in zip(z[1:], G['xs'], S2)), R(0))])(*left_space(G['xs'], S2)), [G['y5']]+list(G['rho']), R('1e-110'), q)) if (S2 := [s+(R('1e-40') if i == 2 else 0) for i, s in enumerate(G['dat']['s'])]) else None
def eq19(i):
    F = lambda z: [x+(R('1e-40') if l == i else 0) for l, x in enumerate(G['F'](z))]; b.krawczyk(F, G['Z'], R('1e-90'), q)
for i in (0, 3, 6, 9, 13, 18, 23, 27, 31): must_fail('join, 1e-40 added to equation %d' % i, lambda: eq19(i))
def h19(key, i=None):
    g = dict(G)
    if key == 's': g['dat'] = dict(G['dat']); g['dat']['s'] = list(G['dat']['s']); g['dat']['s'][i] = g['dat']['s'][i]+R('1e-40')
    elif i is None: g[key] = g[key]+R('1e-40')
    else: g[key] = list(g[key]); g[key][i] = g[key][i]+R('1e-40')
    halves(19, g, log=q)
for key, i in (('e', None), ('x8', None), ('xs', 0), ('xs', 1), ('s', 1), ('s', 2), ('s', 3), ('s', 4), ('y5', None), ('rho', 2), ('X', None), ('r3', 1), ('r4', 2), ('y', 1), ('y', 2), ('y', 3), ('c', None)): must_fail('halves, %s %s changed by 1e-40' % (key, '' if i is None else i+1), lambda: h19(key, i))
print('%d controls, %d not detected; time %.1f s' % (n, bad, time.time()-t0))
