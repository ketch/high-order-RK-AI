"""Control: the I-alpha points of h_point.py lie on the archived curve C(D,T) of ia.json."""
import json, os, sympy as sp
from sources import ROOT
js = json.load(open(os.path.join(ROOT, 'cgpt', 'order14-24', 'bb', 'ia.json')))
a, b = sp.symbols('a b'); p = 1000003
C = sp.Poly(sp.sympify(js['curve'].replace('^', '**')), a, b)
for D0, T0 in [(140893, 969474), (800877, 903166), (800877, 584460), (140893, 969475)]:
    print((D0, T0), 'C mod p =', int(C.eval({a: D0, b: T0})) % p)
