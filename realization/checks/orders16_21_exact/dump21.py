"""Runs the authors' opening5.run() and dense10.py in a scratch copy and writes their exact numbers. usage: dump21.py COPY OPENING.json PREDICTOR.json"""
import sys, json, subprocess, os
from fractions import Fraction as F
copy, o1, o2 = map(os.path.abspath, sys.argv[1:4]); sys.path.insert(0, copy+'/cgpt/priority-work'); import opening5 as op
S = op.run(); e = lambda x: [[str(c) for c in op.q(x).a.to_list()[::-1]], [str(c) for c in op.q(x).b.to_list()[::-1]]]; print('modulus used by sympy (highest first):', op.K.mod.to_list() if hasattr(op.K.mod, 'to_list') else op.K.mod)
json.dump(dict(A=[[e(x) for x in r] for r in S.A], c=[e(x) for x in S.c], z=[e(x) for x in S.z], rows=[[o, [e(x) for x in f], [e(x) for x in r]] for o, f, r in S.rows], disc=e(op.E(op.disc))), open(o1, 'w'))
d = json.load(open(copy+'/realization/moderate/explicit20to22/data/s21_52_b1_1.json')); m = list(map(F, d['marks'])); ratios = [F(round(x/m[0]*10**24), 10**24) for x in m[1:]]; print('ratios', *ratios)
subprocess.run([sys.executable, '-B', copy+'/cgpt/exact-stage-gaps/dense10.py', o2, *map(str, ratios)], check=True)
