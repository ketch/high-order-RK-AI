"""Runs the authors' certify.py (in a scratch copy COPY of the repository) with logging, and compares all their enclosures with mine.
RK21_FIELD=.../field.so python3 audit.py COPY 18|19"""
import os, sys, io, contextlib
copy, p = os.path.abspath(sys.argv[1]), int(sys.argv[2]); sys.path.insert(0, os.path.join(copy, 'cgpt', 'certify-18-19')); sys.argv = ['certify.py', str(p)]
import common, halves, certify
from iv import P
log = dict(lift=[], gauge=[], refit=[]); calls = []
old_fit = halves.fit
def fit(fs, targets, ids=None): log['lift'].append((len(fs), len(targets))); return old_fit(fs, targets, ids)
halves.fit = fit
old_refit = halves.refit
def refit(fs, tests, v):
    ff, hh = old_refit(fs, tests, v); pos = max(common.val(x).mag() for x in hh[1:9]); log['refit'].append((common.ten(common.val(hh[0]).mig()), common.ten(pos))); return ff, hh
halves.refit = refit
old_stage = halves.Half.stage; dup = []
def stage(s, j, x, f, omit=None):
    eq = [i+1 for i, y in enumerate(s.c) if common.val(x-y).has0()]
    if eq or omit is not None: dup.append((len(s.c)+1, eq, None if omit is None else omit+1))
    return old_stage(s, j, x, f, omit)
halves.Half.stage = stage
keep = {}
old_right = certify.right
def right(D, *a): keep['D'] = D; H = old_right(D, *a); keep['H'] = H; return H
certify.right = right
out = io.StringIO()
with contextlib.redirect_stdout(out): A, w = certify.run(p)
ref = open(os.path.join(copy, 'cgpt', 'certify-18-19', 'verify%d.log' % p)).read(); print('order %d: output equal to the stored log: %s' % (p, out.getvalue() == ref))
print('   predecessor systems: %d; all functionals used are certified independent; (functionals, equations): %s' % (len(log['lift']), sorted(set(log['lift']))))
print('   stages with an equal earlier node or the argument omit (stage, equal nodes, omit):', dup)
print("   refit at 14'..17': second functional, abs value at 1 and largest value on z..z^8:", log['refit'])
D, H = keep['D'], keep['H']; F = [common.scale(common.inner(f, 8), D['c']) for f in D['V']]
with contextlib.redirect_stdout(io.StringIO()): common.rank_at_least(F, 5)
print('   rank of the five functionals of V on P_8 is 5 (not tested by certify.py at order 18)')
for k in ('iv', 'halves'): sys.modules.pop(k, None)
import build as m
b = m.b; G, L, R_, M = m.whole(p, lambda *a, **k: None); inside = total = apart = wide = 0; big = b.R(0)
for r, q in zip(A+[w], M['A']+[M['b']]):
    assert len(r) == len(q)
    for x, y in zip(r, q):
        x = common.val(x); z = b.dyadic(x.a, x.b, P); total += 1; inside += b.val(y).inside(z); apart += not (b.val(y)-z).has0(); e = (b.val(y)-z).mag(); big = e if e > big else big; wide += not b.val(y).inside(z) and (x.b-x.a <= 2 or not (b.val(y).rad() < z.rad()))
print('   %d coefficients: my ball inside their interval %d, not inside because theirs is narrower than mine %d, disjoint %d, largest difference bound %s' % (total, inside, wide, apart, b.small(big)))
