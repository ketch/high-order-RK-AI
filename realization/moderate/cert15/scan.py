"""Random search for free parameters with small coefficients (not part of the proof). python3 -B scan.py seconds seed start1.json start2.json ...
Each trial is a complete run of the certified construction. Prints improvements; the last line printed is the best."""
import json, random, sys, time, io, contextlib
from arith import *
from certify import run
T0 = time.time(); rn = random.Random(int(sys.argv[2])); ST = [json.load(open(f)) for f in sys.argv[3:]]; best = {}
def swapped(s):
    """exchange w and 1 - X4: the equations are symmetric in them; k4 and the r_i do not change, k1..k3 neither"""
    s = dict(s); c = [int(x) for x in s['center']]; one = 1 << P; c[1], c[7] = one - c[7], one - c[1]; s['center'] = [str(x) for x in c]; return s
ST = [(i, sw, swapped(s) if sw else s) for i, s in enumerate(ST) for sw in (0, 1)]; fr = lambda k, n: '%d/%d' % (k, n)
def rand(): return dict(roles=rn.sample(range(3), 3), s1=fr(rn.randint(1, 99), 100), nuS=['1', '1/2', '1/3', '1/4'], seed=[fr(2 * rn.randint(2, 48) + 1, 100), fr(2 * rn.randint(2, 48) + 1, 100)], X1=fr(rn.randint(-30, 130), 100), sigma1=fr(rn.randint(1, 120), 100))
def mutate(p):
    q = dict(p); k = rn.choice(['s1', 'seed0', 'seed1', 'X1', 'sigma1', 'roles', 'nuS']); st = rn.choice([1, 2, 5, 12])
    mv = lambda x: fr(int(Fraction(x) * 100) + rn.choice([-1, 1]) * rn.randint(1, st), 100)
    if k in ('s1', 'X1', 'sigma1'): q[k] = mv(q[k])
    elif k == 'roles': q[k] = rn.sample(range(3), 3)
    elif k == 'nuS': q[k] = [fr(int(Fraction(x) * 100) + rn.randint(-st, st) * 3, 100) for x in q[k]]
    else: s = list(q['seed']); i = int(k[-1]); s[i] = mv(s[i]); q['seed'] = s
    return q
def value(st, p):
    try:
        with contextlib.redirect_stdout(io.StringIO()): rec, A, b, *_ = run(dict(st, **p), verbose=False)
    except (ArithmeticError, AssertionError): return None
    return max(max(abs(mid(x)) for r in A for x in r), max(abs(mid(x)) for x in b)), max(abs(mid(x)) for x in b)
top = None; phase = 0
while time.time() - T0 < float(sys.argv[1]):
    i = rn.randrange(len(ST)); b = best.get(i)
    if b and rn.random() < .85: p = mutate(b[1])
    else: p = rand()
    v = value(ST[i][2], p)
    if v and (b is None or v[0] < b[0][0]):
        best[i] = (v, p)
        if top is None or v[0] < top: top = v[0]; print('%.0f s: start %d swap %d max %.5g max|b| %.4g %s' % (time.time() - T0, ST[i][0] + 1, ST[i][1], v[0], v[1], json.dumps(p)), flush=True)
for i, (v, p) in sorted(best.items()): print('best for start %d swap %d: %.5g, max|b| %.4g %s' % (ST[i][0] + 1, ST[i][1], v[0], v[1], json.dumps(p)))
