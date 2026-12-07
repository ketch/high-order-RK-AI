"""Runs the builders in ../../dirk/upper and tests the resulting (A, b) with the checker's own programs (order.py).
python3 author_tables.py sl|sn|dl|dn p1 p2 ...     (sl, sn: SDIRK linear, nonlinear; dl, dn: DIRK).  Nothing is written in the author's directory."""
import sys, os, time
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.join(HERE, '..', '..', 'dirk', 'upper')
sys.path.insert(0, HERE); sys.path.insert(1, UP); os.chdir(UP)
import numpy as np
import fld, order
PR = 2147483579; F = fld.Field(PR)
kind = sys.argv[1]; ps = list(map(int, sys.argv[2:]))
def low(p): q = (p + 1) // 2; return q * (q + 1) // 2 if p % 2 == 0 else (q * q + 1) // 2
ZL = [0,1,1,2,3,4,5,7,8,10,11,13,15,18,19,21,22,24,25,27,29]; ZSL = [0,1,1,2,3,5,7,9,11,13,15,18,21,25,28,32,36,41,45,50,55]
def dirk_low(p):                                     # realization/dirk/lower/NOTES.md, Theorems 10 and 11
    if p <= 11: return [0,1,1,2,3,4,5,7,8,10,11,13][p]
    q = p // 2; return 15 if p == 12 else (5*q - 15 if p % 2 == 0 else 5*q - 12)
def test(p, A, b, linear, tag, gam=None):
    t = time.time(); A = np.array(A, dtype=np.int64) % PR; b = np.array(b, dtype=np.int64) % PR; n = len(b)
    assert A.shape == (n, n) and not np.triu(A, 1).any(); d = np.diag(A); lin = order.linear_test(F, A, b, p + 1) if n < 130 else None
    if linear: assert lin is None or lin == p; res = f'linear order {lin}'
    if linear and lin is None: lin = order.linear_test(F, A, b, p + 1); assert lin == p; res = f'linear order {lin}'
    if not linear:
        assert lin in (None, p); o = order.series_test(F, A, b, p + 1, 11); assert o == p; m = min(p + 1, 12 if p <= 11 else 9)
        bad = order.tree_test(F, A, b, m); assert all(bad[i][0] == 0 for i in range(1, min(p, m) + 1)) and (m <= p or bad[p + 1][0] > 0)
        res = f'series order {o}, all trees of order <= {min(p, m)}, linear order {lin}'
    if gam is not None: assert (d == gam).all(); lb = max(low(p), ZSL[p] if p <= 20 else 0); dg = 'all diagonal entries gamma'
    else: lb = max(dirk_low(p), ZL[p] if p <= 20 else 0); dg = f'{int((d != 0).sum())} implicit'
    assert n >= lb
    print(f'p={p} {tag}: {n} stages (lower bound {lb}), {dg}, {res}, {time.time()-t:.1f}s', flush=True)
if kind == 'sl':
    import sdirk_matched as SM, sdirk_linear_table as SL; from core import inv
    g = inv(7)
    for p in ps:
        for mode in ('optimal', 'rational'):
            r = SM.best(p, mode, g, range(1, 60) if p < 25 else range(1, 8)); (A0, b0), _ = SL.method(p, mode, g)
            A, b = (r[4], r[5]) if len(r[4]) <= len(A0) else (A0, b0); test(p, A, b, True, 'SDIRK linear ' + mode, g)
if kind == 'sn':
    import sdirk_nonlinear_table as SN; from nonlin import *; from core import inv as iv
    g = iv(5)
    for p in ps:
        for mode in ('optimal', 'rational'):
            c, n = SN.plan(p, mode); e = p - n - 2; gens = SN.D(n, mode)[1]
            s, _ = attempt(lambda sd: dense_sdirk(gens, g, sd, mode))
            (A, b, pp), _ = attempt(lambda sd: endpoint(s, n, g, build(e, g, sd, mode).matrix(), e, sd)); assert len(A) == c
            test(p, A, b, False, 'SDIRK nonlinear ' + mode, g)
if kind == 'dl':
    import json, random; import mbuild as MB; from dbuild import *
    best = {}
    for l in open('mseq.jsonl'):
        r = json.loads(l)
        if r[0] not in best or r[1] < best[r[0]][1]: best[r[0]] = r
    T = sequences()
    for p in ps:
        e2 = (p - 2) // 2; e1 = p - 2 - e2; f = lambda e, sd: linear_system(e, T[0, e]['seq'], sd).matrix()
        def G0(sd):
            h1, h2 = random.Random(sd).randrange(1, PR), random.Random(sd + 7777).randrange(1, PR); return join(f(e1, sd) * h1 % PR, f(e2, sd + 500) * h2 % PR, p)
        (A, b), sd = attempt(G0); tag = 'plain join'
        if p in best and best[p][1] < len(A): (A, b), sd = MB.build_matched(best[p]); tag = 'matched join'
        test(p, A, b, True, 'DIRK linear ' + tag)
if kind == 'dn':
    import json; from dnl import *; from ddp import load
    T = load(); D = json.load(open('ddense_plans.json'))
    for p in ps: n, A, b, info = method(p, T, D); test(p, A, b, False, 'DIRK nonlinear')
