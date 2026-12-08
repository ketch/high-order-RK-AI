"""First part with K = 10: 30 stages, dense order 11, marks 0, 1, x1..x4 (times a). Seed: a 19-stage method of order 12 and its endpoint.
First part with K = 11: 36 stages, dense order 12, seed: a 25-stage method of order 14 (json of k11hp.jl).
build_first10(json of k10hp.jl, method file): stages S, T, H (orders 8, 9, 9), T1, T2, T3 (order 10), four marks (order 11).
python3 first10.py FILE.json METHOD12 : builds and tests (all 3047 rooted trees through order 11)"""
import sys; sys.dont_write_bytecode = True
import json
from parts import *
from info import load
def build_first10(D, method, verbose=True, which=0):
    K = D['K']; Q, n0 = {10: (12, 19), 11: (14, 25)}[K]; A, b = load(method, n0); S = Sys(A, b, Q, True); n = 28; js = range(K-4, K+2); X = [mpf(x) for x in D['marks'][:3]] + [mpf(D['marks'][3+which])]
    if verbose: print(" first part, dimensions of U(j):", dims(S, js))
    for o, x, f in D['stages']: S.stage(mpf(x), o, [mpf(y) for y in f]); print("   stage of order", o, "node", mp.nstr(S.c[-1], 10), "z", mp.nstr(S.rows[-1][2][-1], 4), dims(S, js))
    marks = [(mpf(1), n0)]
    for x in X: S.stage(x, K+1, E_(x, n)); marks.append((x, S.n-1))
    if verbose: print("  front complete:", dims(S, js), "stages", S.n, "max|a| %s" % mp.nstr(max(abs(v) for r in S.A for v in r), 4))
    assert not S.U(K) and S.n == n0+11; return S, marks
if __name__ == '__main__':
    mp.mp.dps = 110; D = json.load(open(sys.argv[1])); S, m = build_first10(D, sys.argv[2]); print("marks", [mp.nstr(x, 12) for x, _ in m]); test_first(S, D['K'], m)
