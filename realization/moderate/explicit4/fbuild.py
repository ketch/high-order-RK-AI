"""First parts from fphp.jl: seed method and endpoint, the stages of the json file, w marks of order K+1.
python3 fbuild.py FIRST.json METHOD [which last mark] [test order, default K+1]: builds and tests (all rooted trees)"""
import sys; sys.dont_write_bytecode = True
import json
from parts import *
from info import load
def nst(f): return max(int(l.split()[1]) for l in open(f) if l.startswith('b '))
def build_first(D, method, verbose=True, which=0):
    K, Q, w = D['K'], D['q'], D.get('w', 4); n0 = nst(method); A, b = load(method, n0); S = Sys(A, b, Q, True); n = K+17; js = range(K-5, K+2); X = [mpf(x) for x in D['marks'][:w-1]] + [mpf(D['marks'][w-1+which])]
    if verbose: print(" first part, dimensions of U(j):", dims(S, js))
    for o, x, f in D['stages']: S.stage(mpf(x), o, [mpf(y) for y in f]); verbose and print("   order", o, "node", mp.nstr(S.c[-1], 8), "z", mp.nstr(S.rows[-1][2][-1], 4), dims(S, js))
    marks = [(mpf(1), n0)]
    for x in X: S.stage(x, K+1, E_(x, n)); marks.append((x, S.n-1))
    print("  front K = %d complete: %s, stages %d, max|a| %s" % (K, dims(S, js), S.n, mp.nstr(max(abs(v) for r in S.A for v in r), 4)))
    assert not S.U(K) and S.n == n0+1+len(D['stages'])+w; return S, marks
def coefrows(S, K): return [S.row(K, [mpf(1) if i == d else mpf(0) for i in range(K+1)]) for d in range(K+1)]
if __name__ == '__main__':
    mp.mp.dps = 110; D = json.load(open(sys.argv[1])); S, m = build_first(D, sys.argv[2], True, int(sys.argv[3]) if len(sys.argv) > 3 else 0); print("marks", [mp.nstr(x, 12) for x, _ in m]); test_first(S, D['K'], m)
