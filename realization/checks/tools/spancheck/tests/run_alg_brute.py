"""Brute force over all rooted trees through order P for a tableau over a tower algebra (brute.TowerField, nested
arithmetic) or over Q[x]/(m) (brute.NField, no inverses needed), independent of rings.py; compared with spancheck's
exact run: first failing order, and spancheck's failing tree among the failing trees of that order.
usage: python3 run_alg_brute.py FILE P"""
import os
import sys
import time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from brute import brute, TowerField, NField, all_trees  # noqa: E402
from tabio import read_tableau  # noqa: E402
from spancheck import run_exact_tower, run_exact_nf, tree_str  # noqa: E402

path, p = sys.argv[1], int(sys.argv[2])
T = read_tableau(path)
t0 = time.time()
if T.tower is not None:
    Fld, kind = TowerField(T.tower), 'the tower (nested arithmetic)'
else:
    assert T.m is not None
    Fld, kind = NField(T.m), 'Q[x]/(m) (Fraction coefficients, long division)'
first, failing, _ = brute(T.A, T.b, p, Fld, want_dims=False, stop_at_failure=True)
tb = time.time() - t0
top = first if first else p + 1
cnt = sum(len(v) for n, v in all_trees(p).items() if n < top)
print('%s: brute force over %s: all %d trees of order < %d hold; first failing order %s (%d failing trees of that '
      'order), %.0f s' % (path, kind, cnt, top, first, len(failing), tb))
t1 = time.time()
if T.tower is not None:
    R, res = run_exact_tower(T, p)
else:
    out = run_exact_nf(T, p)
    assert len(out) == 1, 'spancheck split the modulus; compare per factor instead'
    res = out[0][1]
print('spancheck: first failing order %s, tree %s, %d candidates, %.1f s' % (
    res['fail_order'], tree_str(res['tree']) if res['tree'] is not None else '-', res['evaluated'], time.time() - t1))
ok = res['fail_order'] == first and (first is None or res['tree'] in failing)
print('AGREE' if ok else 'DISAGREE')
sys.exit(0 if ok else 1)
