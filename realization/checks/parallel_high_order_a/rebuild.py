"""Check A: rebuild a scan configuration of realization/parallel/high_order with the author's code (pipe.py, unchanged)
and write the pattern of nonzero residues modulo P (A row supports and b support) as JSON, with the series-order test.
Usage: python3 rebuild.py AUTHOR_HIGH_ORDER_DIR OUT.json p n LW gens   (LW = 0 for plain pipelines; gens "1,1;2,5")"""
import sys, os, json, time
HO = os.path.abspath(sys.argv[1])
sys.path.insert(0, HO)
import numpy as np
import pipe
from nl import P
from series import series_order
out, p, n, LW, gs = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
gens = [tuple(map(int, x.split(','))) for x in gs.split(';')]
pipe.LAYER['W'] = LW or None
t = time.time()
A, w, info = pipe.method(p, gens, n=n)
o = [series_order(A, w, p, sd) for sd in (1, 2)]
preds = [[int(j) for j in np.nonzero(A[i, :i] % P)[0]] for i in range(len(A))]
bsup = [int(i) for i in np.nonzero(np.array(w) % P)[0]]
json.dump(dict(p=p, n=n, LW=LW, gens=gens, stages=len(A), series=o, preds=preds, bsupport=bsup,
               build_s=round(time.time() - t, 1)), open(out, 'w'))
print(p, n, LW, gens, len(A), o, round(time.time() - t, 1), flush=True)
