"""Reruns table17.py (scratch copy COPY of the repository) with a log of what the program accepts without an exact reason:
 - every system in lin(): number of unknowns and of certified pivots. Equal numbers: the solution of the square part is the only one, so it is the exact one
   (the combination exists by Lemma A). Fewer pivots: the skipped columns would need an exact reason;
 - the entries of the left tableau that are set to 0 on and above the diagonal: are they exactly [0,0]?
 - distances left node - right node for ALL left stages (table17.py divides only by the distances of nine left nodes).
It also prints the modules and files of the repository that are opened. usage: pivots17.py COPY first|a|b|c"""
import sys, builtins, io
from pathlib import Path
copy = Path(sys.argv[1]).resolve(); opened = set(); io_open = io.open
def spy(f, *a, **k):
    p = str(f)
    if str(copy) in p: opened.add(p.split(str(copy)+'/')[1])
    return io_open(f, *a, **k)
io.open = spy; sys.path.insert(0, str(copy/'cgpt/certify-17-20-23')); sys.dont_write_bytecode = True
import table17 as T
from iv import I, val, exact0, ten
log = []; lin0 = T.lin
def lin(M, t):
    cols = T.pivots(M); log.append((len(M), len(M[0]), len(cols))); return lin0(M, t)
T.lin = lin
class NS(T.SimpleNamespace):
    def __init__(s, **k): super().__init__(**k); NS.last = s
T.SimpleNamespace = NS
add_exact = []; has0 = I.has0
half0 = T.half
def half(v, pre, P, t):
    """as T.half; the calls of has0 from the loop over the upper triangle are recorded"""
    import inspect
    def h0(s):
        if inspect.currentframe().f_back.f_code.co_name == 'half': add_exact.append(exact0(s))
        return has0(s)
    I.has0 = h0
    try: A = half0(v, pre, P, t)
    finally: I.has0 = has0
    # calls in half: 11 scale factors (not exact zeros), then the upper triangle 18*19/2
    up = add_exact[-171:]; print('upper triangle of the left tableau: %d entries, exact zeros: %d' % (len(up), sum(up)))
    H = NS.last; d = v[0]/v[1]; half.nodes = [d*x for x in H.c]; return A
T.half = half; R = T.trees16.right_for_products
def right(pre, hid, full=False): H = R(pre, hid, full); right.H = H; return H
T.trees16.right_for_products = right
name = sys.argv[2]; T.construct(name); c = T.load(name)[1][-3]
print('lin: %d systems; (equations, unknowns, certified pivots):' % len(log), log); print('every system has as many pivots as unknowns:', all(a[1] == a[2] for a in log))
yr = [1-val(c)*val(x) for x in right.H.c]; D = [(val(l)-y, i+1, j+1) for i, l in enumerate(half.nodes) for j, y in enumerate(yr)]
m = min(D, key=lambda q: q[0].mig()); print("all 18*17 distances left-right node nonzero:", all(not q[0].has0() for q in D), "; smallest", ten(m[0].mig()), "at stages %d, %d'" % m[1:])
print('files opened:', sorted(opened)); print('modules:', sorted({m.__file__.split(str(copy)+'/')[1] for m in sys.modules.values() if getattr(m, '__file__', None) and str(copy) in m.__file__}))
