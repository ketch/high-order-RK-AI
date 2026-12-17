import sys, time
sys.path.insert(0, ".")
sys.set_int_max_str_digits(0)
from tabio import read_tableau
from rings import AlgebraRing, build_tower
T0 = time.time()
T = read_tableau("../s19_p12_exact_c8half.txt"); print("read", time.time()-T0, flush=True)
D, tab, gens = build_tower(T.tower, len(T.tower)); print("tower table built, D =", D, time.time()-T0, flush=True)
R = AlgebraRing(D, tab); ge = [R.from_vec(g) for g in gens]; cache = {}
x = R.from_polydict(T.A[16][2], ge, cache); print("one entry converted", time.time()-T0, flush=True)
y = R.from_polydict(T.A[17][3], ge, cache); t1 = time.time()
z = R.mul(x, y); print("one multiplication %.1f s" % (time.time()-t1), flush=True)
