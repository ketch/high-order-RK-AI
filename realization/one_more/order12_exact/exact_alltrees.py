"""(exact_alltrees.py: ALL rooted trees through order 12, shard K of NSHARD; usage python3 exact_alltrees.py PKL K NSHARD)
Independent exact check: evaluate b.u(t) - 1/gamma(t) in K96 for a sample of rooted trees, from the exact tableau
written by build_exact.py (pickle of the tower components), with the nested quadratic-extension arithmetic of
fields.py (own code, not spancheck).  Trees: all trees of order <= 5, and at order 12 and 13 the tall tree, the bushy
tree and three mixed trees.  python3 exact_trees.py TABLEAU.pkl"""
import sys, time, pickle
from fractions import Fraction as Fr
sys.set_int_max_str_digits(0)
T0 = time.time()
PK = sys.argv[1]; SHARD, NSH = int(sys.argv[2]), int(sys.argv[3])
sys.argv = [sys.argv[0], '1/10', '39/50', '1/4', '/dev/null']
src = open('build_exact.py').read(); src = src[:src.index("# everything in K96 now")]
exec(src)                                    # NF (K12), T2 (K24), K48, K96 classes with their relations
print('tower ready', time.time()-T0, flush=True)
D = pickle.load(open(PK, 'rb'))
def elem(dct):
    z = {}
    for (i, j, k, l), c in dct.items(): z.setdefault((j, k, l), {})[i] = c
    def k12(j, k, l):
        co = z.get((j, k, l), {})
        if not co: return NF.const(0)
        n = max(co)+1; return NF(flint.fmpq_poly([flint.fmpq(Fr(co.get(i, 0)).numerator, Fr(co.get(i, 0)).denominator) for i in range(n)]))
    def k24(k, l): return T2(k12(0, k, l), k12(1, k, l))
    def k48(l): return K48(k24(0, l), k24(1, l))
    return K96(k48(0), k48(1))
A = [[elem(x) for x in row] for row in D['A']]; b = [elem(x) for x in D['b']]
print('tableau loaded', time.time()-T0, flush=True)
n = 19; one = K96.const(1); zero = K96.const(0)
def Av(v): return [sum((A[i][j]*v[j] for j in range(i)), zero) for i in range(n)]
cache = {}
def u(t):
    """t: tuple of subtrees (sorted); returns (vector, order, gamma)"""
    if t in cache: return cache[t]
    vec = [one]*n; order = 1; gam = 1
    for s in t:
        vs, os_, gs = u(s); w = Av(vs) if (s, 'A') not in cache else cache[(s, 'A')]
        cache[(s, 'A')] = w
        vec = [x*y for x, y in zip(vec, w)]; order += os_; gam *= gs
    gam *= order
    cache[t] = (vec, order, gam); return cache[t]
_tc = {}
def trees(k):
    if k in _tc: return _tc[k]
    _tc[k] = _trees(k); return _tc[k]
def _trees(k):
    """all rooted trees with k vertices as sorted tuples of subtrees"""
    if k == 1: return [()]
    out = set()
    def parts(m, maxt):
        if m == 0: yield (); return
        for size in range(1, m+1):
            for s in trees(size):
                if maxt is None or (size, s) <= maxt:
                    for rest in parts(m-size, (size, s)): yield ((size, s),)+rest
    for p in parts(k-1, None): out.add(tuple(sorted(s for _, s in p)))
    return sorted(out)
leaf = ()
def chain(k):
    t = leaf
    for _ in range(k-1): t = (t,)
    return t
def bushy(k): return tuple([leaf]*(k-1))
alltrees = [t for k in range(1, 13) for t in trees(k)]
assert len(alltrees) == 7813, len(alltrees)
mine = [t for idx, t in enumerate(alltrees) if idx % NSH == SHARD]
bad = 0
for t in mine:
    vec, order, gam = u(t)
    res = sum((x*y for x, y in zip(b, vec)), zero)-K96.const(Fr(1, gam))
    if not res == 0: bad += 1; print('NONZERO residual: order', order, 'tree', t, flush=True)
print('shard %d of %d: %d trees of order <= 12 evaluated exactly in K96, %d nonzero residuals' % (SHARD, NSH, len(mine), bad), time.time()-T0, flush=True)
