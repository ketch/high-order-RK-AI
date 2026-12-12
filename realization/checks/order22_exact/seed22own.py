"""The 19-stage seed of order 12 in another arithmetic, with smaller boxes. Runs the text of refine.py of COPY with ball := seedball.py; the last box radii
1e-220, 1e-150 are replaced by 1e-500, 1e-480. Then: comparison with the interval endpoints that seed22.py transfers; supports; spaces F_k [N]; all trees [N].
usage: seed22own.py COPY SEED22.json OUT.pkl"""
import sys, os, json, pickle, tempfile
from fractions import Fraction as F
import seedball; sys.modules['ball'] = seedball
from flint import arb, ctx
copy, sj, out = os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3]; src = copy+'/realization/one_more/order12_opt'
A = [[F(0)]*19 for _ in range(19)]
for l in open(src+'/../../../search/solutions/s19_p12_realization_smallcoef.txt'):
    w = l.split()
    if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = F(w[3])
c = [sum(r) for r in A]; d = 1-c[14]; text = open(src+'/refine.py').read()
for a, b in (('unit(220)', 'unit(500)'), ('unit(150)', 'unit(480)'), ('newton(F1, x, 6)', 'newton(F1, x, 8)')): assert text.count(a) == 1; text = text.replace(a, b)
sys.argv = [src+'/refine.py', tempfile.mkdtemp()+'/o.txt', '93/250', '427/1000', '191/500']+[str(v) for v in (c[3], c[5], c[7], c[8], c[9], (1-c[16])/d, 1-c[13])]
ns = {'__file__': src+'/refine.py', '__name__': 'refine'}; exec(compile(text, 'refine.py', 'exec'), ns)
At = [[x.x for x in r] for r in ns['At']]; bt = [x.x for x in ns['bt']]; pickle.dump([[(x.mid().str(1250, radius=False), x.rad().upper().str(10, radius=False)) for x in r] for r in At+[bt]], open(out, 'wb'))
print('largest radius', max(x.rad() for r in At+[bt] for x in r).str(3), 'stored with rounding: see p22.py')
am, bm = json.load(open(sj)); S = arb(2)**1600; inside = cnt = exact = 0; mg = arb(0)
for x, (lo, hi) in [(x, e) for r, q in zip(At+[bt], am+[bm]) for x, e in zip(r, q)]:
    cnt += 1; lo, hi = arb(lo)/S, arb(hi)/S; exact += bool(x.is_zero() and lo == 0 and hi == 0); inside += bool((lo < x and x < hi) or (x.is_zero() and lo == 0 and hi == 0)); mg = max(mg, hi-lo)
print('entries %d; my ball strictly inside the transferred interval, or both exactly 0: %d (exactly 0: %d); widest transferred interval %s' % (cnt, inside, exact, mg.str(3)))
Z = [1, 2, 3, 5]; print('b is exactly 0 on stages 2, 3, 4, 6 (both enclosures):', all(bt[i].is_zero() and bm[i] == [0, 0] for i in Z)); print('stages where b = 0 exactly:', [i+1 for i in range(19) if bt[i].is_zero()])
import spans
Am = [[x.mid() for x in r] for r in At]; b = [x.mid() for x in bt]; cm = [sum(r, arb(0)).mid() for r in Am]; tol = arb('1e-150'); Fk = spans.defects(Am, cm, 6, tol); W = [i for i in range(19) if i not in Z]
for k in range(2, 7): V, hi, lo = Fk[k]; print('[N] word columns: dim F_%d = %d (gap %s / %s); largest entry off Z: %s' % (k, len(V), hi, lo, spans.small(max([abs(v[i]) for v in V for i in W]))))
def rk(V): s = spans.Span(tol); s.add(V); return len(s.B)
print('[N] rank of F_5 on the other stages:', rk([[v[i] for i in W] for v in Fk[5][0]]), '; F_4:', rk([[v[i] for i in W] for v in Fk[4][0]] or [[arb(0)]]))
# all forests with k <= 5 vertices: v - kappa c^k restricted to the live stages [N]
from flint import arb_mat
AM = arb_mat(Am); Sk = {1: [cm+[arb(1)]]}; pw = lambda x, k: x**k
for k in range(1, 6):
    if k > 1:
        X = spans.Span(tol); X.add([[x.mid() for x in r]+[(v[-1]/k).mid()] for r, v in zip(spans.apply(AM, Sk[k-1]), Sk[k-1])])
        for j in range(1, k//2+1): X.add([[(x*y).mid() for x, y in zip(u, v)] for u in Sk[k-j] for v in Sk[j]])
        Sk[k] = X.B
    E = [[v[i]-v[-1]*pw(cm[i], k) for i in W] for v in Sk[k]]; print('[N] forests with %d vertices: largest error at live stages %s, rank %d' % (k, spans.small(max(abs(x) for r in E for x in r)), rk(E)))
t = [sum((a*x**4 for a, x in zip(r, cc)), arb(0))-y**5/5 for cc in [[sum(r, arb(0)) for r in At]] for r, y in zip(At, cc)]; print('t = Ac^4 - c^5/5 at stage 5:', t[4].str(8), '(nonzero)'); assert not t[4].contains(0)
bs = lambda m: sum((x*y*y*z**m for x, y, z in zip(bt, t, [sum(r, arb(0)) for r in At])), arb(0)); print('b t^2, b c t^2, b c^2 t^2:', bs(0).str(3), bs(1).str(3), bs(2).str(8)); print('b_i, live stages: smallest abs', min(abs(bt[i]) for i in W).str(5))
print('[N] all trees of the seed:'); spans.trees(Am, b, 12, tol)
