"""The 47-stage first part (dense order 14) of the order-28 method, rebuilt stage by stage in ball arithmetic (FLINT arb, ballc.py),
for the join of Theorem E. Inputs: the order-16 seed with 31 stages and the enclosures of the nodes and functionals of the 10 new
stages and of the first four marks from ChatGPT's certificate (cgpt_pred_dump.py). The fifth mark is computed here: the simple
root near 0.0957 of J u, u = generator of U(13) after the first four marks (interval Newton = Krawczyk in one variable).

Construction (as realization/moderate/explicit9/fbuild.py and real.py, class Sys, nonlinear case; Lemma A of
realization/nonlinear/build/NOTES.md): rows E_0 (order 99), endpoint E_1 (order 16, row b), moments int t^i (order 15-i, row b c^i);
a stage of order o, node y, functional nu has the row (g + m A)/z, g = k-row for nu(J .) (combination of rows of order >= o-1),
m_k = m'_k/(c_k - y), m' = row for -nu((t-y) .), z = nu(1) + sum m. Marks: evaluation stages of order 14 (m = 0, z = 1).
Every combination is a certified square solve on a minor chosen once from midpoints; the residuals of the other equations are
reported (they vanish by ChatGPT's certificate, which is not rechecked here).

Seed modes: 'exact' = every entry of the seed tableau (also the zeros of the strictly lower part) is a ball of radius
2.81e-49 max(1, |value|) around the stored decimal (the bound proved by ChatGPT, cgpt/priority-work/tableau16.log, FINDINGS 137);
then the output encloses the exact first part. 'decimal' = the decimals are taken as exact numbers (a numerical first part, for tests).

usage: python3 -B pred28.py SEED.txt DUMP.json OUT.json BITS exact|decimal [EPS]
  EPS: proved bound on |seed entry - decimal| / max(1, |decimal|) (default 2.81e-49, for the 115-digit file s31_p16_first.txt, now search/solutions/s31_p16_realization_first.txt;
  1e-318 for the 320-digit file s31_320.txt written by ../checks/orders16_21_exact/b16.py, whose enclosure has radius 7.4e-607)"""
import sys, os, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'checks', 'orders20_23_exact'))
if os.environ.get('RK_LIB'): sys.path.insert(0, os.environ['RK_LIB'])
from ballc import *
from opening import pick
t0 = time.time(); setprec(int(sys.argv[4])); mode = sys.argv[5]; assert mode in ('exact', 'decimal')
def loadx(t):
    """ball [m +- r] from a pair of decimal strings (m, r); keeps the error of parsing m at the working precision (arb_set_fmpq), and 1e-4 relative for the printed r"""
    m, r = R(t[0]), R(t[1]); return blow(m, r*R('1.0001')+m.rad())
# seed
n0 = 31; S = {}; B0 = {}
for line in open(sys.argv[1]):
    w = line.split()
    if not w or w[0] not in ('a', 'b'): continue
    if w[0] == 'a': S[(int(w[1])-1, int(w[2])-1)] = w[3]
    else: B0[int(w[1])-1] = w[2]
EPS = R(sys.argv[6] if len(sys.argv) > 6 else '2.81e-49')
def seedval(s):
    v = R(s) if s is not None else R(0)
    return blow(v, EPS*(R(1) if abs(v) < R(1) else abs(v))+v.rad()) if mode == 'exact' else v
A = [[seedval(S.get((i, j))) for j in range(i)] for i in range(n0)]; b0 = [seedval(B0.get(i)) for i in range(n0)]
A.append(list(b0)); n = n0+1                                       # endpoint stage (node 1)
c = [sum(r, R(0)) for r in A]
print('seed: %d stages (mode %s); endpoint stage %d; largest |c - 1| at the endpoint %s' % (n0, mode, n, small(abs(c[-1]-1))), flush=True)
q = 16; L = 24
unit = lambda i, N: [R(int(i == k)) for k in range(N)]
rows = [(99, [R(1)]+[R(0)]*(L-1), unit(0, n)), (q, [R(1)]*(q+1), unit(n0, n))]
for i in range(q): rows.append((q-1-i, [R(1)/(d+i+1) for d in range(q-i)], [b0[k]*c[k]**i for k in range(n0)]+[R(0)]))
worst = [R(0)]
def avail(j): return [(f[:j+1], r) for o, f, r in rows if o >= j]
def combo(j, tg):
    T = avail(j); m = len(T); M = [[f[d] for f, r in T] for d in range(j+1)]; I = pick(M, m); w = solve1([M[i] for i in I], [tg[i] for i in I])
    res = [dot(w, M[i])-tg[i] for i in range(j+1)]
    if not all(t.has0() for t in res): raise ArithmeticError('an overdetermined combination is inconsistent (a residual excludes 0)')
    worst[0] = biggest([worst[0]]+res); N = len(c)
    return [dot(w, [r[k] if k < len(r) else R(0) for f, r in T]) for k in range(N)]
zs = []; seps = []; rowsum = [R(0)]
def add(o, y, nu, evaluation=False):
    N = len(c); g = combo(o-1, nJ(nu[:o+1]))
    if evaluation: m = [R(0)]*N; z = R(1)
    else:
        mr = combo(o-1, [-t for t in ns(nu[:o+1], y)]); m = [mr[k]/(c[k]-y) for k in range(N)]; z = nu[0]+sum(m, R(0)); chk(z); zs.append(z)
    seps.append(least([c[k]-y for k in range(N)]))
    row = [(g[j]+dot([m[k] for k in range(j+1, N)], [A[k][j] for k in range(j+1, N)]))/z for j in range(N)]
    A.append(row); c.append(y); rows.append((o, list(nu[:o+1]), [-t for t in m]+[z]))
    rs = sum(row, R(0))-y; rowsum[0] = biggest([rowsum[0], rs])
    if mode == 'exact' and not rs.has0(): raise ArithmeticError('row sum')
DU = json.load(open(sys.argv[2])); K = 13
for h, y, f in DU['stages']: add(h, loadx(y), [loadx(t) for t in f])
print('ten stages added: smallest |z| %s, largest |z| %s; smallest distance of a new node to all earlier nodes %s' % (small(least(zs)), small(biggest(zs)), small(least(seps))), flush=True)
marks = [loadx(t) for t in DU['marks4']]
for x in marks: add(K+1, x, pows(x, K+1), evaluation=True)
# fifth mark: U(13) = <u>, (J u)(x5) = 0
T = avail(K); assert len(T) == K, len(T); Mt = [[f[d] for d in range(K+1)] for f, r in T]; cols = [list(t) for t in zip(*Mt)]; I = pick(cols, K); fr = [d for d in range(K+1) if d not in I]; assert len(fr) == 1
w = solve1([[r[d] for d in I] for r in Mt], [-r[fr[0]] for r in Mt]); u = [R(0)]*(K+1); u[fr[0]] = R(1)
for d, t in zip(I, w): u[d] = t
Ju = J(u); quiet = lambda *a, **k: None
x5c = newton(lambda v: [ev(Ju, v[0])], [R('0.0956675289995196358588408598305')], 8, log=quiet)
x5 = krawczyk(lambda v: [ev(Ju, v[0])], x5c, '1e-300')[0]
print('fifth mark (simple root of J u, Krawczyk in one variable): %s, radius %s; u(x5) = %s (nonzero)' % (x5.str(35), small(x5.rad()), ev(u, x5).str(8)), flush=True)
add(K+1, x5, pows(x5, K+1), evaluation=True); marks.append(x5)
assert len(c) == 47 and len(avail(K)) == K+1
PB = [combo(K, unit(d, K+1)) for d in range(K+1)]
print('largest row-sum defect of the new stages (0 in exact mode; in decimal mode it measures the error of the decimal seed): %s' % small(rowsum[0]))
print('47 stages; all combinations consistent: largest residual %s (0 by the certificate); dense rows B_0..B_13 from 14 independent rows of order >= 13' % small(worst[0]))
print('largest radius: tableau %s, dense rows %s, marks %s; max|a| %s' % (small(biggest([t.rad() for r in A for t in r])), small(biggest([t.rad() for r in PB for t in r])), small(biggest([t.rad() for t in marks])), small(biggest([t for r in A for t in r]))))
nodes = c[n:]; print('nodes of the 15 new stages:', [t.str(8, radius=False) for t in nodes])
eqn = [(i+1, j+1) for i in range(len(c)) for j in range(i) if (c[i]-c[j]).has0()]; print('pairs of stages whose nodes are not certified distinct:', eqn)
def enc(t):
    """(decimal string of the midpoint, radius) such that [string +- radius] contains the ball t: the radius covers the rounding of the printed
    midpoint and is rounded up before printing"""
    s = t.mid().str(700, False); e = (abs(R(s)-t.mid())+t.rad()).mag()*R('1.001'); return [s, e.mag().str(5, False)]
json.dump({'mode': mode, 'A': [[enc(t) for t in r] for r in A], 'B': [[enc(t) for t in r] for r in PB], 'ratios': [enc(t) for t in marks],
           'mark_stages': [0, n0]+list(range(42, 47)), 'K': K}, open(sys.argv[3], 'w'))
print('written', sys.argv[3], '%.0f s' % (time.time()-t0))
