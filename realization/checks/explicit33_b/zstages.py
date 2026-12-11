"""Are the "tiny z" stages of the first part genuine stages? (checker B, realization/explicit33, item 3(c))
Usage: python3 zstages.py FILE STAGES NODES_JSON FOCUS REMOVE SEED
FILE: tableau; NODES_JSON: the first-part file (k16T1.json / k16T2.json) whose 21 new stages are identified with tableau stages
41..61 by their nodes (c_s / c_40, where stage 40 is the endpoint of the seed, node 1 in first-part time);
FOCUS: comma-separated tableau stages to report in detail; REMOVE: comma-separated stages for the removal test.
For every stage s (own code):
 - node c_s, distance to the nearest other node, and for the focus stages the largest row difference to stages with nodes
   closer than 0.01 (a nearly duplicate stage would have nearly the same row);
 - row size max_j |a_sj| and sum_j |a_sj| (cancellation in the stage value), column use max(|b_s|, max_k |a_ks|);
 - rho_s = max_k |a_s A^(k-1) 1 - c_s^k/k!|^(1/k), k = 1..KLIN: growth of the stage-error coefficients for linear constant
   problems y' = lambda y (the stage value deviates strongly from y(t + c_s h) once |h lambda| rho_s is about 1);
 - removal test: delete stage s (column s of A and b_s set to 0; nodes recomputed as row sums) and run a forest test
   (generic forests as in forest_random.py, own copy below) through order NREM: a stage that is nearly unused would leave the
   order conditions almost satisfied after removal.
Numerical [N]."""
import sys, json, random
from mpmath import mp, mpf, fdot, nstr, factorial
FILE, n, NJ = sys.argv[1], int(sys.argv[2]), sys.argv[3]
FOCUS = [int(x) for x in sys.argv[4].split(',')]; REMOVE = [int(x) for x in sys.argv[5].split(',')]; SEED = int(sys.argv[6])
mp.dps = 150; KLIN = 60; NREM = 10
Ad = [dict() for _ in range(n)]; b = [mpf(0)]*n
for l in open(FILE):
    w = l.split()
    if not w or w[0][0] == '#': continue
    if w[0] == 'a': i, j = int(w[1]) - 1, int(w[2]) - 1; assert 0 <= j < i < n; Ad[i][j] = mpf(w[3])
    else: b[int(w[1]) - 1] = mpf(w[2])
c = [mp.fsum(r.values()) for r in Ad]
D = json.load(open(NJ)); nodes = [mpf(s[1]) for s in D['stages']]; ords = [s[0] for s in D['stages']]
scale = c[39]
print('file', FILE.split('/')[-1], '; first part', NJ.split('/')[-1], '; c_40 =', nstr(scale, 12), '(endpoint of the seed)')
dev = max(abs(c[40 + i] / scale - nodes[i]) for i in range(len(nodes)))
print('new first-part stages 1..%d = tableau stages 41..%d: largest |c_s/c_40 - node| = %s' % (len(nodes), 40 + len(nodes), nstr(dev, 3)))
assert dev < mpf(10)**-8, 'stage identification failed'
rowmax = [max([abs(x) for x in r.values()] or [mpf(0)]) for r in Ad]; rowl1 = [mp.fsum(abs(x) for x in r.values()) for r in Ad]
colmax = [max([abs(b[s])] + [abs(Ad[k].get(s, 0)) for k in range(s + 1, n)]) for s in range(n)]
gap = [min(abs(c[s] - c[k]) for k in range(n) if k != s) for s in range(n)]
# linear series: a_s A^(k-1) 1
V = [mpf(1)]*n; rho = [mpf(0)]*n
for k in range(1, KLIN + 1):
    V = [mp.fsum(a*V[j] for j, a in Ad[i].items()) for i in range(n)]       # V = A^k 1 (component i: a_i A^(k-1) 1)
    for s in range(n):
        d = abs(V[s] - c[s]**k / factorial(k))
        if d > 0: rho[s] = max(rho[s], d**(mpf(1)/k))
def line(s):
    lab = ''
    if 41 <= s + 1 <= 40 + len(nodes): lab = ' (new first-part stage %d, order %d)' % (s - 39, ords[s - 40])
    return ('stage %3d%s: c = %s, nearest node %s, max|a_sj| %s, sum|a_sj| %s, column use %s, rho %s'
            % (s + 1, lab, nstr(c[s], 6), nstr(gap[s], 2), nstr(rowmax[s], 3), nstr(rowl1[s], 3), nstr(colmax[s], 3), nstr(rho[s], 3)))
print('\nfocus stages:')
for s in FOCUS:
    print(line(s - 1))
    near = [k for k in range(n) if k != s - 1 and abs(c[k] - c[s - 1]) < 0.01]
    for k in near:
        dr = max(abs(Ad[s - 1].get(j, 0) - Ad[k].get(j, 0)) for j in range(n))
        print('     stage %d has node %s (distance %s); largest row difference %s' % (k + 1, nstr(c[k], 6), nstr(abs(c[k] - c[s - 1]), 2), nstr(dr, 3)))
def quant(name, vals):
    v = sorted(vals); q = lambda x: nstr(v[min(len(v) - 1, int(x*len(v)))], 2)
    print('  %-16s min %s, 10%% %s, median %s, 90%% %s, max %s' % (name, q(0), q(.1), q(.5), q(.9), q(1)))
for name, rng in (('all 122 stages', range(n)), ('stages 41-61', range(40, 61)), ('stages 62-122', range(61, n))):
    print('\nsummary over %s:' % name)
    quant('nearest node', [gap[s] for s in rng]); quant('max|a_sj|', [rowmax[s] for s in rng]); quant('sum|a_sj|', [rowl1[s] for s in rng])
    quant('column use', [colmax[s] for s in rng]); quant('rho', [rho[s] for s in rng])
print('\nall stages:'); [print('  ' + line(s)) for s in range(n)]

def forest(Arows, bb, p, seed, dps=50):
    """largest relative defect at orders 1..p+1 (forests with 0..p vertices); own copy of the method of forest_random.py"""
    with mp.workdps(dps):
        rnd = random.Random(seed); A = [(list(r.keys()), list(r.values())) for r in Arows]
        R = lambda: mpf(rnd.randrange(-10**9, 10**9))/10**9
        def comb(S):
            L = rnd.sample(S, min(3, len(S))); cs = [R() for _ in L]; return [fdot(cs, x) for x in zip(*L)]
        M = n + 8; F = [[[mpf(1)]*(n + 1)]]; T = [None]; out = []
        for k in range(p + 1):
            worst = mpf(0)
            for v in F[k]:
                s = [x*y for x, y in zip(bb, v)]; size = max(max(abs(x) for x in s), abs(v[n]), mpf(10)**-200)
                worst = max(worst, abs((k + 1)*mp.fsum(s) - v[n])/size)
            out.append(worst)
            if k == p: break
            T.append([[fdot(a, [v[j] for j in J]) for J, a in A] + [v[n]/(k + 1)] for v in F[k]])
            G = []
            for _ in range(M):
                g = [mpf(0)]*(n + 1)
                for i in range(1, k + 2):
                    t, u, cc = comb(T[i]), comb(F[k + 1 - i]), R(); g = [x + cc*y*z for x, y, z in zip(g, t, u)]
                m = max(abs(x) for x in g); G.append([x/m for x in g])
            F.append(G)
        return out
print('\nremoval test: forest defects at orders 1..%d after deleting one stage (column of A and b entry set to 0)' % (NREM + 1))
base = forest(Ad, b, NREM, SEED)
print('  none (the method itself):', ' '.join(nstr(x, 2) for x in base))
for s in REMOVE:
    A2 = [{j: x for j, x in r.items() if j != s - 1} for r in Ad]; b2 = list(b); b2[s - 1] = mpf(0)
    out = forest(A2, b2, NREM, SEED)
    first = next((k + 1 for k, x in enumerate(out) if x > mpf(10)**-20), None)
    print('  stage %3d removed: first order with defect > 1e-20: %s; defects %s' % (s, first, ' '.join(nstr(x, 2) for x in out)), flush=True)
