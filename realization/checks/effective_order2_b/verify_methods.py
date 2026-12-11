"""Check effective order 9 (and failure at 10) of method files; D(1), c_s = 1, nodes; beta in H_7;
g = beta^-1 satisfies g*alpha = e*g through order 9.   usage: python3 verify_methods.py listfile methoddir"""
import sys, time
import mpmath as mp
from effo import *

mp.mp.dps = 100
P = 9
lst = [l.split()[0] for l in open(sys.argv[1]) if l.strip()]
mdir = sys.argv[2]
t0 = time.time()
SOL = {False: Solver(P + 1, cat=False), True: Solver(P + 1, cat=True)}
print('solvers built in %.1f s; trees through 10: full %d, caterpillars %d' %
      (time.time() - t0, len(SOL[False].trees), len(SOL[True].trees)), flush=True)
print('T_n:', [len(SOL[False].by[n]) for n in range(1, 11)], ' caterpillars:', [len(SOL[True].by[n]) for n in range(1, 11)])

def fmt(x):
    return mp.nstr(x, 3)

for name in lst:
    cat = 'cat' in name.split('_')[3]
    A, b, fbeta = read_method(mdir + '/' + name, mp.mp.dps)
    s = len(b)
    sv = SOL[cat]
    alpha, Phi = rk_character(A, b, sv.trees)
    beta, res = sv.solve(alpha, P + 1)
    okP = max(res[n][0] for n in range(1, P + 1))
    fail = res[P + 1][1]
    # classical order on the tree set
    e = exact_flow(sv.trees)
    cls = 0
    for n in range(1, P + 2):
        if max(abs(gamma(t) * (alpha[t] - e[t])) for t in sv.by[n]) < mp.mpf(10) ** -40:
            cls = n
        else:
            break
    c = [mp.fsum(A[i]) for i in range(s)]
    bA = [mp.fsum(b[i] * A[i][j] for i in range(s)) for j in range(s)]
    d1 = max(abs(bA[j] - b[j] * (1 - c[j])) for j in range(s))
    sumb = mp.fsum(b) - 1
    gaps = sorted(((abs(c[i] - c[j]), i + 1, j + 1) for i in range(s) for j in range(i)), key=lambda x: x[0])
    g0 = gaps[0]
    rowdiff = max(abs(A[g0[1] - 1][k] - A[g0[2] - 1][k]) for k in range(s))
    maxcoef = max(max(abs(x) for r in A for x in r), max(abs(x) for x in b))
    minb = min(abs(x) for x in b)
    # beta vs file (orders 2..P-1)
    bd = mp.mpf(0); nb = 0
    for t, v in fbeta.items():
        if 2 <= order(t) <= P - 1:
            bd = max(bd, abs(beta[t] - v)); nb += 1
    # Theorem 3: beta in H_{P-2}; delta_alpha
    vs = [v for n in range(1, P - 1) for v in sv.by[n]]  # |v| <= P-2
    dvs = [v for v in vs if canon(v + ((),)) in alpha and canon((v,)) in alpha]
    dbeta = max(abs(delta(beta, v)) for v in dvs)
    dalpha = max(abs(delta(alpha, v)) for v in dvs)
    # g-form: g = beta^-1 with beta truncated to orders <= P-1
    bt = {t: (beta[t] if order(t) <= P - 1 else mp.mpf(0)) for t in sv.trees}
    g = character_inverse(bt, [t for t in sv.trees if order(t) <= P])
    for t in sv.trees:
        if order(t) > P:
            g[t] = mp.mpf(0)
    dg = max(abs(delta(g, v)) for v in dvs)
    gres = max(abs(gamma(t) * (product(g, alpha, t) - product(e, g, t))) for t in sv.trees if order(t) <= P)
    print('%-38s s=%2d %s | eff<=9: %s | ord10 (rows outside S, %d of %d): %s | min-over-orders10 all: %s | class %d | '
          'sum b-1 %s | D1 %s | c_s-1 %s | maxcoef %s | min|b| %s | beta-file %s (%d) | dbeta(H7) %s dalpha %s dg %s | g*a-e*g %s'
          % (name, s, 'cat ' if cat else 'full', fmt(okP), res[P + 1][3], res[P + 1][2], fmt(fail), fmt(res[P + 1][0]),
             cls, fmt(sumb), fmt(d1), fmt(c[-1] - 1), fmt(maxcoef), fmt(minb), fmt(bd), nb, fmt(dbeta), fmt(dalpha),
             fmt(dg), fmt(gres)), flush=True)
    print('   nodes', [mp.nstr(x, 6) for x in c], 'min gap %s (stages %d,%d), rows differ by %s; per-order eff:'
          % (fmt(g0[0]), g0[2], g0[1], fmt(rowdiff)), ' '.join(fmt(res[n][0]) for n in range(1, P + 2)), flush=True)
    if cat:
        # full-tree effective order of a linear-problem method
        sf = SOL[False]
        af, _ = rk_character(A, b, sf.trees)
        _, rf = sf.solve(af, P)
        print('   full trees: per-order max|gamma R|:', ' '.join(fmt(rf[n][0]) for n in range(1, P + 1)), flush=True)
print('done in %.1f s' % (time.time() - t0))
