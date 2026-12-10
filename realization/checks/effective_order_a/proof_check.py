import random, glob
from effv import *
mp.dps = 60
random.seed(7)
P = 7
trs = all_trees(P+1)          # need order 8 for delta at |v|=7? use |v|<=P-1 to stay inside
def sdict(a, b_, ts): return {t: star(a, b_, t) for t in ts}
def inv(chi, ts):
    r = {}
    for t in ts: r[t] = -chi[t] - sum(prod_forest(chi, Pp)*r[R] for Pp, R in proper_cuts(t))
    return r
def delta(chi, v): return chi[(v,)] + chi[tuple(sorted(v+((),)))] - chi[()]*chi[v]
def rndchar(inH=False, zero_dot=False):
    ch = {}
    for t in trs:
        ch[t] = mpf(random.uniform(-1, 1))
    if zero_dot: ch[()] = mpf(0)
    if inH:  # force delta(v)=0 for all v: chi([v]) = chi(.)chi(v) - chi(v o .)  (solve in order of tree size)
        for n in range(1, P):
            for v in trees_of(n):
                if n == 1: ch[(v,)] = ch[()]**2/2
                else: ch[(v,)] = ch[()]*ch[v] - ch[tuple(sorted(v+((),)))]
    return ch
Vs = [v for v in trs if order(v) <= P-1]
# Lemma 1
chi, psi = rndchar(), rndchar()
cp = sdict(chi, psi, trs)
worst = 0
for v in Vs:
    lhs = delta(cp, v)
    rhs = delta(chi, v) + sum(prod_forest(chi, Pc)*delta(psi, R) for Pc, R in trunks(v))   # includes empty cut (Pc=())
    worst = max(worst, abs(lhs-rhs))
print("Lemma 1: max |lhs-rhs| over %d trees |v|<=%d : %s" % (len(Vs), P-1, mp.nstr(worst, 3)))
# Corollary 2
chiH, psiH = rndchar(True), rndchar(True)
print("random chi in H, max |delta|:", mp.nstr(max(abs(delta(chiH, v)) for v in Vs), 3))
pr = sdict(chiH, psiH, trs)
print("product in H, max |delta|:", mp.nstr(max(abs(delta(pr, v)) for v in Vs), 3))
iv = inv(chiH, trs)
print("inverse in H, max |delta|:", mp.nstr(max(abs(delta(iv, v)) for v in Vs), 3), " (check chi*chi^-1=1:", mp.nstr(max(abs(star(chiH, iv, t)) for t in trs), 3), ")")
e = {t: mpf(1)/gamma(t) for t in trs}
print("e in H, max |delta|:", mp.nstr(max(abs(delta(e, v)) for v in Vs), 3))
# Theorem 3 with random beta in H (beta(.)=0): alpha = beta*e*beta^-1
for zero in (True,):
    be = rndchar(True, zero_dot=True)
    # beta(.)=0 and delta(.)=0 => beta([.])=0
    al = sdict(sdict(be, e, trs), inv(be, trs), trs)
    print("beta in H: alpha=beta e beta^-1; alpha(.)=%s; max|delta_alpha| (|v|<=%d): %s" % (mp.nstr(al[()],3), P-1, mp.nstr(max(abs(delta(al, v)) for v in Vs), 3)))
# generic beta (not in H): count violated defects of alpha for |v|<=5 (17 relations)
bg = rndchar(False, True)
al = sdict(sdict(bg, e, trs), inv(bg, trs), trs)
V5 = [v for v in trs if order(v) <= 5]
print("generic beta(.)=0: violated defect relations of alpha, |v|<=5: %d of %d" % (sum(1 for v in V5 if abs(delta(al, v)) > 1e-20), len(V5)))
# generic beta: delta_alpha=0 on |v|<=p-1 would force beta in H_{p-2}; here check beta defects
# methods: D(1), delta_alpha, delta_beta, d vector and span of stage vectors
M = '../../effective_order/methods/'
def stage_rank(A, b, m):
    s = len(b); one = [mpf(1)]*s
    Phi = {}; APhi = {}; vecs = []
    for t in all_trees(m):
        v = list(one)
        for c in t:
            w = APhi[c]; v = [v[i]*w[i] for i in range(s)]
        Phi[t] = v; APhi[t] = [sum(A[i][j]*v[j] for j in range(s)) for i in range(s)]
        vecs.append(v)
    import numpy as np
    S = np.array([[float(x) for x in v] for v in vecs])
    sv = np.linalg.svd(S, compute_uv=False)
    return int((sv > 1e-9*sv[0]).sum())
import numpy as np
print("method: p s | max|delta_alpha| (|v|<=p-1) | max|delta_beta| (|v|<=p-2) | |d|_max | rank span Phi(|v|<=p-1) / s")
for fn, p in [('s6_p6_eff_p6test_%d.txt' % k, 6) for k in range(1, 9)] + [('s8_p7_eff_p7s8A_1.txt', 7), ('s10_p8_eff_vp_p8s10F_4.txt', 8), ('s11_p8_eff_p8s11C_10.txt', 8), ('s12_p9_eff_p9s12G_4.txt', 9)]:
    A, b = load(M+fn); s = len(b)
    tt = all_trees(p+1)
    al = weights(A, b, tt)
    beta, res = solve_beta(al, p)
    for t in tt:
        beta.setdefault(t, mpf(0))
    da = max(abs(delta(al, v)) for v in tt if order(v) <= p-1)
    db = max(abs(delta(beta, v)) for v in tt if order(v) <= p-2)
    c = [sum(A[i][j] for j in range(s)) for i in range(s)]
    d = [sum(b[i]*A[i][j] for i in range(s)) + b[j]*c[j] - b[j] for j in range(s)]
    print("%s %d %d | %s | %s | %s | %d/%d" % (fn, p, s, mp.nstr(da, 2), mp.nstr(db, 2), mp.nstr(max(abs(x) for x in d), 2), stage_rank(A, b, p-1), s))
