"""High-precision check on a random sample of rooted trees (all orders 1..P+1), fixed-point integers.
Usage: python3 treesample.py FILE S P NSAMPLE_PER_ORDER DIGITS"""
import sys, numpy as np, random
from fractions import Fraction
f, S, P, NS, D = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
SC = 10**D
def fx(s):
    q = Fraction(s); return (q.numerator*SC)//q.denominator
A = [[0]*S for _ in range(S)]; b = [0]*S
for l in open(f):
    w = l.split()
    if not w or w[0].startswith('#'): continue
    if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = fx(w[3])
    elif w[0] == 'b': b[int(w[1])-1] = fx(w[2])
# generate decomposition (s,u) for all trees through P+1 (ids only)
start = {1: 0}; cnt = {1: 1}; last = [np.array([-1])]; S_ = [np.array([-1])]; U_ = [np.array([-1])]; total = 1
for n in range(2, P+2):
    Ss, Us, Ls = [], [], []
    for m in range(1, n):
        uid = start[n-m] + np.arange(cnt[n-m]); ls = last[m-1]
        for i in range(cnt[m]):
            sel = uid[uid >= ls[i]]
            Ss.append(np.full(len(sel), start[m]+i)); Us.append(sel); Ls.append(sel)
    Ss = np.concatenate(Ss); Us = np.concatenate(Us); Ls = np.concatenate(Ls)
    start[n] = total; cnt[n] = len(Ss); total += len(Ss)
    S_.append(Ss); U_.append(Us); last.append(Ls)
order_of = lambda tid: max(k for k in start if start[k] <= tid)
memo_phi, memo_aphi, memo_g = {}, {}, {}
def phi(t):
    if t in memo_phi: return memo_phi[t]
    if t == 0: v = [SC]*S; g = 1
    else:
        n = order_of(t); k = t-start[n]; s = int(S_[n-1][k]); u = int(U_[n-1][k])
        ps = phi(s); au = aphi(u); m = order_of(s)
        v = [(x*y)//SC for x, y in zip(ps, au)]; g = n*memo_g[s]//m*memo_g[u]
    memo_phi[t] = v; memo_g[t] = g; return v
def aphi(t):
    if t in memo_aphi: return memo_aphi[t]
    v = phi(t); r = [sum(A[i][j]*v[j] for j in range(i))//SC for i in range(S)]
    memo_aphi[t] = r; return r
sys.setrecursionlimit(10000); random.seed(1)
for n in range(1, P+2):
    ids = list(range(start[n], start[n]+cnt[n])); smp = ids if len(ids) <= NS else random.sample(ids, NS)
    worst = 0
    for t in smp:
        v = phi(t); val = sum(x*y for x, y in zip(b, v))//SC
        worst = max(worst, abs(Fraction(val, SC) - Fraction(1, memo_g[t])))
    print(f'order {n}: {len(smp)} of {cnt[n]} trees, max |b.Phi - 1/gamma| = {float(worst):.2e}', flush=True)
