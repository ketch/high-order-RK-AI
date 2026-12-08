"""Counts for methods joined by Theorem E: total = X1(K) + K + R0(e), p = K+e+3, e <= K+1 (NOTES.md, Section 5).
Seed of even order q with M(q) stages and its endpoint: u_j = 2j-1-q for q/2 < j <= q. Levels q/2+2, ..., k need 1, 2, ..., r-1 stages, r = k-q/2
(a stage of order j needs u_j >= 2u_{j-1}+1); then r functionals are missing at the top level k. w of them are supplied by the marks or the chain,
the others by r-w more stages:  M(q) + 1 + r(r-1)/2 + (r-w).
First part: w <= (K-2)/2 (double zeros), q >= K+1. Second part: w <= e/2 (assumed, not proved: see NOTES.md), q >= e.
loose: in the second part w <= r-1 (one stage more than the tight count).
layers: the layers of BUILD (table.log), with the last r_k = min{r: r(r+1)/2 >= k} functionals supplied by marks or chain: D(K+1)-r_K, N(e)-r_e. Not tried.
python3 counts.py [pmax]"""
import sys, re, os
def T(m): return m*(m+1)//2
def best(M, k, wmax, first, loose):
    out = []
    for q in M:
        if q % 2 or q < (k+1 if first else k) or q > 2*k-2: continue
        r = k-q//2; w = min(r-(1 if loose else 0), wmax)
        if w < 1: continue
        out.append((M[q]+1+T(r-1)+r-w, "q%d w%d" % (q, w)))
    return min(out) if out else None
def rk(k): return next(r for r in range(1, 99) if T(r) >= k)
L = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../nonlinear/build/table.log')).read()
D = eval(re.search(r"D\(n\): (\{.*?\})", L).group(1)); N = eval(re.search(r"N\(k\): (\{.*?\})", L).group(1)); B = {int(a): int(b) for a, b in re.findall(r"^\| (\d+) \| \d+ \| (\d+)", L, re.M)}
def run(loose, layers, pm, M0={4: 4, 6: 7, 8: 11, 10: 15, 12: 19, 14: 25, 16: 31}):
    M = dict(M0); R = {}
    for p in range(17, pm+1):
        C = []
        for K in range(6, p):
            e = p-3-K
            if e < 4 or e > K+1: continue
            a = [x for x in [best(M, K, (K-2)//2, True, False), (D[K+1]-rk(K), "layers") if layers else None] if x]
            b = [x for x in [best(M, e, e//2, False, loose), (N[e]-rk(e), "layers") if layers else None] if x]
            if a and b: a, b = min(a), min(b); C.append((a[0]+K+b[0], K, e, a, b))
        R[p] = min(C)
        if p % 2 == 0 and p not in M: M[p] = R[p][0]
    return R
if __name__ == '__main__':
    pm = int(sys.argv[1]) if len(sys.argv) > 1 else 40; t = run(False, False, pm); l = run(True, False, pm); h = run(False, True, pm)
    print("p | tight | loose | tight with layers | BUILD [M] | (2/3)p^1.5+4p | tight: K, e, X1, R0 | with layers: K, e, X1, R0")
    for p in t: print(p, "|", t[p][0], "|", l[p][0], "|", h[p][0], "|", B.get(p), "| %.0f" % (2/3*p**1.5+4*p), "|", *t[p][1:], "|", *h[p][1:])
