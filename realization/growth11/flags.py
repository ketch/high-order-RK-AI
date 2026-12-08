"""flags.py P M r [LIST]   Test of NOTES.md, Section 5 (modulo a prime P > M+r+1).
Z = <G_0..G_M, s^1..s^r>, W = kernel of l in W+ = <G_0..G_(M-1), s^1..s^r>;  A: G_i -> G_(i+1), s^l -> s^(l-1), s^1 -> 0;  C: G_i -> G_i+(be-i)G_(i+1), s^l -> l s^(l-1).
An entry of the rows at a stage is a functional e on Z with e(wC) = c e(w) on W (c the node) and e(wA) in the span of the entries at later stages. Starting from nothing,
all such e are added (nodes in F_P). The flag exists iff all of Z* is reached. 'top' = number of entries that are independent on W (the first ones; stages that are not alpha).
l runs through: the family (ta-i)l_i = ka l_(i-1) with every start, with l(s^1) in {0,1}; all l with at most two nonzero coordinates; and NR random l.
For r >= 1 only l with l(s^1) != 0 is allowed (A is injective on W)."""
import sys, random, collections
P, M, r = map(int, sys.argv[1:4]); NR = int(sys.argv[4]) if len(sys.argv) > 4 else 300; random.seed(1)
n = M + 1 + r; N = n - 1                                  # coordinates of Z: G_0..G_M, s^1..s^r ; of W+: all but G_M
idx = [i for i in range(n) if i != M]; inv = lambda a: pow(a, P - 2, P)
def elim(rows, v=None):
    out = []
    for w in rows:
        w = list(w)
        for p, u in out:
            if w[p]: f = w[p]; w = [(a - f*b) % P for a, b in zip(w, u)]
        p = next((i for i, a in enumerate(w) if a), None)
        if p is not None: f = inv(w[p]); out.append((p, [a*f % P for a in w]))
    return out
def red(E, w):
    w = list(w)
    for p, u in E:
        if w[p]: f = w[p]; w = [(a - f*b) % P for a, b in zip(w, u)]
    return w
def null(rows, m):                                        # all x in F_P^m with rows.x = 0
    E = elim(rows)
    for i in range(len(E)):
        for j in range(i):
            f = E[j][1][E[i][0]]
            if f: E[j] = (E[j][0], [(a - f*b) % P for a, b in zip(E[j][1], E[i][1])])
    pv = {p: u for p, u in E}; res = []
    for q in range(m):
        if q in pv: continue
        x = [0]*m; x[q] = 1
        for p, u in pv.items(): x[p] = -u[q] % P
        res.append(x)
    return res
def ops(be):
    A, C = {}, {}
    for i in range(M): A[i] = {i + 1: 1}; C[i] = {i: 1, i + 1: (be - i) % P}
    for l in range(1, r + 1): j = M + l; A[j] = {j - 1: 1} if l > 1 else {}; C[j] = {j - 1: l % P} if l > 1 else {}
    return A, C
def run(be, l):
    A, C = ops(be); W = null([[l[i] for i in idx]], N); W = [{idx[k]: a for k, a in enumerate(w) if a} for w in W]
    app = lambda w, B: [sum(a*B[i].get(j, 0) for i, a in w.items()) % P for j in range(n)]
    WA = [app(w, A) for w in W]; WC = [app(w, C) for w in W]; Wv = [[w.get(j, 0) for j in range(n)] for w in W]
    S = {}
    for c in range(P):
        s = null([[(a - c*b) % P for a, b in zip(u, v)] for u, v in zip(WC, Wv)], n)
        if s: S[c] = s
    dot = lambda R, e: [sum(a*b for a, b in zip(u, e) if a and b) % P for u in R]
    Es, EW, nodes = [], [], []; top = None; ch = True
    while ch:
        ch = False
        for c, s in S.items():
            # combinations of s whose A-image lies in EW: eliminate jointly
            rows = [red(EW, dot(WA, e)) + e for e in s]; m = len(W)
            for p, u in elim(rows):
                if p >= m:
                    e = u[m:]; q = red(Es, e)
                    if any(q):
                        Es = elim([x for _, x in Es] + [e]); EW2 = elim([x for _, x in EW] + [dot(Wv, e)])
                        nodes.append(c); ch = True; EW = EW2
    return len(Es), len(EW), nodes
hist = collections.Counter(); best = (0,)
def fam():
    for ta in range(P):
        for ka in range(1, P):
            for i0 in range(M):
                l = [0]*M; l[i0] = 1
                if i0 and ta != i0: continue
                ok = True
                for i in range(i0 + 1, M):
                    if (ta - i) % P == 0: ok = False; break
                    l[i] = ka*l[i-1]*inv((ta - i) % P) % P
                if ok: yield l
    for i in range(M):
        l = [0]*M; l[i] = 1; yield l
        for j in range(i + 1, M):
            for a in range(1, P): l2 = l[:]; l2[j] = a; yield l2
    if r: yield [0]*M
    for _ in range(NR): yield [random.randrange(P) for _ in range(M)]
bes = range(P) if len(sys.argv) < 6 else [int(sys.argv[5]) % P]
for be in bes:
    for g in fam():
        l = g + [0] + ([1] + [0]*(r - 1) if r else [])
        if not any(l): continue
        z, t, nd = run(be, l); hist[(z, t)] += 1
        if (z, t) > best: best = (z, t); ex = (be, l, nd)
print('P=%d M=%d r=%d rows=%d: largest number of entries %d of %d, on W %d of %d; example be, l, nodes = %s' % (P, M, r, n, best[0], n, best[1], N - 1, ex)); print('   (entries reached, independent on W): cases', dict(sorted(hist.items())[-4:]))
