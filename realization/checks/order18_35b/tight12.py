"""tight12.py FILE...  [N]: the argument of order18_35/NOTES.md, 2.1, 2.3, 2.4 (both ends, count an equality), tested on existing methods of order 12 with 19 stages, where 19 = dim E_6 + dim hat-F_5 is also an equality.
Analogs (q = 6 instead of 9):  e_19 in E_6 with polynomial const*K, K = tL, L of degree 5 orthogonal to P_4 for t(1-t);  dim T_5(s) = dim E_5-s+#(pivots of F'_6 that are > 19-s) for s <= 18;
the last nonzero T_5(s) consists of rows of the other end orthogonal to F'_6, and row(t^k) = int h0 (1-t)^k dt, 1 <= k <= 6."""
import sys, numpy as np
import ends35 as X
from mpmath import mpf, mp
def spaces(A, c, eta, K):
    n = len(c); one = np.array([mpf(1)]+[mpf(0)]*(X.DEG-1), object); E = [np.concatenate([eta, one])]; out = {}
    for k in range(1, K+1):
        G = X.ech(E+[np.concatenate([A.dot(v[:n]), X.J(v[n:])]) for v in E]+[np.concatenate([c*v[:n], X.T(v[n:])]) for v in E], list(range(n, n+k+1))+list(range(n))); E = [v for _, v in G]; out[k] = (E, [v for i, v in G if i < n])
    return out
for fn in sys.argv[1:]:
    X.acc[:] = [mpf(1)]; X.rej[:] = [mpf(0)]; n, A, b = X.read(fn); one = np.array([mpf(1)]*n, object); c = A.dot(one); h = X.amax(b.dot(A)-b*(1-c)); ends = [(A, c, one), (A.T[::-1, ::-1], (1-c)[::-1], b[::-1])]; S = [spaces(*e, 6) for e in ends]
    for i in (0, 1):
        E, F = S[i], S[1-i]; e5 = X.ech(E[5][0], range(n)); pv = [j+1 for j, _ in X.ech(F[6][1], range(n))]; dims = [sum(1 for j, _ in e5 if j+1 > s) for s in range(1, n)]; form = [len(E[5][0])-s+sum(q > n-s for q in pv) for s in range(1, n)]
        s = max(s for s in range(1, n) if dims[s-1]); T = [v for j, v in e5 if j+1 > s]; c2, eta2 = ends[1-i][1], ends[1-i][2]; res = mpf(0); orth = mpf(0)
        for v in T:
            row = v[:n][::-1]; f = v[n:]; orth = max([orth]+[abs(row.dot(w[:n]))/(X.amax(row)*X.amax(w[:n])) for w in F[6][1]])
            for k in range(1, 7):
                I = mp.fsum(f[a]*mp.beta(a+1, k+1) for a in range(X.DEG)); val = row.dot(c2**k*eta2); res = max(res, abs(val-I)/X.amax(f))
        e6 = [v for j, v in X.ech(E[6][0], range(n)) if j == n-1]; Kp = e6[0][n:] if e6 else None
        if Kp is not None: Kp = Kp/Kp[1]; kk = max(abs(mp.fsum(Kp[a]*(mp.beta(a+k+1, 2)) for a in range(1, 7))) for k in range(0, 5))     # int K (1-t) t^k = 0, k = 0..4
        print(fn.split('/')[-1], 'end', 'LR'[i], 'n =', n, ' dim E_6+dim hat-F_5 =', len(E[6][0])+len(F[5][1]), ' 1e%d' % X.L10(h), ' dim T_5(s) = formula for all s:', dims == form, dims[7:13], ' last T_5: s =', s, 'dim', len(T), ' orthogonal to F_6 of the other end: 1e%d' % X.L10(orth), ' moments: 1e%d' % X.L10(res), ' e_n in E_6:', bool(e6), ' int K(1-t)t^k: 1e%d' % X.L10(kk) if e6 else '', ' gap 1e%d / 1e%d' % (X.L10(min(X.acc)), X.L10(max(X.rej))))
