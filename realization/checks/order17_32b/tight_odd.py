"""tight_odd.py p TOLEXP FILE...   [N]: the parts of order17_32/NOTES.md that use both ends (2.1, 2.2, 2.4, 2.5), tested on existing methods of odd order p = 2q+1 for which the same count is an equality:
n = dim E_q+1+dim hat-F_q  (q = 5: order 11, 17 stages;  q = 6: order 13, 22 stages;  in the notes q = 8, n = 32).
Analogs: e = e_n not in E_q, Ann(hat-F_q) = E_q+<e>;  Pi = polynomials of degree <= q+1 whose column is in F_(q+1): contained in <tS>, deg S = q, S orthogonal to P_(q-1) for the weight t;
dim T_q(s) = dim E_q-s+#(pivots of F'_q > n-s);  if dim hat-F_(q+1) = n-dim E_(q-1)-1:  dim T_(q-1)(s) = dim E_(q-1)-s+#(pivots of F'_(q+1) > n-s), s <= n-1;
every column of T_(q-1)(s) is a row of the other end, orthogonal to F'_(q+1), with row(t^k) = int h0 (1-t)^k, k = 1..q+1.
If dim hat-F_(q+1) is smaller than that, the second formula is only an inequality >= (printed)."""
import sys, numpy as np, ends17 as Y
from mpmath import mp, mpf
X = Y.X; amax, ech, null, L10, DEG = X.amax, X.ech, X.null, X.L10, X.DEG; p = int(sys.argv[1]); q = (p-1)//2; X.TOL = mpf(10)**-int(sys.argv[2]); S = [mpf(int(a.p))/int(a.q) for a in Y.jacobi(q)]
for fn in sys.argv[3:]:
    n, A, b = X.read(fn); one = np.array([mpf(1)]*n, object); c = A.dot(one); X.acc[:] = [mpf(1)]; X.rej[:] = [mpf(0)]; h = amax(b.dot(A)-b*(1-c)); ends = [(A, c, one), (A.T[::-1, ::-1], (1-c)[::-1], b[::-1])]; SP = [Y.spaces(*e, q+1) for e in ends]
    print('==', fn.split('/')[-1], 'n =', n, 'p =', p, 'q =', q, ' defect of bA = b(1-C): 1e%d' % L10(h))
    for i in (0, 1):
        (E, F, _, _), (E2, F2, _, _) = SP[i], SP[1-i]; cols = lambda V: [v[:n] for v in V]; rk = lambda V: len(ech([v.copy() for v in V], range(n))); d = [len(F[k]) for k in range(3, q+2)]; dE = {k: rk(cols(E[k])) for k in (q-1, q, q+1)}; en = np.array([mpf(int(j == n-1)) for j in range(n)], object)
        G = ech(E[q+1], list(range(n))+list(range(n, n+DEG))); Pi = [v[n:] for j, v in G if j >= n]; tS = np.array([mpf(0)]+S+[mpf(0)]*(DEG-q-2), object); pi = max([amax(P/P[1]-tS) for P in Pi]) if Pi else None
        piv = {k: [j+1 for j, _ in ech(F2[k], range(n))] for k in (q, q+1)}; tight = n == dE[q]+1+len(F2[q]); full = len(F2[q+1]) == n-dE[q-1]-1; out = []
        for k, k2 in ((q, q), (q-1, q+1)):
            e = ech(E[k], range(n)); D = [sum(1 for j, _ in e if n > j >= s) for s in range(1, n)]; f = [dE[k]-s+sum(x > n-s for x in piv[k2]) for s in range(1, n)]; out.append((D == f, all(a >= b for a, b in zip(D, f)), D, f))
            if k == q-1: s = max(s for s in range(1, n) if D[s-1]); T = [v for j, v in e if n > j >= s]; res = max(abs(v[:n][::-1].dot(ends[1-i][1]**m*ends[1-i][2])-mp.fsum(v[n+a]*mp.beta(a+1, m+1) for a in range(DEG)))/amax(v[n:]) for v in T for m in range(1, q+2)); orth = max(abs(v[:n][::-1].dot(w[:n]))/(amax(v[:n])*amax(w[:n])) for v in T for w in F2[q+1])
        print('  end', 'LR'[i], ' d_3..d_%d =' % (q+1), d, ' dim E_q+1+dim hat-F_q =', dE[q]+1+len(F2[q]), '= n:', tight, ' e_n in E_q:', rk(cols(E[q])+[en]) == dE[q], ' dim Pi =', len(Pi), '' if pi is None else '(difference from tS: 1e%d)' % L10(pi), ' dim E_(q+1) = d+q+2-dim Pi:', dE[q+1] == len(F[q+1])+q+2-len(Pi),
              '\n     dim T_q(s) = formula for all s <= n-1:', out[0][0], '  hat-F_(q+1) = Ann(E_(q-1)+<e>):', full, '  dim T_(q-1)(s) = formula:', out[1][0], '(>=: %s)' % out[1][1], '\n     pivots of F\'_(q+1):', piv[q+1], ' T_(q-1)(s), s = %d..%d:' % (dE[q-1]-3, dE[q-1]+3), out[1][2][dE[q-1]-4:dE[q-1]+3], ' formula', out[1][3][dE[q-1]-4:dE[q-1]+3],
              '\n     last T_(q-1)(s) != 0: s =', s, 'dim', len(T), ' orthogonal to F\'_(q+1): 1e%d' % L10(orth), ' moments: 1e%d' % L10(res), ' gap 1e%d/1e%d' % (L10(min(X.acc)), L10(max(X.rej))), flush=True)
