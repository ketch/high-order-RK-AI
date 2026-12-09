"""dims17.py FILE...  [N]: d_5..d_9, the pivots of F_9 and dim Pi (polynomials of degree <= 9 with column in F_9) at both ends."""
import sys, numpy as np, ends17 as Y
from mpmath import mpf
X = Y.X
for fn in sys.argv[1:]:
    n, A, b = X.read(fn); one = np.array([mpf(1)]*n, object); c = A.dot(one); h = X.amax(b.dot(A)-b*(1-c))
    for nm, e in (('left ', (A, c, one)), ('right', (A.T[::-1, ::-1], (1-c)[::-1], b[::-1]))):
        if nm == 'right' and h > mpf(10)**-25: print('   right: no reflection, defect 1e%d' % X.L10(h)); continue
        X.acc[:] = [mpf(1)]; X.rej[:] = [mpf(0)]; E, F, _, _ = Y.spaces(*e, 9); G = X.ech(E[9], list(range(n))+list(range(n, n+X.DEG)))
        print('%-22s n = %d %s d_5..d_9 = %s  Piv F_9 = %s  dim Pi = %d  gap 1e%d/1e%d' % (fn.split('/')[-1], n, nm, [len(F[k]) for k in range(5, 10)], [i+1 for i, _ in X.ech(F[9], range(n))], sum(j >= n for j, _ in G), X.L10(min(X.acc)), X.L10(max(X.rej))), flush=True)
