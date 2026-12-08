"""states.py KMAX FILE...   Tests of NOTES.md on both ends of stored methods, floating point with many digits [N]. Uses read and echelon of ../checks/growth9b/stage_orders.py.
For every k with 2(k+1) <= p (p is read from the file name) and every stage s it computes x = dim U_k(s), b = dim U_(k+1)(s) - dim U_k(s), and asserts
 (L4) b = 2 and no later stage of order exactly k        =>  x <= 4
 (L3) b = 2 and all pivots of F_(k+2) are <= s           =>  x <= 2
and prints d_k, the growth, and how often the hypotheses of (L3), (L4) occur with each x."""
import sys, re, collections
from pathlib import Path
sys.dont_write_bytecode = True
args = sys.argv[1:]; sys.argv = sys.argv[:1]
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'checks/growth9b'))
from stage_orders import read, echelon, mp, mpf
KM = int(args[0])
def end(name, n, A, c, eta, tol, p):
    mA = lambda v: [mp.fsum(A[i][j]*v[j] for j in range(i) if A[i][j] and v[j]) for i in range(n)]; mC = lambda v: [x*y for x, y in zip(c, v)]
    rec = [mpf(1), mpf(0)]; P = [eta]
    for k in range(KM + 2): P.append(mC(P[-1]))
    piv = {1: []}; pE = {1: [i for i, _ in echelon([P[1]], n, tol, rec)]}; F = []; new = []
    for k in range(2, KM + 3):
        F = F + [w for v in new or F for w in (mA(v), mC(v))] + [[x - y/k for x, y in zip(mA(P[k-1]), P[k])]]; new = []
        E = echelon(F, n, tol, rec); F = [v for _, v in E]; piv[k] = [i for i, _ in E]; pE[k] = [i for i, _ in echelon(F + P[1:k+1], n, tol, rec)]
    d = [len(piv[k]) for k in range(1, KM + 3)]
    U = lambda k, m: k - sum(i <= m for i in pE[k]) + sum(i <= m for i in piv[k])
    h3 = collections.Counter(); h4 = collections.Counter()
    for k in range(2, KM + 1):
        if 2*(k + 1) > p: break
        for s in range(1, n + 1):
            x = U(k, s); b = U(k + 1, s) - x
            if b != 2 or x == 0: continue
            if not any(i > s for i in piv[k + 1] if i not in piv[k]): h4[x] += 1; assert x <= 4, (k, s, x)
            if max(piv[k + 2]) <= s: h3[x] += 1; assert x <= 2, (k, s, x)
    top = min(KM + 2, p//2); g = [d[k] - d[k-1] for k in range(1, top)]
    assert all(d[k+1] >= d[k-1] + 5 for k in range(9, top - 1))
    print(' %-5s d_5.. = %s   accepted/rejected 1e%d / 1e%d   (L4) x:count %s   (L3) x:count %s' % (name, d[4:top], int(mp.log10(rec[0])), int(mp.log10(rec[1])) if rec[1] else -999, dict(h4), dict(h3)), flush=True)
for fn in args[1:]:
    n, A, b = read(fn); p = int(re.search(r'p(\d+)', Path(fn).name).group(1)); c = [mp.fsum(r) for r in A]
    h = max(abs(mp.fsum(b[i]*A[i][j] for i in range(j+1, n)) - b[j]*(1 - c[j])) for j in range(n)); dig = int(-mp.log10(h)) if h else mp.dps; tol = mpf(10)**(-min(dig, mp.dps)*0.5)
    print('%s: %d stages' % (Path(fn).name, n)); end('left', n, A, c, [mpf(1)]*n, tol, p)
    end('right', n, [[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)], [1 - x for x in reversed(c)], list(reversed(b)), tol, p)
