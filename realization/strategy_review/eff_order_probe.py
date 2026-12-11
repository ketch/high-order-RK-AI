"""Probe of stored effective-order methods (realization/effective_order/methods/), 2026-12-11.

For each file given as  <file> <p>  on the command line (p = effective order), with words u, v in the
letters A and C = diag(A 1):
 1. Jordan test: max |b u R v 1| with R = CA - AC - A^2, by total word length |u|+|v|+2 <= p-1.
    For a method of classical caterpillar order p these numbers are zero.
 2. Hankel ranks: rank of the matrix (b u v 1) over |u| <= j, |v| <= k, for j + k = p - 1, j <= k,
    and dim E_k = dim span{v 1 : |v| <= k}. For classical caterpillar order p the rank is min(j,k)+1.
Numerical (mpmath, 60 digits; rank threshold 1e-40 relative). Run from the project root, e.g.
  python3 realization/strategy_review/eff_order_probe.py \
      realization/effective_order/methods/s7_p7_eff_cat_p7s7C_1.txt 7
"""
import sys, itertools
from mpmath import mp, mpf, matrix, svd_r, eye, factorial, nstr
mp.dps = 60

def load(fn):
    a, b = {}, {}
    for line in open(fn):
        f = line.split()
        if not f or f[0].startswith('#'):
            continue
        if f[0] == 'a':
            a[(int(f[1]), int(f[2]))] = mpf(f[3])
        elif f[0] == 'b':
            b[int(f[1])] = mpf(f[2])
    assert a and b, fn
    s = max(b)
    A = matrix(s, s); bb = matrix(1, s)
    for (i, j), v in a.items():
        assert j < i <= s, (i, j)   # explicit method
        A[i-1, j-1] = v
    for i, v in b.items():
        bb[0, i-1] = v
    return A, bb, s

def words(n):
    return [''.join(w) for l in range(n+1) for w in itertools.product('AC', repeat=l)]

def num_rank(M):
    sv = svd_r(M, compute_uv=False)
    sv = [sv[i] for i in range(len(sv))]
    return sum(1 for x in sv if x > mpf('1e-40')*sv[0])

def run(fn, p):
    A, b, s = load(fn)
    one = matrix(s, 1)
    for i in range(s):
        one[i] = 1
    c = A*one
    C = matrix(s, s)
    for i in range(s):
        C[i, i] = c[i]
    R = C*A - A*C - A*A
    L = {'A': A, 'C': C}
    def word(w):
        M = eye(s)
        for ch in w:
            M = M*L[ch]
        return M
    print(fn.split('/')[-1], ' s =', s, ' p =', p)
    stab = max(abs((b*word('A'*k)*one)[0] - 1/factorial(k+1)) for k in range(p))
    print('  control: max |b A^k 1 - 1/(k+1)!|, k < p:', nstr(stab, 3))
    worst = {}
    for lu in range(p-2):
        for lv in range(p-2-lu):
            tot = lu + lv + 2
            for u in itertools.product('AC', repeat=lu):
                for v in itertools.product('AC', repeat=lv):
                    val = abs((b*word(u)*R*word(v)*one)[0])
                    worst[tot] = max(worst.get(tot, 0), val)
    print('  Jordan test, max |b u R v 1| by word length:',
          ', '.join('%d: %s' % (t, nstr(worst[t], 3)) for t in sorted(worst)))
    for j in range(1, p-1):
        k = p-1-j
        if k < j:
            continue
        rows = [b*word(u) for u in words(j)]
        cols = [word(v)*one for v in words(k)]
        H = matrix(len(rows), len(cols))
        E = matrix(s, len(cols))
        for q, x in enumerate(cols):
            for i in range(s):
                E[i, q] = x[i]
            for r_, r in enumerate(rows):
                H[r_, q] = (r*x)[0]
        print('  j, k = %d, %d: Hankel rank %d (classical: %d), dim E_k = %d'
              % (j, k, num_rank(H), min(j, k)+1, num_rank(E)))

if __name__ == '__main__':
    assert len(sys.argv) >= 3 and len(sys.argv) % 2 == 1, __doc__
    for i in range(1, len(sys.argv), 2):
        run(sys.argv[i], int(sys.argv[i+1]))
