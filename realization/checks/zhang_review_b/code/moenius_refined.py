"""Own evaluation of the lower bounds in Zhang's research/moenius-asymptotic-lower-refinement/README.md.

basic:     s >= 1 + sum_{j=0}^{p-2} G(min(j+1, p-j)),  G(N) = min{g >= 0 : (2g+3)(2g+1) >= N}
further:   m_j = min(j+1, p-1-j) if j+1 <= floor((p-1)/2) else min(j, p-1-j);  s >= max_J [m_J + 1 + sum_{j<J} G(m_j+1)]
explicit:  m_j = min(j+1, p-j), but m_j = j if m_j > j and 2 m_j > p;            s >= max_J [m_J + 1 + sum_{j<J} G(m_j+1)]
closed:    S(p) = M(p+2) - (4/3) M (M+1)(2M+1), M = floor(sqrt((p+1)/8));  3 + S(p) + G(floor((p-1)/2)+1)   (p >= 5)
usage: python3 moenius_refined.py PATH_TO_figures/lower_bounds.txt
"""
import sys
from math import isqrt


def G(N):
    g = 0
    while (2 * g + 3) * (2 * g + 1) < N:
        g += 1
    return g


def basic(p):
    return 1 + sum(G(min(j + 1, p - j)) for j in range(0, p - 1))


def sep_bound(p, m):
    best, acc = 0, 0
    for J in range(0, p):
        best = max(best, m[J] + 1 + acc)
        acc += G(m[J] + 1)
    return best


def further(p):
    m = [min(j + 1, p - 1 - j) if j + 1 <= (p - 1) // 2 else min(j, p - 1 - j) for j in range(p)]
    return sep_bound(p, m)


def explicit(p):
    m = []
    for j in range(p):
        mj = min(j + 1, p - j)
        if mj > j and 2 * mj > p:
            mj = j
        m.append(mj)
    return sep_bound(p, m)


def S_closed(p):
    M = isqrt((p + 1) // 8)
    while 8 * (M + 1) ** 2 <= p + 1:
        M += 1
    while 8 * M * M > p + 1:
        M -= 1
    return M * (p + 2) - (4 * M * (M + 1) * (2 * M + 1)) // 3


def S_sum(p):
    return sum(G(min(j + 1, p - j)) for j in range(0, p - 1))


if __name__ == '__main__':
    # identities stated in the note
    assert all(G(N) == isqrt(N) // 2 for N in range(0, 100000)), 'G(N) = floor(sqrt(N)/2) fails'
    bad = [p for p in range(2, 3001) if S_closed(p) != S_sum(p)]
    print('closed form S(p) = sum_j G(N_j) for p = 2..3000:', 'holds' if not bad else 'FAILS at %s' % bad[:10])
    bad = [p for p in range(141, 2001) if 25 * (3 + S_closed(p)) ** 2 < p ** 3]
    print('3 + S(p) >= p^(3/2)/5 for p = 141..2000:', 'holds' if not bad else 'FAILS at %s' % bad[:10])
    print('smallest p >= 5 from which 3 + S(p) >= p^(3/2)/5 holds through 2000:',
          min(q for q in range(5, 2001) if all(25 * (3 + S_closed(r)) ** 2 >= r ** 3 for r in range(q, 2001))))
    print('p  basic  further  closed(3+S+G)  explicit')
    for p in [20, 50, 71, 100, 128, 200, 256, 500, 1000, 10000]:
        cl = 3 + S_closed(p) + G((p - 1) // 2 + 1)
        print(p, basic(p), further(p), cl, explicit(p))
    ours = {}
    for line in open(sys.argv[1]):
        if line.strip() and not line.startswith('#'):
            p, s = map(int, line.split())
            ours[p] = s
    worse = [(p, ours[p], explicit(p)) for p in sorted(ours) if ours[p] < explicit(p)]
    print('orders in figures/lower_bounds.txt: %d..%d; orders where ours < Zhang explicit refinement: %s' % (
        min(ours), max(ours), worse))
    print('ratio ours / Zhang explicit at p = 12, 20, 50, 100:',
          [(p, ours[p], explicit(p)) for p in (12, 20, 50, 100)])
