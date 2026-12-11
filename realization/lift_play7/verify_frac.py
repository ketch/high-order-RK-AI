"""Independent exact check of a play over Q (Python fractions only; shares no code with gengine.py / construct.py).

usage: python3 verify_frac.py plays.json key [index]     (key = k7 or k8; plays.json written by exact_build.py)
Checks for every stage, in exact rational arithmetic:
  - the node differs from all earlier nodes;
  - nu is supported on P_H (nu(t^i) = 0 for i > H);
  - nu kills W_x(H) = J U_(H-1) + (t - x) U_(H-1) (every basis vector);
  - nu does not kill U_H;
  - the levels j <= H at which U_j drops form the interval [L, H], and [L, H] equals the pattern of the F_q plays;
  - closure U_(j-1) + t U_(j-1) + J U_(j-1) inside U_j after every stage;
and at the end U_k = 0 and the d-sequence.  For each stage it prints the slack u_H - dim W_x(H) at the node and the generic
slack (the smallest slack at 5 random rational nodes), so that special stages can be seen.
"""
import sys, json, random
sys.set_int_max_str_digits(0)
from fractions import Fraction as Fr

PAT = {7: [(7, 0), (1, 1), (2, 2), (3, 2), (3, 3), (4, 3), (4, 4), (5, 4), (5, 4), (6, 5), (6, 5), (7, 6), (7, 5), (7, 6), (7, 6),
           (7, 7), (7, 7), (7, 7)]}
PAT[8] = [(8, 0)] + PAT[7][1:14] + [(8, 7), (8, 6), (8, 7), (8, 8), (8, 7), (8, 8), (8, 8), (8, 8)]


def rref(rows, n):
    R = [list(r) for r in rows]
    out, piv = [], []
    for c in range(n):
        i = next((i for i, r in enumerate(R) if r[c] != 0), None)
        if i is None:
            continue
        r = R.pop(i)
        r = [a / r[c] for a in r]
        R = [[a - s[c] * b for a, b in zip(s, r)] for s in R]
        out = [[a - s[c] * b for a, b in zip(s, r)] for s in out]
        out.append(r); piv.append(c)
    return out


def rank(rows, n):
    return len(rref(rows, n)) if rows else 0


def main():
    Z = json.load(open(sys.argv[1]))
    key = sys.argv[2]
    idx = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    play = [(Fr(x), H, [Fr(c) for c in nu]) for x, H, nu in Z['results'][idx][key]]
    k = play[0][1]
    n = k + 1
    pat = PAT[k]
    assert len(play) == len(pat)
    U = [[[Fr(int(i == l)) for i in range(n)] for l in range(j + 1)] for j in range(n)]
    Jv = lambda v: [Fr(0)] + [v[i] / (i + 1) for i in range(k)]
    Tv = lambda v, x: [(v[i - 1] if i else Fr(0)) - x * v[i] for i in range(n)]
    W = lambda H, x: ([Jv(u) for u in U[H - 1]] + [Tv(u, x) for u in U[H - 1]]) if H >= 1 else []
    dt = lambda a, b: sum(p * q for p, q in zip(a, b))
    rnd = random.Random(12345)
    gen_nodes = [Fr(rnd.randint(10**6, 10**7), rnd.randint(1, 999)) for _ in range(5)]
    used = []
    for s, (x, H, nu) in enumerate(play):
        assert x not in used, 'stage %d: repeated node' % (s + 1)
        assert all(c == 0 for c in nu[H + 1:]), 'stage %d: nu not supported on P_H' % (s + 1)
        Wr = W(H, x)
        assert all(dt(w, nu) == 0 for w in Wr), 'stage %d: nu does not kill W_x(H)' % (s + 1)
        assert any(dt(r, nu) != 0 for r in U[H]), 'stage %d: nu does not cut U_H' % (s + 1)
        sl = len(U[H]) - rank(Wr, n)
        gsl = min(len(U[H]) - rank(W(H, g), n) for g in gen_nodes)
        cut = []
        for j in range(H + 1):
            B = U[j]
            vals = [dt(r, nu) for r in B]
            i0 = next((i for i, v in enumerate(vals) if v != 0), None)
            if i0 is None:
                continue
            cut.append(j)
            U[j] = rref([[a - (vals[i] / vals[i0]) * b for a, b in zip(B[i], B[i0])] for i in range(len(B)) if i != i0], n)
            assert len(U[j]) == len(B) - 1
        L = cut[0]
        assert cut == list(range(L, H + 1)), 'stage %d: levels cut %s not an interval ending at H' % (s + 1, cut)
        assert (H, L) == pat[s], 'stage %d: cut [%d,%d], pattern %s' % (s + 1, L, H, pat[s])
        for j in range(1, n):
            if U[j - 1]:
                assert rank(U[j] + U[j - 1] + W(j, Fr(0)), n) == len(U[j]), 'closure violated after stage %d' % (s + 1)
        used.append(x)
        print('stage %2d: node %-14s order %d cut [%d,%d]  slack at node %d, generic slack %d%s  u = %s' % (
            s + 1, (str(x) if len(str(x)) < 14 else str(x)[:11] + '...'), H, L, H, sl, gsl, '  SPECIAL' if sl > gsl else '',
            [len(b) for b in U]))
    assert all(len(b) == 0 for b in U), 'U_k != 0 at the end'
    d = [sum(1 for (_, H, _) in play if H < j) for j in range(n)]
    print('all checks passed: %d stages, U_%d = 0, d = %s, %d distinct nodes (all rational, hence real)' % (len(play), k, d, len(set(used))))


main()
