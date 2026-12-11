"""Stage lower bound for explicit RKN methods from the count of NOTES.md Section 3 (Theorem 2).

Branches: START (c_1 = 0) or not; END (c_n = 1 and b_n = 0) or not.
  dims:  d_0 = d_1 = 0, d_2 >= [not START], d_{j+2} >= d_j + 1 (1 <= j <= p-1);
         dh_0 = 0, dh_1 >= 0, dh_2 >= [not END], dh_{j+2} >= dh_j + 1 (1 <= j <= p-1).
  uniqueness: dim E_l = l+1+d_l if 2l <= p-1, or START and 2l <= p;  dim Ehat_k = k+1+dh_k if 2k <= p-1, or END and 2k <= p.
  extra column e_n (END): outside E_l, killed by Fhat_k, if 2l <= p-2, or 2l = p-1 and START.
  extra row e_1^T (START): outside Ehat_k, kills F_l, if 2k <= p-2, or 2k = p-1 and END.
  (I)  n >= dim E_l + [e_n] + dh_k        (k + l <= p-1)
  (II) n >= d_l + dim Ehat_k + [e_1^T]    (k + l <= p-1)
"""
import sys


def mins(p, start, end):
    d = [0] * (p + 3)
    dh = [0] * (p + 3)
    d[2] = 0 if start else 1
    dh[2] = 0 if end else 1
    for j in range(1, p + 1):
        if j + 2 <= p + 2:
            d[j + 2] = max(d[j + 2], d[j] + 1)
            dh[j + 2] = max(dh[j + 2], dh[j] + 1)
    return d, dh


def bound(p, verbose=False):
    worst = None
    for start in (False, True):
        for end in (False, True):
            d, dh = mins(p, start, end)
            best, arg = 0, None
            for l in range(0, p):
                k = p - 1 - l
                uE = 2 * l <= p - 1 or (start and 2 * l <= p)
                uEh = 2 * k <= p - 1 or (end and 2 * k <= p)
                en = end and (2 * l <= p - 2 or (2 * l == p - 1 and start))
                e1 = start and (2 * k <= p - 2 or (2 * k == p - 1 and end))
                if uE:
                    v = l + 1 + d[l] + (1 if en else 0) + dh[k]
                    if v > best:
                        best, arg = v, ('I', l, k)
                if uEh:
                    v = d[l] + k + 1 + dh[k] + (1 if e1 else 0)
                    if v > best:
                        best, arg = v, ('II', l, k)
            if verbose:
                print(f'  p={p} START={start} END={end}: {best} via {arg}')
            if worst is None or best < worst:
                worst = best
    return worst


if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    for p in range(2, pmax + 1):
        print(p, bound(p), ' trivial ceil(p/2) =', (p + 1) // 2)
    if len(sys.argv) > 2:
        for p in range(2, 13):
            bound(p, True)
