"""Independent recount (checker B) of the RKN stage lower bound with Lemma G.

Written without reading ../../rkn/bounds/count_G.py. Ingredients, all from ../../rkn/NOTES.md Sections 3.1-3.6 and
../../rkn/bounds/NOTES.md Section 0, applied to a minimal generalized tableau after the START/END normalization:

  columns d_l = dim F_l (j0 = 1 under START, else 0), rows dh_k = dim Fhat_k (j0 = 1 under END, else 0):
    d_0 = d_1 = 0, dh_0 = 0, dh_1 >= 0
    monotone (F_l in F_(l+1))
    Lemma 2:   d_2 >= 1 if not START;  dh_2 >= 1 if not END
    Lemma 1:   x_(j+2) >= x_j + 1                         for 1 <= j <= p-1
    Lemma G:   x_(k+2) >= x_k + 2                         for j0+3 <= k <= p-4        (switch: useG)
    Theorem 3: x_(j+4) >= x_j + delta_min(j), (delta+1)(delta+6) >= j+1,
               for 2(j+4) <= p-1, or 2(j+4) <= p when START (columns) / END (rows)  (switch: thm3 = 0, 1, 2;
               1 = without the START/END extension, 2 = with it)
  cuts, for all l, k >= 0 with k + l <= p-1 (Lemma 3 for the uniqueness ranges and the extra vectors):
    (I)  n >= dim E_l + [e_n] + dh_k,    dim E_l = l+1+d_l if 2l <= p-1 or (START and 2l <= p)
         e_n: END and (2l <= p-2 or (2l = p-1 and START))
    (II) n >= d_l + dim Ehat_k + [e_1],  dim Ehat_k = k+1+dh_k if 2k <= p-1 or (END and 2k <= p)
         e_1: START and (2k <= p-2 or (2k = p-1 and END))
  raw(p) = min over the four branches of the best cut; bound(p) = max(raw(p'), p' <= p) (order p implies order p-1).

The minimal dimension vectors are computed by relaxing the list of difference constraints until nothing changes
(Bellman-Ford style), not by a single forward sweep, as an independent route to the same least solution.
"""
import sys


def delta_min(j):
    dl = 0
    while (dl + 1) * (dl + 6) < j + 1:
        dl += 1
    return dl


def least_dims(p, has_end_flag, not_flag, useG, thm3):
    """Least vector x_0..x_(p+1) satisfying the constraints for one side.
    has_end_flag: START for columns, END for rows (it sets j0 and the Theorem-3 extension).
    not_flag: True if Lemma 2 gives x_2 >= 1."""
    L = p + 1
    j0 = 1 if has_end_flag else 0
    cons = []                      # (a, b, c): x_a >= x_b + c ; b = None means x_a >= c
    if not_flag:
        cons.append((2, None, 1))
    for l in range(1, L + 1):
        cons.append((l, l - 1, 0))
    for j in range(1, p):
        if j + 2 <= L:
            cons.append((j + 2, j, 1))
    if useG:
        for k in range(j0 + 3, p - 3):          # j0+3 <= k <= p-4
            cons.append((k + 2, k, 2))
    if thm3:
        for j in range(0, L):
            ok = 2 * (j + 4) <= p - 1 or (thm3 == 2 and has_end_flag and 2 * (j + 4) <= p)
            if ok and j + 4 <= L:
                cons.append((j + 4, j, delta_min(j)))
    x = [0] * (L + 1)
    changed = True
    while changed:
        changed = False
        for a, b, c in cons:
            v = c if b is None else x[b] + c
            if v > x[a]:
                x[a] = v
                changed = True
    return x


def raw(p, useG=True, thm3=2, verbose=False):
    worst, warg = None, None
    for S in (False, True):
        for E in (False, True):
            d = least_dims(p, S, not S, useG, thm3)
            dh = least_dims(p, E, not E, useG, thm3)
            best, arg = -1, None
            for l in range(0, p):
                for k in range(0, p - l):          # k + l <= p-1
                    if 2 * l <= p - 1 or (S and 2 * l <= p):
                        en = E and (2 * l <= p - 2 or (2 * l == p - 1 and S))
                        v = (l + 1 + d[l]) + (1 if en else 0) + dh[k]
                        if v > best:
                            best, arg = v, ('I', l, k)
                    if 2 * k <= p - 1 or (E and 2 * k <= p):
                        e1 = S and (2 * k <= p - 2 or (2 * k == p - 1 and E))
                        v = d[l] + (k + 1 + dh[k]) + (1 if e1 else 0)
                        if v > best:
                            best, arg = v, ('II', l, k)
            if verbose:
                print(f'   p={p} START={S} END={E}: {best} {arg}')
            if worst is None or best < worst:
                worst, warg = best, (S, E, arg)
    return worst, warg


def table(pmax, useG=True, thm3=2):
    out, run = {}, 0
    for p in range(3, pmax + 1):
        r, arg = raw(p, useG, thm3)
        run = max(run, r)
        out[p] = (run, r, arg)
    return out


if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    new = table(pmax, True, 2)
    old2 = table(pmax, False, 2)      # Lemmas 1-3 + Theorem 3 with START/END extension (author's "old" column)
    old1 = table(pmax, False, 1)      # Lemmas 1-3 + Theorem 3 without the extension
    G1 = table(pmax, True, 1)         # Lemma G, Theorem 3 without the extension
    print('# p  new(G,T3ext)  rawnew  old(T3ext)  old(T3 plain)  new(G,T3 plain)  floor((3p-11)/2)  worst branch/cut')
    for p in range(3, pmax + 1):
        print(p, new[p][0], new[p][1], old2[p][0], old1[p][0], G1[p][0], (3 * p - 11) // 2, new[p][2])
