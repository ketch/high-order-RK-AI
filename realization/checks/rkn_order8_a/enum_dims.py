"""Check A of realization/rkn/order8/NOTES.md, Section 2: independent enumeration of the dimension vectors
(d_0..d_K, dh_0..dh_K) that Lemmas 1-3 of realization/rkn/NOTES.md and the cut inequalities allow for an n-stage
method of order p, per branch (START?, END?), with dh_1 in {0, 1} (bhat = 0 or not).

Written from the statements of the lemmas, not from ../../rkn/equality_cases.py.  Constraints used (all [P] in
realization/rkn/NOTES.md, checked twice):
  F_0 = F_1 = 0 (d_0 = d_1 = 0); F_2 = span{nu_0 1}, so d_2 <= 1; Fhat_0 = 0; Fhat_1 = span{bhat}, so dh_1 <= 1;
  Fhat_2 = span{bhat, bhat C, rho_0}, so dh_2 <= 1 if dh_1 = 0 (bhat = 0 kills bhat C) and dh_2 <= 3 otherwise;
  nondecreasing; Lemma 1: x_{j+2} >= x_j + 1 for 1 <= j <= p-1 (x = d, dh);
  Lemma 2: d_2 >= 1 unless START; dh_2 >= 1 unless END;
  uniqueness: dim E_l = l+1+d_l if 2l <= p-1, or START and 2l <= p (Lemma 3(a)); dim Ehat_k = k+1+dh_k if 2k <= p-1,
  or END and 2k <= p (Lemma 3(b)); otherwise only dim E_l >= d_l, dim E_l >= dim E_{l'} (l' <= l), same for rows;
  cuts for every k + l <= p-1:
    (I)  n >= dim E_l + dh_k + [END and (2l <= p-2 or (2l = p-1 and START))]          (Lemma 3(c))
    (II) n >= d_l + dim Ehat_k + [START and (2k <= p-2 or (2k = p-1 and END))]         (Lemma 3(d))
  every dimension <= n.
Usage: python3 enum_dims.py p n [K]   (K = largest index, default p-1)."""
import sys


def col_seqs(p, n, K, start):
    out = []

    def rec(x):
        k = len(x)
        if k > K:
            out.append(tuple(x))
            return
        lo = x[-1] if x else 0
        hi = n
        if k <= 1:
            hi = 0
        if k == 2:
            hi = 1
            if not start:
                lo = max(lo, 1)
        if k >= 3 and 1 <= k - 2 <= p - 1:
            lo = max(lo, x[k - 2] + 1)
        for v in range(lo, hi + 1):
            rec(x + [v])
    rec([])
    return out


def row_seqs(p, n, K, end):
    out = []

    def rec(x):
        k = len(x)
        if k > K:
            out.append(tuple(x))
            return
        lo = x[-1] if x else 0
        hi = n
        if k == 0:
            hi = 0
        if k == 1:
            hi = 1
        if k == 2:
            hi = 1 if x[1] == 0 else 3
            if not end:
                lo = max(lo, 1)
        if k >= 3 and 1 <= k - 2 <= p - 1:
            lo = max(lo, x[k - 2] + 1)
        for v in range(lo, hi + 1):
            rec(x + [v])
    rec([])
    return out


def dimE(l, d, p, start):
    """lower bound for dim E_l (exact value when the polynomial is unique)"""
    best = d[l]
    for m in range(l + 1):
        if 2 * m <= p - 1 or (start and 2 * m <= p):
            best = max(best, m + 1 + d[m])
    return best


def exactE(l, p, start):
    return 2 * l <= p - 1 or (start and 2 * l <= p)


def allowed(p, n, start, end, K):
    res = []
    cols = col_seqs(p, n, K, start)
    rows = row_seqs(p, n, K, end)
    # dimension bounds on their own
    cols = [d for d in cols if all(dimE(l, d, p, start) <= n for l in range(K + 1))]
    rows = [h for h in rows if all(dimE(k, h, p, end) <= n for k in range(K + 1))]
    for d in cols:
        for h in rows:
            ok = True
            for l in range(K + 1):
                for k in range(K + 1):
                    if k + l > p - 1:
                        continue
                    en = 1 if (end and (2 * l <= p - 2 or (2 * l == p - 1 and start))) else 0
                    e1 = 1 if (start and (2 * k <= p - 2 or (2 * k == p - 1 and end))) else 0
                    # (I): Fhat_k (dim dh_k) orthogonal to E_l (+ e_n)
                    if dimE(l, d, p, start) + en + h[k] > n:
                        ok = False
                        break
                    # (II): F_l orthogonal to Ehat_k (+ e_1^T)
                    if d[l] + dimE(k, h, p, end) + e1 > n:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                res.append((d, h))
    return res


def summary(vecs, idx, K):
    vals = [sorted(set(v[idx][k] for v in vecs)) for k in range(K + 1)]
    return ' '.join(str(v[0]) if len(v) == 1 else '{' + ','.join(map(str, v)) + '}' for v in vals)


if __name__ == '__main__':
    p, n = int(sys.argv[1]), int(sys.argv[2])
    K = int(sys.argv[3]) if len(sys.argv) > 3 else p - 1
    for start in (False, True):
        for end in (False, True):
            r = allowed(p, n, start, end, K)
            name = {(0, 0): 'N (neither)', (1, 0): 'S (START only)', (0, 1): 'E (END only)', (1, 1): 'SE (both)'}[(start, end)]
            nb = sum(1 for v in r if v[1][1] == 1)
            print(f'p={p} n={n} {name:15s}: {len(r):5d} vectors, {nb} of them with dh_1 = 1 (bhat != 0)')
            if r:
                print(f'    d_0..d_{K}  : {summary(r, 0, K)}')
                print(f'    dh_0..dh_{K}: {summary(r, 1, K)}')
