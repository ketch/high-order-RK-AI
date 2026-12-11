"""Rank profiles and W of the stored effective-order methods, from their tableaux (mpmath).

usage: python3 stored_num.py out.json file1 file2 ...
For each file: entries (b u v 1) with rows |u| <= p-1, columns v ending in A or empty; ranks of all blocks
r_{a,a'}(j,k) (a <= j, a' <= k, j + k <= p-1) by SVD at mp.dps = DPS; rank = number of singular values above
TAU * (largest entry of the block).  Records the largest dropped and smallest kept singular value (relative to the
largest entry) over all blocks, so the gap can be inspected.  Positive control: gamma = beta e beta^(-1) from
the file's beta lines (cat.conjugate, mpf) against alpha(t_w) = b w 1 on caterpillars of order <= p.
"""
import sys, re, json, time
import mpmath as mp
import cat

DPS = 80
TAU = mp.mpf(10) ** -40


def parse(fn):
    A, b, beta, hdr = {}, {}, {}, []
    for line in open(fn):
        if line.startswith("#"):
            hdr.append(line.strip())
            continue
        f = line.split()
        if not f:
            continue
        if f[0] == "a":
            A[(int(f[1]), int(f[2]))] = mp.mpf(f[3])
        elif f[0] == "b":
            b[int(f[1])] = mp.mpf(f[2])
        elif f[0] == "beta":
            beta[cat.parse_bracket(f[1])] = mp.mpf(f[2])
        else:
            raise ValueError("unknown line in %s: %s" % (fn, line[:40]))
    m = re.search(r"s(\d+)_p(\d+)_", fn.split("/")[-1])
    s, p = int(m.group(1)), int(m.group(2))
    assert max(b) == s and all(i > j >= 1 for (i, j) in A) and max(i for i, j in A) <= s
    Am = [[A.get((i + 1, j + 1), mp.mpf(0)) for j in range(s)] for i in range(s)]
    bv = [b.get(i + 1, mp.mpf(0)) for i in range(s)]
    return s, p, Am, bv, beta, hdr


def analyze(fn):
    s, p, A, b, beta, hdr = parse(fn)
    c = [sum(A[i]) for i in range(s)]

    def colvec(w):
        x = [mp.mpf(1)] * s
        for ch in reversed(w):
            x = [sum(A[i][j] * x[j] for j in range(i)) for i in range(s)] if ch == "A" else [c[i] * x[i] for i in range(s)]
        return x

    def rowvec(u):
        y = list(b)
        for ch in u:  # b u = ((b u1) u2) ...
            y = [sum(y[i] * A[i][j] for i in range(j + 1, s)) for j in range(s)] if ch == "A" else [y[i] * c[i] for i in range(s)]
        return y

    rows = {u: rowvec(u) for u in cat.rows_words(p - 1)}
    cols = {v: colvec(v) for v in cat.cols_words(p - 1)}
    ent = {}

    def g(w):  # b w 1 split as (row u)(col v); any split gives the same number; use u = w[:len-|v|]
        return ent[w]

    for u in cat.rows_words(p - 1):
        for v in cat.cols_words(p - 1 - len(u)):
            ent[u + v] = mp.fdot(rows[u], cols[v])

    # positive control: conjugate of beta vs alpha on caterpillars of order <= p
    trees = cat.caterpillars(p)
    bet = {t: beta.get(t, mp.mpf(0)) for t in trees}
    assert bet[()] == 0
    gam = cat.conjugate(bet, trees, mp.mpf(1))
    ctrl = mp.mpf(0)
    for n in range(p):
        for w in cat.cat_words(n):
            ctrl = max(ctrl, abs(gam[cat.word_tree(w)] - mp.fdot(b, colvec(w))))

    stats = {"maxdrop": mp.mpf(0), "minkeep": mp.mpf(1)}

    def rank_fn(j, k, a, ap):
        R = [u for u in cat.rows_words(j) if cat.nA(u) >= a]
        X = [v for v in cat.cols_words(k) if cat.nA(v) >= ap]
        if not R or not X:
            return 0
        M = mp.matrix([[ent[u + v] for v in X] for u in R])
        if M.rows < M.cols:
            M = M.T
        sv = mp.svd_r(M, compute_uv=False)
        sv = sorted([abs(x) for x in sv], reverse=True)
        scale = max(abs(x) for x in M)
        r = sum(1 for x in sv if x > TAU * scale)
        if r < len(sv):
            stats["maxdrop"] = max(stats["maxdrop"], sv[r] / scale)
        if r > 0:
            stats["minkeep"] = min(stats["minkeep"], sv[r - 1] / scale)
        return r

    prof = cat.profile(rank_fn, p)
    W, arg = cat.window_bound(rank_fn, p, detail=True)
    return {"file": fn.split("/")[-1], "s": s, "p": p, "W": W, "Warg": arg,
            "profile": {"%d,%d" % jk: r for jk, r in prof.items()},
            "maxdrop": mp.nstr(stats["maxdrop"], 3), "minkeep": mp.nstr(stats["minkeep"], 3),
            "control_max_alpha_minus_gamma": mp.nstr(ctrl, 3), "header_residual": hdr[2] if len(hdr) > 2 else ""}


if __name__ == "__main__":
    mp.mp.dps = DPS
    out = sys.argv[1]
    res = []
    for fn in sys.argv[2:]:
        t0 = time.time()
        r = analyze(fn)
        r["seconds"] = round(time.time() - t0, 1)
        print(json.dumps(r))
        sys.stdout.flush()
        res.append(r)
    with open(out, "x") as f:
        json.dump(res, f)
