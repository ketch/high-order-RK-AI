"""Check A of realization/parallel/high_order/NOTES.md, Section 3.3: the layer schedule of the construction of
realization/nonlinear/PROOF.md, counted exactly (no project imports).

Model (the support statement of NOTES 3.2 as corrected in CHECK.md, Section 2): stage 1 at step 0.
Generation (q, K), K > q: pool (q+1 stages) at step t0 = lam(q) + 1; layer n' (n' = q+1..h, h = K + r_K - 1) at step
t0 + n' - q with n' - f_(n'-1) stages; the free stage after layer n' (when f_(n') = f_(n'-1) + 1) at step
t0 + n' - q + 1, except after the last layer h, where it is dead and is dropped. lam(K+1) = t0 + h - q.
Generation (q, q): pool only, lam(q+1) = lam(q) + 1.
Endpoint: n evaluations at step lam(n) + 1; the second system (PROOF.md Step 3, linear sense, q = 0, K' = e), whose
layer schedule has steps 0..T_e (T_e = h_e, or h_e + 1 if a free stage follows the last layer h_e; in the reflected
system that stage is not dead), reflected, at steps lam(n) + 2 .. lam(n) + 2 + T_e.
Spreading: each pool and the evaluation block (m stages) is spread over ceil(m/W) steps; everything after it moves by
ceil(m/W) - 1.
"""
import math, sys


def r_(i):
    """least r >= 0 with r(r+1)/2 >= i"""
    r = max(0, (math.isqrt(8 * i + 1) - 1) // 2)
    while r * (r + 1) // 2 < i:
        r += 1
    while r > 0 and (r - 1) * r // 2 >= i:
        r -= 1
    return r


def fronts(q, K):
    """f_n for n = q..h (f_q = q), h = K + r_K - 1"""
    h = K + r_(K) - 1
    f = {q: q}
    # f_n = max(q, #{i >= 1: i + r_i - 1 <= n})
    cnt = 0
    i = 1
    for n in range(q + 1, h + 1):
        while i + r_(i) - 1 <= n:
            cnt += 1
            i += 1
        f[n] = max(q, cnt)
    assert f[h] == K, (q, K, f[h])
    return f, h


def pipeline_steps(q, K, linear_reflected=False):
    """list of (offset, size) relative to the pool step (offset 0 = pool / stage 1 of the linear system) for the
    layers and free stages; returns (steps dict offset -> size, last offset)."""
    f, h = fronts(q, K)
    steps = {}
    for n in range(q + 1, h + 1):
        size = n - f[n - 1]
        assert size >= 1
        steps[n - q] = steps.get(n - q, 0) + size
        if f[n] == f[n - 1] + 1:
            if n < h or linear_reflected:
                steps[n - q + 1] = steps.get(n - q + 1, 0) + 1
    return steps, max(steps)


def gens_topdown(m):
    """PROOF.md Step 4: dense order m from D(q), q = ceil(m/2) - 1, K' = m - 1."""
    if m <= 1:
        return []
    if m == 2:
        return [(1, 1)]
    q = (m + 1) // 2 - 1
    return gens_topdown(q) + [(q, m - 1)]


def gens_bottomup(n):
    """pipe.py doubling_gens(n, 'double'): (1,1), then K = min(2q+1, n-1), q <- K+1."""
    if n <= 1:
        return []
    g = [(1, 1)]
    q = 2
    while q <= n - 1:
        K = min(2 * q + 1, n - 1)
        g.append((q, K))
        q = K + 1
    return g


def schedule(p, gens, n=None, W=None):
    """returns dict with D (steps of the layer schedule), width, D_spread, width_spread for width cap W."""
    n = (p - 1) // 2 if n is None else n
    e = p - n - 2
    assert 0 <= e <= n
    # check the generation list
    dense = 1
    for q, K in gens:
        assert q == dense and q <= K <= 2 * q + 1 and q >= 1, (gens, q, K, dense)
        dense = K + 1
    assert dense == n or (n <= 1 and not gens), (gens, n)
    prof = [1]          # step sizes, layer schedule
    blocks = []         # (step, size) of the blocks to spread
    lam = 0
    for q, K in gens:
        t0 = lam + 1
        blocks.append((t0, q + 1))
        add = {0: q + 1}
        if K > q:
            st, last = pipeline_steps(q, K)
            for o, sz in st.items():
                add[o] = add.get(o, 0) + sz
            lam = t0 + (K + r_(K) - 1 - q)
        else:
            lam = t0
        for o, sz in add.items():
            while len(prof) <= t0 + o:
                prof.append(0)
            prof[t0 + o] += sz
    tE = lam + 1
    while len(prof) <= tE:
        prof.append(0)
    prof[tE] += n
    blocks.append((tE, n))
    if e > 0:
        st, last = pipeline_steps(0, e, linear_reflected=True)
        T = last
        add = {0: 1}
        for o, sz in st.items():
            add[o] = add.get(o, 0) + sz
    else:
        T = 0
        add = {0: 1}
    # reflected: offset o -> T - o, placed after tE
    for o, sz in add.items():
        s = tE + 1 + (T - o)
        while len(prof) <= s:
            prof.append(0)
        prof[s] += sz
    D = len(prof)
    nonblock = max(v for i, v in enumerate(prof) if i not in dict(blocks))
    out = dict(p=p, n=n, e=e, gens=gens, D=D, width=max(prof), nonblock_width=nonblock, stages=sum(prof),
               block_sizes=[b for _, b in blocks])
    if W is not None:
        extra = sum(-(-b // W) - 1 for _, b in blocks)
        out.update(W=W, D_spread=D + extra, extra=extra, fits=nonblock <= W)
    return out


def bound_formula(p, gens, n=None):
    """p + sum_{K>q} (r_K - 1) + r_e - 1 + [free stage after the last linear layer]  (number of steps)"""
    n = (p - 1) // 2 if n is None else n
    e = p - n - 2
    s = sum(r_(K) - 1 for q, K in gens if K > q)
    extra = 0
    if e > 0:
        f, h = fronts(0, e)
        extra = 1 if f[h] == f[h - 1] + 1 else 0
    return p + s + r_(e) - 1 + extra if e > 0 else p + s


if __name__ == '__main__':
    pmax = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    worst = {}
    for kind, gf in (('topdown', gens_topdown), ('bottomup', gens_bottomup)):
        wd = (-1e9, None)
        ws = (-1e9, None)
        wsr = (0, None)
        wdr = (0, None)
        bad_fit = []
        mism = []
        step = int(sys.argv[2]) if len(sys.argv) > 2 else 1
        for p in list(range(4, min(pmax, 3000) + 1)) + list(range(3001, pmax + 1, step)):
            n = (p - 1) // 2
            W = math.ceil(math.sqrt(p)) + 2
            g = gf(n)
            o = schedule(p, g, n, W)
            bf = bound_formula(p, g, n)
            if bf != o['D']:
                mism.append((p, bf, o['D']))
            a = o['D'] - p - 4.5 * math.sqrt(p)
            b = o['D_spread'] - p - 5.5 * math.sqrt(p)
            if a > wd[0]:
                wd = (a, p)
            if b > ws[0]:
                ws = (b, p)
            if (o['D'] - p) / math.sqrt(p) > wdr[0]:
                wdr = ((o['D'] - p) / math.sqrt(p), p)
            if (o['D_spread'] - p) / math.sqrt(p) > wsr[0]:
                wsr = ((o['D_spread'] - p) / math.sqrt(p), p)
            if not o['fits'] or W > math.sqrt(p) + 3:
                bad_fit.append(p)
        print('%s: p=4..%d' % (kind, pmax))
        print('  max of D - p - 4.5 sqrt p = %.3f at p=%s;   max (D-p)/sqrt p = %.3f at p=%s' % (wd + wdr))
        print('  max of D_spread - p - 5.5 sqrt p = %.3f at p=%s;   max (D_spread-p)/sqrt p = %.3f at p=%s' % (ws + wsr))
        print('  p where a non-block step exceeds W = ceil(sqrt p)+2:', bad_fit[:20], len(bad_fit))
        print('  formula/schedule mismatches:', mism[:5], len(mism))
    for p in (10, 20, 30, 50, 66, 100, 130, 1000, 10000):
        n = (p - 1) // 2
        W = math.ceil(math.sqrt(p)) + 2
        for kind, gf in (('topdown', gens_topdown), ('bottomup', gens_bottomup)):
            o = schedule(p, gf(n), n, W)
            print(p, kind, 'gens', o['gens'] if p <= 130 else len(o['gens']), 'D=%d (D-p)/sqrt p=%.2f width=%d nonblock=%d'
                  ' W=%d D_spread=%d (D_spread-p)/sqrt p=%.2f blocks=%d (%.2f p)' % (
                      o['D'], (o['D'] - p) / p ** .5, o['width'], o['nonblock_width'], W, o['D_spread'],
                      (o['D_spread'] - p) / p ** .5, sum(o['block_sizes']), sum(o['block_sizes']) / p))
