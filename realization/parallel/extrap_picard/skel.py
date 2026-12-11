"""Chain skeletons (extrapolation-type tableaux) with free weights b: order conditions are linear in b.

A *chain* (kind, H, m) is a sequence of m stages started from stage 1 (y0):
  kind 'mid' (explicit midpoint / Gragg):  Y_1 = y0 + H k_0,  Y_j = Y_{j-2} + 2H k_{j-1}  (Y_0 = y0, k_0 = f(y0))
  kind 'eul' (explicit Euler):              Y_j = Y_{j-1} + H k_{j-1}
Stage 1 (y0) is shared by all chains. With step h = 1, the tableau row of Y_j lists these coefficients.
A skeleton = list of chains; the tableau has 1 + sum(m) stages, depth 1 + max(m), and McNaughton's wrap-around rule
schedules it in D steps on ceil(sum(m) / (D-1)) processors whenever max(m) <= D-1.
Order p with free b: b . Phi(t) = 1/gamma(t) for all rooted trees t with |t| <= p (or only caterpillar trees for
linear order). Feasibility is tested modulo a prime Q (rank of [Phi | g] = rank of Phi), confirmed over Q by
`exact_solve`.
"""
from fractions import Fraction as Fr
import numpy as np

Q = 67108859  # prime < 2^26: products of two residues < 2^52 fit in int64


def trees_upto(p, caterpillar=False):
    """Rooted trees of order <= p as (order, children tuple of indices, gamma); children sorted (non-increasing
    index). caterpillar: keep only trees in which every vertex has at most one non-leaf child (indices remapped)."""
    T = [(1, (), 1)]
    byord = {1: [0]}
    for n in range(2, p + 1):
        byord[n] = []

        def rec(rem, maxidx, acc):
            if rem == 0:
                yield tuple(acc)
                return
            for o in range(min(rem, n - 1), 0, -1):
                for idx in byord[o]:
                    if idx <= maxidx:
                        acc.append(idx)
                        yield from rec(rem - o, idx, acc)
                        acc.pop()
        for ch in rec(n - 1, 10 ** 9, []):
            g = n
            for c in ch:
                g *= T[c][2]
            T.append((n, ch, g))
            byord[n].append(len(T) - 1)
    if not caterpillar:
        return T
    cat = []
    for (n, ch, g) in T:
        cat.append(sum(1 for c in ch if T[c][0] > 1) <= 1 and all(cat[c] for c in ch))
    new = {}
    out = []
    for i, (n, ch, g) in enumerate(T):
        if cat[i]:
            new[i] = len(out)
            out.append((n, tuple(new[c] for c in ch), g))
    return out


def chain_rows(kind, H, m):
    """Rows of the chain stages: list of dicts {stage_offset: coeff}; offset 0 = y0's k_0, offset j = k_j of this chain
    (k_j = f(Y_j), j = 1..m). Row j-1 gives Y_j - y0."""
    rows = []
    if kind == 'eul':
        for j in range(1, m + 1):
            rows.append({i: H for i in range(j)})
    elif kind == 'mid':
        prev = {0: {}, 1: {0: H}}
        for j in range(1, m + 1):
            if j == 1:
                r = {0: H}
            else:
                r = dict(prev[j - 2])
                r[j - 1] = r.get(j - 1, 0) + 2 * H
            prev[j] = r
            rows.append(r)
    else:
        raise ValueError(kind)
    return rows


def build_A(chains):
    """Exact tableau A (list of lists of Fractions) of a skeleton; returns A, stage map [(chain, position)]."""
    s = 1 + sum(m for _, _, m in chains)
    A = [[Fr(0)] * s for _ in range(s)]
    where = [(-1, 0)]
    base = 1
    for ci, (kind, H, m) in enumerate(chains):
        rows = chain_rows(kind, Fr(H), m)
        for j, r in enumerate(rows):
            i = base + j
            for off, v in r.items():
                col = 0 if off == 0 else base + off - 1
                A[i][col] += v
            where.append((ci, j + 1))
        base += m
    return A, where


def levels(A):
    s = len(A)
    lev = [0] * s
    for i in range(s):
        lev[i] = max((lev[j] + 1 for j in range(i) if A[i][j] != 0), default=0)
    return lev


def modq(x):
    x = Fr(x)
    return (x.numerator % Q) * pow(x.denominator % Q, Q - 2, Q) % Q


def phi_mod(A, T):
    """Phi[t, i] mod Q for all trees; A given exactly."""
    s = len(A)
    Am = np.array([[modq(v) for v in row] for row in A], dtype=np.int64)
    nT = len(T)
    Phi = np.zeros((nT, s), dtype=np.int64)
    APhi = np.zeros((nT, s), dtype=np.int64)
    for t, (n, ch, g) in enumerate(T):
        v = np.ones(s, dtype=np.int64)
        for c in ch:
            v = (v * APhi[c]) % Q
        Phi[t] = v
        APhi[t] = matvec(Am, v)
    return Phi


def matvec(Am, v):
    # entries < 2^26; accumulate in chunks of 1024 to stay below 2^63
    s = Am.shape[1]
    out = np.zeros(Am.shape[0], dtype=np.int64)
    for k in range(0, s, 1024):
        out = (out + (Am[:, k:k + 1024] * v[k:k + 1024]).sum(axis=1) % Q) % Q
    return out


def rhs_mod(T):
    return np.array([pow(g % Q, Q - 2, Q) for (n, ch, g) in T], dtype=np.int64)


def rank_mod(M):
    M = M.copy() % Q
    nr, nc = M.shape
    r = 0
    for c in range(nc):
        if r == nr:
            break
        nz = np.nonzero(M[r:, c])[0]
        if len(nz) == 0:
            continue
        piv = r + nz[0]
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), Q - 2, Q)
        M[r] = (M[r] * inv) % Q
        f = M[:, c].copy()
        f[r] = 0
        nzr = np.nonzero(f)[0]
        if len(nzr):
            M[nzr] = (M[nzr] - (f[nzr, None] * M[r][None, :]) % Q) % Q
        r += 1
    return r


def project(M, k, seed=0):
    """Random projection R M (k rows) mod Q, preserving rank w.h.p. when k >= rank."""
    rng = np.random.default_rng(seed)
    R = rng.integers(0, Q, size=(k, M.shape[0]), dtype=np.int64)
    out = np.zeros((k, M.shape[1]), dtype=np.int64)
    for a in range(0, M.shape[0], 512):
        blk = M[a:a + 512]
        # (k x 512) @ (512 x nc): products < 2^52, 512 terms < 2^61
        out = (out + (R[:, a:a + 512] @ blk) % Q) % Q
    return out


def feasible(PhiG, cols):
    """PhiG = [Phi | g] (possibly projected); cols = stage indices used. Returns (rank Phi_S, consistent)."""
    sub = PhiG[:, list(cols)]
    r1 = rank_mod(sub)
    r2 = rank_mod(np.concatenate([sub, PhiG[:, -1:]], axis=1))
    return r1, r1 == r2


def exact_solve(A, T, cols=None):
    """Exact b over Q supported on cols (default all stages) with b.Phi(t) = 1/gamma(t) for all trees in T.
    Returns (b or None, rank, nullity). Free variables set to 0 (least-index pivoting)."""
    s = len(A)
    cols = list(range(s)) if cols is None else list(cols)
    # exact Phi on cols
    APhi = {}
    rows = []
    for t, (n, ch, g) in enumerate(T):
        v = [Fr(1)] * s
        for c in ch:
            av = APhi[c]
            v = [x * y for x, y in zip(v, av)]
        APhi[t] = [sum((A[i][j] * v[j] for j in range(i) if A[i][j] != 0), Fr(0)) for i in range(s)]
        rows.append(([v[j] for j in cols], Fr(1, g)))
    piv = {}
    consistent = True
    for row, r in rows:
        row = list(row)
        for c, (prow, pr) in piv.items():
            f = row[c]
            if f != 0:
                row = [x - f * y for x, y in zip(row, prow)]
                r = r - f * pr
        nz = [c for c in range(len(cols)) if row[c] != 0]
        if not nz:
            if r != 0:
                consistent = False
                break
            continue
        c = nz[0]
        f = row[c]
        row = [x / f for x in row]
        r = r / f
        for c2 in list(piv):
            prow, pr = piv[c2]
            g2 = prow[c]
            if g2 != 0:
                piv[c2] = ([x - g2 * y for x, y in zip(prow, row)], pr - g2 * r)
        piv[c] = (row, r)
    if not consistent:
        return None, len(piv), None
    b = [Fr(0)] * s
    for c, (prow, pr) in piv.items():
        b[cols[c]] = pr
    return b, len(piv), len(cols) - len(piv)


def exact_order_report(A, b, T):
    """Returns dict order -> (number of trees, number violated) using exact arithmetic."""
    s = len(A)
    APhi = {}
    rep = {}
    for t, (n, ch, g) in enumerate(T):
        v = [Fr(1)] * s
        for c in ch:
            av = APhi[c]
            v = [x * y for x, y in zip(v, av)]
        APhi[t] = [sum((A[i][j] * v[j] for j in range(i) if A[i][j] != 0), Fr(0)) for i in range(s)]
        val = sum((bi * vi for bi, vi in zip(b, v) if bi != 0), Fr(0))
        tot, bad = rep.get(n, (0, 0))
        rep[n] = (tot + 1, bad + (val * g != 1))
    return rep


def mcnaughton(chains, D):
    """Wrap-around schedule of the chains into steps 1..D-1; returns step per stage (stage 0 at step 0) and the
    number of processors. Requires every chain length <= D-1."""
    L = D - 1
    assert all(m <= L for _, _, m in chains)
    steps = [0]
    proc = 0
    pos = 0  # next free slot index on processor `proc`, slots 0..L-1 = steps 1..L
    for kind, H, m in chains:
        if pos + m <= L:
            steps += [1 + pos + j for j in range(m)]
            pos += m
            if pos == L:
                proc += 1
                pos = 0
        else:
            first = L - pos  # slots left on current processor (late steps)
            rest = m - first  # these go first, on the next processor at early steps
            # chain order: early part (next processor, steps 1..rest), then late part (this processor)
            early = [1 + j for j in range(rest)]
            late = [1 + pos + j for j in range(first)]
            steps += early + late
            proc += 1
            pos = rest
    nproc = proc + (1 if pos > 0 else 0)
    return steps, nproc


def check_schedule(A, steps):
    s = len(A)
    for i in range(s):
        for j in range(i):
            if A[i][j] != 0 and not steps[j] < steps[i]:
                return False
    return True


def write_method(path, A, b, header_lines):
    s = len(A)
    with open(path, 'x') as f:
        for h in header_lines:
            f.write('# ' + h + '\n')
        for i in range(s):
            for j in range(i):
                if A[i][j] != 0:
                    f.write(f'a {i + 1} {j + 1} {A[i][j]}\n')
        for i in range(s):
            f.write(f'b {i + 1} {b[i]}\n')
