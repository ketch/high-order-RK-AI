"""Exhaustive search over chain skeletons with free b: is there a skeleton with at most BUDGET non-root stages
(chains of length <= p-1, so a schedule in p steps on ceil(BUDGET/(p-1)) processors by McNaughton) whose order-p
conditions (linear in b) are consistent?
Usage: python3 exhaust.py p {cl|lin} BUDGET KINDS NLIST [MAXPRINT]
Library: one chain type per (kind, H) (H = 1/n, or 'H5/7' for H itself), lengths 0..p-1; a skeleton picks a length
for each type (prefixes). Euler chains of length 1 duplicate the midpoint chain of the same H, so an Euler chain is
not used with length 1, and an Euler and a midpoint chain with the same H are not both used (shared first stage;
see NOTES). Monotonicity (more stages never hurt) means only totals == BUDGET are tested; order p needs depth p, so every
skeleton tested has a chain of length p-1 (loop over the first such chain type t0).
Exact reduction: rows of [Phi | g] restricted to a row basis (mod prime) keep all column relations, so each test is
a rank test in dimension d = rank [Phi_lib | g]."""
import sys, numpy as np, skel, time
from fractions import Fraction as Fr
import numba

Q = skel.Q
p = int(sys.argv[1]); lin = sys.argv[2] == 'lin'; budget = int(sys.argv[3])
kinds = sys.argv[4].split(','); Ns = sys.argv[5].split(',')
maxprint = int(sys.argv[6]) if len(sys.argv) > 6 else 20
L = p - 1
Hs = [Fr(n[1:]) if n.startswith('H') else Fr(1, int(n)) for n in Ns]
lib = [(k, H, L) for k in kinds for H in Hs]
A, where = skel.build_A(lib)
T = skel.trees_upto(p, caterpillar=lin)
M = np.concatenate([skel.phi_mod(A, T), skel.rhs_mod(T)[:, None]], axis=1) % Q


def row_basis(M):
    """indices of a maximal set of independent rows of M mod Q"""
    B = M.T.copy()  # columns = rows of M; do column-pivot elimination on rows of B^T == pick pivot rows of M
    Mt = M.copy()
    nr, nc = Mt.shape
    chosen = []
    # greedy: incremental echelon basis of row vectors
    basis = np.zeros((0, nc), dtype=np.int64); pivc = []
    for i in range(nr):
        v = Mt[i].copy()
        for k, c in enumerate(pivc):
            if v[c]:
                v = (v - v[c] * basis[k]) % Q
        nz = np.nonzero(v)[0]
        if len(nz):
            c = nz[0]; v = (v * pow(int(v[c]), Q - 2, Q)) % Q
            # keep basis reduced at column c
            for k in range(len(pivc)):
                if basis[k, c]:
                    basis[k] = (basis[k] - basis[k, c] * v) % Q
            basis = np.vstack([basis, v]); pivc.append(c); chosen.append(i)
            if len(chosen) == nc:
                break
    return chosen


rows = row_basis(M)
d = len(rows)
V = np.ascontiguousarray(M[rows][:, :-1].T)  # stages x d
g = np.ascontiguousarray(M[rows][:, -1])
print(f'p={p} {"linear" if lin else "classical"} budget {budget}: library {len(lib)} chains, {len(A)} stages, '
      f'd = rank[Phi|g] = {d}, rank Phi = {skel.rank_mod(M[rows][:, :-1])}', flush=True)
idx = {(ci, j): i for i, (ci, j) in enumerate(where) if ci >= 0}
K = len(lib)
stage_of = np.full((K, L + 1), -1, dtype=np.int64)
for (ci, j), i in idx.items():
    stage_of[ci, j] = i
kind_of = [k for k, H, _ in lib]
partner = np.full(K, -1, dtype=np.int64)  # mid <-> eul with same H
for a in range(K):
    for b in range(K):
        if a != b and lib[a][1] == lib[b][1]:
            partner[a] = b
is_eul = np.array([k == 'eul' for k in kind_of])


@numba.njit(cache=True)
def insert(basis, piv, r, v, Q):
    # reduce v against basis rows 0..r-1 (pivot columns piv); if nonzero, add as row r; return new rank
    w = v.copy()
    for k in range(r):
        c = piv[k]
        f = w[c]
        if f != 0:
            for j in range(w.shape[0]):
                w[j] = (w[j] - f * basis[k, j]) % Q
    for c in range(w.shape[0]):
        if w[c] != 0:
            # normalize
            inv = 1
            e = Q - 2; base = w[c]
            while e > 0:
                if e & 1:
                    inv = inv * base % Q
                base = base * base % Q
                e >>= 1
            for j in range(w.shape[0]):
                w[j] = w[j] * inv % Q
            basis[r] = w
            piv[r] = c
            return r + 1
    return r


@numba.njit(cache=True)
def in_span(basis, piv, r, g, Q):
    w = g.copy()
    for k in range(r):
        c = piv[k]
        f = w[c]
        if f != 0:
            for j in range(w.shape[0]):
                w[j] = (w[j] - f * basis[k, j]) % Q
    for j in range(w.shape[0]):
        if w[j] != 0:
            return False
    return True


@numba.njit(cache=True)
def dfs(V, g, stage_of, is_eul, partner, K, L, budget, Q, out, maxout, t0):
    d = V.shape[1]
    # stack of bases per depth
    bases = np.zeros((K + 1, d, d), dtype=np.int64)
    pivs = np.zeros((K + 1, d), dtype=np.int64)
    ranks = np.zeros(K + 1, dtype=np.int64)
    m = np.zeros(K, dtype=np.int64)
    # root stage
    r0 = insert(bases[0], pivs[0], 0, V[0], Q)
    ranks[0] = r0
    count = 0
    nfound = 0
    # iterative DFS over types t = 0..K-1 choosing m[t]
    t = 0
    m[0] = -1
    tot = np.zeros(K + 1, dtype=np.int64)
    while t >= 0:
        m[t] += 1
        # constraints
        ok = True
        if t == t0 and m[t] < L:
            m[t] = L  # the forced chain of length L = p-1 (depth p is necessary for order p)
        mx = L - 1 if t < t0 else L  # chains before t0 shorter than L: each skeleton counted once
        if m[t] > mx or tot[t] + m[t] > budget:
            ok = False
        if ok and m[t] >= 1 and is_eul[t] and m[t] == 1:
            m[t] += 1  # skip eul length 1
            if m[t] > mx or tot[t] + m[t] > budget:
                ok = False
        if ok and m[t] >= 1 and partner[t] >= 0 and partner[t] < t and m[partner[t]] > 0:
            ok = False
        if ok and t == t0 and m[t] != L:
            ok = False
        if not ok:
            m[t] = -1
            t -= 1
            continue
        # build basis for depth t+1: copy depth t, add stages 1..m[t] of type t
        bases[t + 1] = bases[t]
        pivs[t + 1] = pivs[t]
        r = ranks[t]
        for j in range(1, m[t] + 1):
            r = insert(bases[t + 1], pivs[t + 1], r, V[stage_of[t, j]], Q)
        ranks[t + 1] = r
        tot[t + 1] = tot[t] + m[t]
        if t == K - 1:
            if tot[t + 1] == budget:
                count += 1
                if in_span(bases[t + 1], pivs[t + 1], r, g, Q):
                    if nfound < maxout:
                        out[nfound] = m
                    nfound += 1
            continue
        # remaining capacity check: can we still reach budget?
        t += 1
        m[t] = -1
    return count, nfound


out = np.zeros((maxprint, K), dtype=np.int64)
t0_ = time.time()
count = 0; nfound = 0
for t0 in range(K):
    o2 = np.zeros((maxprint, K), dtype=np.int64)
    c1, n1 = dfs(V, g, stage_of, is_eul, partner, K, L, budget, Q, o2, maxprint, t0)
    for row in o2[:min(n1, maxprint)]:
        if nfound < maxprint:
            out[nfound] = row
        nfound += 1
    count += c1
    print(f'  chain of length {L}: {lib[t0][0]} H={lib[t0][1]}: {c1} skeletons, {n1} feasible ({time.time() - t0_:.1f} s)',
          flush=True)
print(f'tested {count} skeletons with {budget} non-root stages and a chain of length {L} in {time.time() - t0_:.1f} s; '
      f'feasible: {nfound}')
for row in out[:min(nfound, maxprint)]:
    print('  ', [(lib[i][0], str(lib[i][1]), int(row[i])) for i in range(K) if row[i]])
