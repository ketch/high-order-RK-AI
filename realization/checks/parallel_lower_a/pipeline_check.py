"""Independent check of Proposition 4 of realization/parallel/lower/NOTES.md (checker A).

Written from the statements of Theorem 1 of realization/quadratic/construct/NOTES.md (pipeline), Lemma 1 of
realization/quadratic/lower/NOTES.md (adding a stage) and Theorem 2 of construct (joining), without importing
any project code. Arithmetic modulo a prime P < 2^27 (int64 matrix products in chunks, no overflow).

For each k = T(R) = R(R+1)/2 given on the command line:
  1. builds one part: stage 1 (node 0), then layers n = 1..h, h = k + R - 1; layer n has the stages
     i = f_{n-1}+1..n, stage i with order i and functional psi_n p_i (psi_n = nu J^(h-n), nu random);
     g, m' chosen as in the proof of Theorem 1: for the first stage of a layer from rows of earlier layers,
     otherwise m' = -r_{i-1} and g from rows of earlier layers (generic solve restricted to layers < n);
  2. tracks the structural support of every row of A (union of the supports that the formulas can touch) and
     asserts that a stage of layer n is structurally supported on layers < n (the support claim of Prop. 4(a));
  3. checks from the definitions (closure of the pairs (w(A,C)1, w(J,t)1)) that the part is admissible at k
     and has N1(k) stages;
  4. joins the part with itself (Theorem 2, formulas of its proof), rescales z to 1;
  5. checks from the definitions that the joined method (c = A1) satisfies all caterpillar conditions with
     |w| <= p-1 and not all with |w| <= p (p = 2k+2);
  6. checks the schedule: part 1 stage of layer n at step n, part 2 (reversed) at step h+1+(h-layer); every
     nonzero a_ij has step(j) < step(i) and every structurally possible nonzero as well; number of steps,
     widths, and the longest dependency chain (from the nonzero pattern modulo P).
Usage: python3 pipeline_check.py PRIME SEED K1 K2 ...
"""
import sys, random, math, time
import numpy as np

P = int(sys.argv[1]); SEED = int(sys.argv[2]); KS = [int(a) for a in sys.argv[3:]]
assert P < 2**27
I = np.int64

def mm(A, B):
    A = np.asarray(A, dtype=I) % P; B = np.asarray(B, dtype=I) % P
    out = np.zeros((A.shape[0], B.shape[1]), dtype=I)
    for s in range(0, A.shape[1], 256):            # 256 * P^2 < 2^63
        out = (out + A[:, s:s+256] @ B[s:s+256, :]) % P
    return out

def inv(a):
    a = int(a) % P; assert a != 0, "division by zero mod P"; return pow(a, P - 2, P)

def rref(M):
    M = np.asarray(M, dtype=I) % P; M = M.copy(); piv = []; r = 0
    for j in range(M.shape[1]):
        if r == M.shape[0]: break
        nz = np.nonzero(M[r:, j])[0]
        if len(nz) == 0: continue
        q = r + int(nz[0]); M[[r, q]] = M[[q, r]]; M[r] = M[r] * inv(M[r, j]) % P
        col = M[:, j].copy(); col[r] = 0; idx = np.nonzero(col)[0]
        if len(idx): M[idx] = (M[idx] - (col[idx, None] * M[r][None, :]) % P) % P
        piv.append(j); r += 1
    return M[:r], piv

def solve_left(G, t):
    """y with y G = t (G: m x L, t: L); asserts existence"""
    m = G.shape[0]
    aug = np.concatenate([np.asarray(G, dtype=I).T % P, np.asarray(t, dtype=I).reshape(-1, 1) % P], 1)
    R, piv = rref(aug)
    assert m not in piv, "functional not available"
    y = np.zeros(m, dtype=I)
    for row, j in zip(R, piv): y[j] = row[m]
    assert not ((mm(y[None, :], G)[0] - t) % P).any()
    return y

def T(m): return m * (m + 1) // 2
def rr(i):
    x = 0
    while T(x) < i: x += 1
    return x
def N1(k): return 1 + sum(rr(i) for i in range(1, k + 1)) + T(rr(k) - 1)

# ---------- pairs (column, polynomial): closure under A -> (A, J) and C -> (C, t) ----------
def pair_basis(A, c, z, L):
    """rref basis of span{(w(A,C)z, coefficients of w(J,t)1) : |w| <= L}, columns ordered x first"""
    n = len(A); w = L + 1
    ivd = np.array([0] + [inv(d) for d in range(1, w + 1)], dtype=I)
    v0 = np.zeros((1, n + w), dtype=I); v0[0, :n] = z; v0[0, n] = 1
    basis, piv = rref(v0); new = basis.copy()
    for lev in range(1, L + 1):
        x, q = new[:, :n], new[:, n:]
        Jq = np.zeros_like(q); Jq[:, 1:] = q[:, :-1] * ivd[1:w] % P
        tq = np.zeros_like(q); tq[:, 1:] = q[:, :-1]
        assert not q[:, -1].any() or lev == 0
        cand = np.concatenate([np.concatenate([mm(A, x.T).T, Jq], 1),
                               np.concatenate([x * c[None, :] % P, tq], 1)])
        allr, allpiv = rref(np.concatenate([basis, cand]))
        newdim = len(allpiv) - len(piv)
        # new directions: reduce cand modulo old basis
        red = cand.copy()
        for row, j in zip(basis, piv):
            f = red[:, j].copy()
            red = (red - (f[:, None] * row[None, :]) % P) % P
        new, _ = rref(red); assert len(new) == newdim
        basis, piv = allr, allpiv
    return basis, piv

def admissible_coeff_rows(A, c, e):
    """asserts admissibility at e (the map column -> polynomial is well defined on E_e), returns B (e+1 x n) with
    B x = coefficients of the polynomial of x for x in E_e"""
    n = len(A); basis, piv = pair_basis(A, c, np.ones(n, dtype=I), e)
    assert all(j < n for j in piv), "not admissible"
    X = basis[:, :n]; Q = basis[:, n:]
    B = np.array([solve_left(X.T, Q[:, d]) for d in range(e + 1)], dtype=I)
    return B

def caterpillar(A, b, L):
    """all b w 1 = int_0^1 w(J,t)1 for |w| <= L ?"""
    n = len(A); c = mm(A, np.ones((n, 1), dtype=I))[:, 0]
    basis, piv = pair_basis(A, c, np.ones(n, dtype=I), L)
    hq = np.array([inv(d + 1) for d in range(L + 1)], dtype=I)
    lhs = mm(basis[:, :n], b.reshape(-1, 1))[:, 0]; rhs = mm(basis[:, n:], hq.reshape(-1, 1))[:, 0]
    return not ((lhs - rhs) % P).any()

# ---------- one part (Theorem 1 of construct, with the choices of its proof) ----------
def build_part(k, rng):
    R = rr(k); h = k + R - 1
    f = [0] * (h + 1)
    for n in range(1, h + 1): f[n] = min(k, sum(1 for i in range(1, n + 1) if i + rr(i) - 1 <= n))
    assert f[h] == k
    N = 1 + sum(n - f[n - 1] for n in range(1, h + 1)); assert N == N1(k), (N, N1(k))
    nu = [rng.randrange(1, P) for _ in range(h + 1)]
    A = np.zeros((N, N), dtype=I); c = np.zeros(N, dtype=I); z = np.zeros(N, dtype=I); z[0] = 1
    layer = [0] * N; SA = [set() for _ in range(N)]           # SA: structural support of row s of A
    BIG = 10**6
    e0 = np.zeros(h + 2, dtype=I); e0[0] = 1; v0 = np.zeros(N, dtype=I); v0[0] = 1
    rows = [dict(order=BIG, fun=e0, vec=v0, layer=0, supp={0})]
    used = {0}; s = 1
    for n in range(1, h + 1):
        psi = np.array([nu[d + h - n] * math.factorial(d) % P * inv(math.factorial(d + h - n) % P) % P
                        for d in range(n + 1)], dtype=I)
        first = f[n - 1] + 1
        xs = {}
        for i in range(first, n + 1):
            while True:
                x = rng.randrange(1, P)
                if x not in used: used.add(x); xs[i] = x; break
        F = {n: psi}                                         # F[i] = psi_n p_i on P_i
        for i in range(n, first - 1, -1):
            g_ = F[i]; F[i - 1] = (g_[1:] - xs[i] * g_[:-1]) % P
        prev = None
        for i in range(first, n + 1):
            x = xs[i]; nup = F[i]
            tg = np.array([nup[d + 1] * inv(d + 1) % P for d in range(i)], dtype=I)   # nu' J on P_{i-1}
            tm = (-F[i - 1]) % P                                                       # -nu'(t - x) on P_{i-1}
            cand = [r for r in rows if r['layer'] < n and r['order'] >= i - 1]
            G = np.array([r['fun'][:i] for r in cand], dtype=I)
            V = np.array([r['vec'] for r in cand], dtype=I)
            yg = solve_left(G, tg); g = mm(yg[None, :], V)[0]
            sg = set().union(*[r['supp'] for r, y in zip(cand, yg) if y])
            if prev is None:
                assert i - 1 == f[n - 1]
                ym = solve_left(G, tm); mp = mm(ym[None, :], V)[0]
                sm = set().union(*[r['supp'] for r, y in zip(cand, ym) if y])
            else:
                assert prev['order'] >= i - 1 and not ((prev['fun'][:i] - F[i - 1]) % P).any()
                mp = (-prev['vec']) % P; sm = set(prev['supp'])
            assert not mp[s:].any() and not g[s:].any()
            m = np.zeros(N, dtype=I)
            for u in range(s):
                if mp[u]: m[u] = mp[u] * inv(int(c[u]) - x) % P
            rowA = (g + mm(m[None, :], A)[0]) % P
            zs = (int(nup[0]) + int(mm(m[None, :], z.reshape(-1, 1))[0, 0])) % P
            assert zs != 0, "z_s = 0"
            A[s] = rowA; c[s] = x; z[s] = zs; layer[s] = n
            SA[s] = set(sg)
            for u in sm: SA[s] |= SA[u]
            assert all(layer[u] < n for u in SA[s]), "structural same-layer dependency"
            assert all(u in SA[s] for u in np.nonzero(rowA)[0]), "nonzero outside structural support"
            vec = (-m) % P; vec[s] = 1
            rec = dict(order=i, fun=nup, vec=vec, layer=n, supp={s} | sm)
            rows.append(rec); prev = rec; s += 1
        # front after layer n: rows of order >= f_n span P_{f_n}^*
        G = np.array([r['fun'][:f[n] + 1] for r in rows if r['order'] >= f[n]], dtype=I)
        assert len(rref(G)[1]) == f[n] + 1, ("front", n, f[n])
    assert s == N
    # Az = Cz, then rescale to z = 1
    assert not ((mm(A, z.reshape(-1, 1))[:, 0] - c * z) % P).any()
    zi = np.array([inv(v) for v in z], dtype=I)
    An = (A * z[None, :] % P) * zi[:, None] % P
    assert not ((mm(An, np.ones((N, 1), dtype=I))[:, 0] - c) % P).any()
    widths = [layer.count(l) for l in range(h + 1)]
    return An, c, layer, SA, h, widths

# ---------- joining (Theorem 2 of construct) ----------
def join(A1, c1, e1, Ab, cb, e2, rng):
    n1, n2 = len(A1), len(Ab)
    while True:
        h1, h2 = rng.randrange(1, P), rng.randrange(1, P)
        x1 = c1 * h1 % P; x2 = (1 - cb * h2) % P
        if len(set(map(int, x1))) == n1 and len(set(map(int, x2))) == n2 and not set(map(int, x1)) & set(map(int, x2)): break
    A1 = A1 * h1 % P; At = Ab * h2 % P
    B1 = admissible_coeff_rows(A1, x1, e1); Bt = admissible_coeff_rows(At, cb * h2 % P, e2)
    Pi = np.eye(n2, dtype=I)[::-1]
    A2 = mm(mm(Pi, At.T), Pi); c2 = mm(Pi, x2.reshape(-1, 1))[:, 0]
    # y(t^m) = Pi * sum_d <(1-t)^d t^m> Bt_d^T,  <(1-t)^d t^m> = d! m! / (d+m+1)!
    F = math.factorial
    beta = np.array([[F(d) * F(m) % P * inv(F(d + m + 1) % P) % P for m in range(e1 + 2)] for d in range(e2 + 1)], dtype=I)
    Y = mm(Pi, mm(Bt.T, beta))                                     # n2 x (e1+2)
    # J phi(x) - phi(A1 x) and t phi(x) - phi(C1 x) as (e1+2) x n1 coefficient matrices
    JB = np.zeros((e1 + 2, n1), dtype=I); TB = np.zeros((e1 + 2, n1), dtype=I)
    for d in range(e1 + 1): JB[d + 1] = B1[d] * inv(d + 1) % P; TB[d + 1] = B1[d]
    BA = np.zeros((e1 + 2, n1), dtype=I); BA[:e1 + 1] = mm(B1, A1)
    BC = np.zeros((e1 + 2, n1), dtype=I); BC[:e1 + 1] = B1 * x1[None, :] % P
    X0 = mm(Y, (JB - BA) % P); Rm = mm(Y, (TB - BC) % P)
    W = np.array([[Rm[i, j] * inv(int(c2[i]) - int(x1[j])) % P for j in range(n1)] for i in range(n2)], dtype=I)
    X = (X0 + mm(W, A1) - mm(A2, W)) % P
    A = np.zeros((n1 + n2, n1 + n2), dtype=I); A[:n1, :n1] = A1; A[n1:, n1:] = A2; A[n1:, :n1] = X
    z = np.concatenate([np.ones(n1, dtype=I), mm(W, np.ones((n1, 1), dtype=I))[:, 0]])
    b2 = np.ones(n2, dtype=I)
    hq = np.array([inv(d + 1) for d in range(e1 + 1)], dtype=I)
    b1 = (mm(hq[None, :], B1)[0] - mm(b2[None, :], W)[0]) % P
    b = np.concatenate([b1, b2]); cc = np.concatenate([x1, c2])
    assert not ((mm(A, z.reshape(-1, 1))[:, 0] - cc * z) % P).any(), "Az != Cz"
    nz0 = int((z == 0).sum()); assert nz0 == 0, f"{nz0} z_s = 0 (repair needed)"
    zi = np.array([inv(v) for v in z], dtype=I)
    Af = (A * z[None, :] % P) * zi[:, None] % P; bf = b * z % P
    return Af, bf

def longest_chain(A):
    n = len(A); lev = [0] * n
    for i in range(n):
        js = np.nonzero(A[i, :i])[0]
        lev[i] = max((lev[j] + 1 for j in js), default=0)
    return max(lev) + 1

def save(A, b, fname, header):
    with open(fname, 'w') as fh:
        fh.write(header)
        for i in range(len(A)):
            for j in range(i):
                if A[i, j]: fh.write(f"a {i+1} {j+1} {int(A[i, j])}\n")
        for i in range(len(b)): fh.write(f"b {i+1} {int(b[i])}\n")

rng = random.Random(SEED)
for k in KS:
    t0 = time.time(); R = rr(k); assert T(R) == k
    A1, c1, layer, SA, h, widths = build_part(k, rng)
    n1 = len(A1)
    Badm = admissible_coeff_rows(A1, c1, k)                        # admissible at k (from the definition)
    A, b = join(A1, c1, k, A1, c1, k, rng)
    p = 2 * k + 2; n = len(A)
    ok_p = caterpillar(A, b, p - 1); ok_p1 = caterpillar(A, b, p)
    # schedule
    step = list(layer) + [h + 1 + (h - layer[n1 - 1 - i]) for i in range(n1)]
    # structural support of the joined method: part 1 rows SA; part 2 (reflection) row i ~ column n1-1-i of part 1;
    # X block unrestricted (all of part 1)
    struct_ok = True
    for i in range(n1):
        for u in SA[i]: struct_ok &= step[u] < step[i]
    for i in range(n1):                                            # part 2, stage n1+i, reversed original stage q
        q = n1 - 1 - i
        for qq in range(n1):                                       # A2[i][j] = A1[n1-1-j][q] structurally possible iff q in SA[n1-1-j]
            if q in SA[qq]:
                j = n1 - 1 - qq; struct_ok &= step[n1 + j] < step[n1 + i]
        struct_ok &= all(step[u] < step[n1 + i] for u in range(n1))
    num_ok = all(step[j] < step[i] for i in range(n) for j in np.nonzero(A[i, :i])[0])
    D = max(step) + 1; wd = [step.count(t) for t in range(D)]
    lc = longest_chain(A)
    print(f"R={R} k={k} p={p}: part {n1} stages (N1 = {N1(k)}), h = {h} layers, layer widths {widths}; joined {n} stages; "
          f"caterpillar |w|<=p-1: {ok_p}, |w|<=p: {ok_p1}; schedule valid (nonzeros mod P): {num_ok}, (structural): {struct_ok}; "
          f"steps {D} (p+2R-2 = {p + 2*R - 2}); max width {max(wd)}; widths {wd}; longest chain mod P {lc} [{time.time()-t0:.1f}s]", flush=True)
    save(A, b, f"methods/s{n}_linp{p}_pipeline_R{R}_P{P}_seed{SEED}.txt",
         f"# joined pipeline (construct Theorems 1-2), R={R}, k={k}, linear order {p} (caterpillar conditions |w|<={p-1} hold "
         f"exactly modulo P={P}, |w|<={p} fail); entries are residues modulo P; c = A1; schedule step(i) = layer for part 1, "
         f"h+1+(h-layer) for part 2; built by pipeline_check.py seed {SEED}\n")
