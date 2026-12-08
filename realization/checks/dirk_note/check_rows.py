"""Exhaustive tests over F_P of the recurrences in writeup/proof/dirk_bounds.tex (unshifted indices,
iota = 0 and 1), and the numbers in its text. Run: python3 check_rows.py   (one core, under a minute)

Parameters (nodes, diagonal entries, theta, g) run through all of F_P; the remaining unknowns enter linearly.
This is an exact test modulo P, not a proof in characteristic 0.  xi != 0 is scaled to xi = 1."""
import itertools, math
P = 17
inv = [0] + [pow(a, -1, P) for a in range(1, P)]
F = range(P)

def rref(rows):
    rows = [[a % P for a in r] for r in rows]; piv = []; r = 0
    if not rows: return rows, piv
    for c in range(len(rows[0])):
        i = next((i for i in range(r, len(rows)) if rows[i][c]), None)
        if i is None: continue
        rows[r], rows[i] = rows[i], rows[r]
        f = inv[rows[r][c]]; rows[r] = [a*f % P for a in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                f = rows[i][c]; rows[i] = [(a-f*b) % P for a, b in zip(rows[i], rows[r])]
        piv.append(c); r += 1
        if r == len(rows): break
    return rows[:r], piv

def kernel_head(rows, h):
    """projection of the kernel to the first h unknowns, as a reduced basis"""
    n = len(rows[0]); R, piv = rref(rows); ker = []
    for f in [c for c in range(n) if c not in piv]:
        v = [0]*n; v[f] = 1
        for r, c in zip(R, piv): v[c] = -r[f] % P
        ker.append(v[:h])
    return rref(ker)[0] if ker else []

def solve_seq(sigma, xi, lo, hi):
    """X_lo..X_hi with (j-sigma)X_{j+1} = xi X_j, xi != 0: all nonzero, or zero exactly for j <= sigma"""
    s = next((s for s in range(lo, hi) if (s-sigma) % P == 0), None)
    X = {}
    if s is None: X[lo] = 1; start = lo
    else:
        for j in range(lo, s+1): X[j] = 0
        X[s+1] = 1; start = s+1
    for j in range(start, hi): X[j+1] = xi*X[j]*inv[(j-sigma) % P] % P
    for j in range(lo, hi): assert ((j-sigma)*X[j+1]-xi*X[j]) % P == 0
    return X, s

# ---- Lemma "step" ----
def step(iota, M, sigma, k):
    """all (kappa', lambda') for which some (mu, beta) != 0 is possible"""
    X, s = solve_seq(sigma, 1, iota, k+M); out = {}
    js = range(iota, k+1); nv = k+2-iota; h = M+2
    for ka, la in itertools.product(F, F):
        rows = []
        for j in js:
            r1 = [0]*(h+nv); r2 = [0]*(h+nv)
            r1[h+j+1-iota] = 1; r1[h+j-iota] = -ka; r1[0] = -X[j]
            r2[h+j+1-iota] = j+1; r2[h+j-iota] = -la
            for t in range(M+1): r2[1+t] = -X[j+t]
            rows += [r1, r2]
        K = kernel_head(rows, h)
        if K: out[ka, la] = K
    return out, s

cnt = 0; fail_short = {}
for iota in (0, 1):
    for M in (1, 2, 3):
        for sigma in F:
            for short in (0, 1):                # short = 1: one integer j fewer than the lemma asks for
                num = M+3-short
                s_int = sigma if iota <= sigma <= iota+M+1 else None
                j0 = iota if s_int is None else max(iota, s_int-M)
                k = j0+num
                if s_int is None and any((x-sigma) % P == 0 for x in range(iota, k+M)): continue
                assert k+M+2 < P
                out, s = step(iota, M, sigma, k)
                assert s == s_int
                good = out == {(0, 1): [[1, (sigma+2) % P]+[0]*M]}
                if short: fail_short[M] = fail_short.get(M, 0)+(not good)
                else: assert good, (iota, M, sigma, k, out); cnt += 1
print("Lemma step: conclusion holds in", cnt, "cases (iota, M, sigma); with one j fewer it fails in", fail_short)

# ---- passing on: the new sequence is again 'all nonzero' or 'zero exactly for j <= sigma+1' ----
for iota in (0, 1):
    for sigma in F:
        X, s = solve_seq(sigma, 1, iota, iota+8)
        first = (iota-sigma-1)*X[iota] % P        # = xi X_{iota-1}
        if s is not None or sigma == (iota-1) % P: assert first == 0
        else: assert first != 0
print("passing on: X_{iota-1} = 0 iff sigma >= iota-1 is an integer in range (sigma = iota-1: first zero appears)")

# ---- alpha = 0, K = 5 ----
def two_rows(iota, k, y1, y2, ka, la):
    """head (alpha1, alpha2, beta1, beta2) for r_3 with r_1 = y1, r_2 = y2"""
    nv = k+2-iota; rows = []
    for j in range(iota, k+1):
        r1 = [0]*(4+nv); r2 = [0]*(4+nv)
        r1[4+j+1-iota] = 1; r1[4+j-iota] = -ka; r1[0] = -y1[j]; r1[1] = -y2[j]
        r2[4+j+1-iota] = j+1; r2[4+j-iota] = -la; r2[2] = -y1[j]; r2[3] = -y2[j]
        rows += [r1, r2]
    return kernel_head(rows, 4)
bad4 = 0
for iota in (0, 1):
    for K in (4, 5):
        k = K-1+iota
        for l, ka, la in itertools.product(F, F, F):
            y1 = {j: j+1-l for j in range(iota, k+2)}; y2 = {j: 1 for j in range(iota, k+2)}
            triv = rref([[0, 1-ka, 1, l-la]])[0]    # r_3 = r_2
            ok = two_rows(iota, k, y1, y2, ka, la) == triv
            if K == 5: assert ok
            else: bad4 += not ok
print("alpha = 0, K = 5: only r_3 = c r_2 + eigenrow; K = 4: further solutions for", bad4, "parameter values")

# ---- xi = 0 ----
def zero_rule(a):
    return not any(a[i] % P == a[i+1] % P == a[i+2] % P == 0 for i in range(len(a)-2))
for iota in (0, 1):
    for th, K in ((iota+4, 6), (iota+4, 7), (iota+3, 6)):
        k = K-1+iota; sols = set()
        for g, ka, la in itertools.product(F, F, F):
            x = {j: 0 for j in range(iota, k+2)}; x[iota] = g; x[th] = 1
            nv = k+2-iota; rows = []
            for j in range(iota, k+1):              # unknowns mu, beta*, gamma, w
                r1 = [0]*(3+nv); r2 = [0]*(3+nv)
                r1[3+j+1-iota] = 1; r1[3+j-iota] = -ka; r1[0] = -x[j]
                r2[3+j+1-iota] = j+1; r2[3+j-iota] = -la; r2[1] = -x[j]; r2[2] = -x[j+1]
                rows += [r1, r2]
            H = kernel_head(rows, 3)
            if H: sols.add((g, ka, la, tuple(map(tuple, H))))
        if th == iota+3: assert sols == {(0, 0, 0, ((1, th+1, 0),))}, sols
        else: assert sols and all(s[0] == 0 for s in sols)
print("xi = 0: theta = iota+4 forces g = 0; theta = iota+3, K = 6 gives only (rthree) with g = 0")

# ---- Lemma "twice" ----
def alt(a, iota, n):
    """(alpha_1, parameters) solving the recurrence for a_iota.. with n equations"""
    js = range(iota, iota+n); out = []
    for q in F:
        if all((a[j+1]-q*a[j]) % P == 0 for j in js): out.append((0, q, None))
    for t, q in itertools.product(F, F):
        if all(((j+1-t)*a[j+1]-q*a[j]) % P == 0 for j in js): out.append((1, t, q))
    return out
exc = set()
for iota in (0, 1):
    for K in (4, 5, 6):
        k = K-1+iota
        for l in F:
            a = {j: (j+1-l) for j in range(iota, k+1)}
            assert not alt(a, iota, K-1)
        for th, ka in itertools.product(F, F):
            fam = [(1, solve_seq(th-1, 1, iota, k+1)[0])]
            if iota+1 <= th <= k+1:
                for g in F:
                    x = {j: 0 for j in range(iota, k+2)}; x[iota] = g; x[th] = 1; fam.append((0, x))
            for xi, x in fam:
                a = {j: (x[j+1]-ka*x[j]) % P for j in range(iota, k+1)}
                if not zero_rule([a[j] for j in range(iota, k+1)]): continue
                for s in alt(a, iota, K-1):
                    ok = ka == 0 and s == (1, (th-1) % P, xi)
                    if ok and xi == 0: ok = [j for j in a if a[j]] == [th-1]
                    if not ok:
                        assert K == 4 and (xi == 0 or th == iota+3), (iota, K, th, ka, xi, s)
                        exc.add((iota, "xi=0" if xi == 0 else "theta=iota+3"))
print("Lemma twice: holds for K = 4, 5, 6; the exclusions at K = 4 are needed:", sorted(exc))

# ---- dimensions 1,2,3,5,6 (iota = 1) ----
def span_coef(basis, v):
    """coefficients of v in an independent basis, or None"""
    n = len(basis); R, piv = rref([[b[i] for b in basis]+[v[i]] for i in range(len(v))])
    if n in piv: return None
    assert piv == list(range(n)); return [r[n] for r in R]
def A_(v): return v[1:]
def C_(v): return [(i+2)*v[i+1] % P for i in range(len(v)-1)]     # entry i belongs to j = i+1
fi = [inv[math.factorial(i) % P] for i in range(12)]
surv = surv_norule = 0; left = set()
def in_span(basis, v): return len(rref(basis)[0]) == len(rref(basis+[v])[0])
for case, xi in (("S1", 0), ("S1", 1), ("S2", 1)):
    if case == "S1": x = [0 if j < 4 else pow(xi, j-4, P)*fi[j-4] % P for j in range(1, 8)]
    else: x = [fi[j+2] for j in range(1, 8)]
    for ka in range(1, P):
        a = [(x[i+1]-ka*x[i]) % P for i in range(6)]
        for k1, l1 in itertools.product(F, F):
            G = [(p-k1*q) % P for p, q in zip(A_(a), a)]; H = [(p-l1*q) % P for p, q in zip(C_(a), a)]
            B, piv = rref([G, H]); assert len(B) == 2
            for u in [(1, c) for c in F]+[(0, 1)]:
                s3 = [(u[0]*p+u[1]*q) % P for p, q in zip(*B)]; s4 = B[1] if u[0] else B[0]
                # (j+1-th3) s3_{j+1} = xi3 s3_j, j = 1..4
                R, pv = rref([[s3[i+1], s3[i], (i+2)*s3[i+1]] for i in range(4)])
                if 2 in pv: continue
                assert pv == [0, 1]
                th3, xi3 = R[0][2], R[1][2]
                for k3 in F:
                    s2 = [(s3[i+1]-k3*s3[i]) % P for i in range(4)]
                    if not zero_rule(s2) or not alt(dict(enumerate(s2, 1)), 1, 3): continue
                    l3 = (xi3+th3*k3) % P
                    # the sequences of s4, s3, s2 may be dependent for j = 1..4, so run through all kappa', lambda'
                    t4, t3 = s4[:4], s3[:4]
                    okA = [q for q in F if in_span([t3, s2], [(p-q*r) % P for p, r in zip(A_(s4), t4)])]
                    if not okA: continue
                    for q in F:
                        v = [(p-q*r) % P for p, r in zip(C_(s4), t4)]
                        # diagonal rule s4, s3: if lambda' = lambda(s3), then s3 does not occur
                        if not in_span([s2] if q == l3 else [t3, s2], v): continue
                        surv_norule += 1
                        co = span_coef([s3, s4], H)
                        if q == l1 and co[1]: continue               # diagonal rule r1, s4
                        surv += 1
                        left.add((case, xi))
assert surv == 0, (surv, left)
print("dimensions 1,2,3,5,6: no solution; without the rule for r_1 and s_4:", surv_norule)

# ---- numbers ----
def low(p):
    if p <= 4: return [0, 1, 1, 2, 3][p]
    q = p//2; return 3*q-2 if p % 2 else 3*q-4
def main(p):
    q = p//2; return low(p) if p < 12 else (5*q-12 if p % 2 else 5*q-15)
assert [main(p) for p in range(5, 21)] == [4,5,7,8,10,11,13,15,18,20,23,25,28,30,33,35]
zh = [4,5,7,8,10,12,14,15,18,21,24,27,30,34,38,42]; assert all(main(p) <= z for p, z in zip(range(5, 21), zh))
assert [p for p, z in zip(range(5, 21), zh) if main(p) == z] == [5, 6, 7, 8, 9, 12, 13]
ex = [6,7,9,11,13,15,17,19,22,24,27,29,32,34,37,39]; assert all(ex[p-5]-main(p) == 4 for p in range(11, 21))
def dims(iota, kmax):
    d = [0]*(kmax+1)
    for k in range(kmax+1):
        b = max(k-1-iota, 0)
        if k == 5: b = max(b, 4-iota)
        if k >= 6: b = max(b, 2*k-6-iota, d[k-1]+(2 if k-1 >= 6+iota else 1))
        if k >= 2:
            D = 0
            while D*D+3*D+1 < k-1: D += 1
            b = max(b, d[k-2]+D)
        d[k] = b
    return d
def count(p):
    best = None; q = p//2
    for i, h in itertools.product((0, 1), (0, 1)):
        d, e = dims(i, q), dims(h, q)
        if p % 2: n = q+1+d[q]+e[q]+(i == h == 1)
        else: n = max(q+i+d[q]+e[q-1], q+h+e[q]+d[q-1])
        best = n if best is None else min(best, n)
    return best
first = next(p for p in range(13, 200) if count(p) > main(p))
assert all(count(p) == main(p) for p in range(13, first)); print("first improvement by Theorem delta at p =", first)
for q in range(1, 60):
    assert q+q*q//4+(q-1)**2//4 == q*(q+1)//2
    for z in range(0, 70):                       # remark on zeros: d_{j+2} >= d_j + max(j+1-z, 0)
        d = [0, 0]
        for j in range(q): d.append(d[j]+max(j+1-z, 0))
        m = max(q-z, 0); assert d[q] == m*m//4 and q+d[q]+d[q-1] == q+m*(m-1)//2
print("quadratic bounds and the remark on zeros: formulas agree for q < 60")
