"""Independent check of the matrix part of Thm 4.3 (blueprint Sec. 2.4-2.6), not using
order1975_engine.py / order1975_products.py.

Part 1 (literal matrices, exact random rationals): build Butcher's U_1,V_1,U_2,V_2,U_3 and V_3
(printed, two readings of row k=1 of the last line; and the blueprint's corrected V_3) from the
printed index formulas ([R] pp.311-314, Butcher 1-based stages 2..s), and compare the literal
product U V with the formal product b^T X Y d summed over ALL stages.  For pair 3 we set c_3 = 0
(case (iii)).  Also checks the pivot (staircase) structure of the last r rows/columns on the stage
set actually used, and the pivot values against the blueprint's table.

Part 2 (formal products under the (m,n)-conditions): rows/columns as word combinations; entries
expanded into words; words with |w|+2 <= p replaced by the polynomial-model value
(int_0^1 (1-x)^n/n! (w x^m/m!) dx, computed by polynomial arithmetic), others kept as unknowns.
For every pair (s,p) with 5 <= p <= PMAX, p+2 <= 2s <= 3p-5, and several (m,n):
  - upper-left block = Butcher's H (H3 for the corrected pair 3), others zero where determined;
  - list undetermined entries; check they lie in the lower-right block with t+t' >= p-4, that
    they really contain beyond-order words (so Butcher's 'r(t) <= p for every t' fails), and that
    the rank count 2(q+r) - (s-2) > q + (#rows of the lower-right block with undetermined entries).
"""
import random, sys
from fractions import Fraction as Fr
from math import factorial, comb

random.seed(1975)
PMAX = 40


def rnd():
    return Fr(random.randint(-9, 9), random.randint(1, 5))


# ---------------------------------------------------------------- Part 1
def scheme(N, c1zero=False):
    c = [rnd() for _ in range(N)]
    d = [rnd() for _ in range(N)]
    b = [rnd() for _ in range(N)]
    a = [[rnd() if j < i else Fr(0) for j in range(N)] for i in range(N)]
    if c1zero:
        c[1] = Fr(0)
    return c, d, a, b


def Av(a, v):
    N = len(v)
    return [sum((a[i][j] * v[j] for j in range(i)), Fr(0)) for i in range(N)]


def xA(a, x):
    N = len(x)
    return [sum((x[i] * a[i][j] for i in range(j + 1, N)), Fr(0)) for j in range(N)]


def Cv(c, v):
    return [ci * vi for ci, vi in zip(c, v)]


def Apow(a, v, t):
    for _ in range(t):
        v = Av(a, v)
    return v


def xApow(a, x, t):
    for _ in range(t):
        x = xA(a, x)
    return x


def lin(*terms):
    N = len(terms[0][1])
    return [sum((co * v[i] for co, v in terms), Fr(0)) for i in range(N)]


def part1(s, q, r, m, n):
    N = s - 1
    B = lambda i: i - 2  # Butcher stage -> effective index
    res = {}
    for pair in (1, 2, 3):
        c, d, a, b = scheme(N, c1zero=(pair == 3))
        one = [Fr(1)] * N
        bA = xA(a, b); bAA = xA(a, bA)
        dA = Av(a, d); dAA = Av(a, dA)
        delta = lin((1, Cv(c, d)), (-(m + 1), dA))
        eps = lin((1, Cv(c, dA)), (-(m + 2), dAA))
        beta_row = lin((1, Cv([1 - x for x in c], bA)), (-(n + 2), bAA))
        gamma_row = lin((1, Cv([1 - x for x in c], b)), (-(n + 1), bA))
        # full (formal) row and column vectors, 0-based i<q+r, j<q+r
        if pair == 1:
            rows = [Cv([ci ** i for ci in c], bA) for i in range(q)] + [xApow(a, beta_row, t) for t in range(r)]
            cols = [Cv([ci ** j for ci in c], d) for j in range(q)] + [Apow(a, delta, t) for t in range(r)]
            used = list(range(0, N - 1))
        else:
            rows = [Cv([ci ** i for ci in c], b) for i in range(q)] + [xApow(a, gamma_row, t) for t in range(r)]
            if pair == 2:
                cols = [Cv([ci ** j for ci in c], dA) for j in range(q)] + [Apow(a, eps, t) for t in range(r)]
                used = list(range(1, N))
            else:
                cols = [Cv([ci ** (j + 1) for ci in c], d) for j in range(q)] + [Cv(c, delta)] + \
                       [Apow(a, delta, t + 1) for t in range(1, r)]
                used = [0] + list(range(2, N))
        formal = [[sum(rows[i][k] * cols[j][k] for k in range(N)) for j in range(q + r)] for i in range(q + r)]
        # literal Butcher matrices, k = 1..s-2
        K = range(1, s - 1)
        if pair == 1:
            Ul = [[(bA[B(k + 1)] * c[B(k + 1)] ** (i - 1)) if i <= q else
                   sum(beta_row[B(l)] * Apow_entry for l, Apow_entry in [(l, matApow(a, i - q - 1)[B(l)][B(k + 1)]) for l in range(2, s + 1)])
                   for k in K] for i in range(1, q + r + 1)]
            Vl = [[(c[B(k + 1)] ** (j - 1) * d[B(k + 1)]) if j <= q else Apow(a, delta, j - q - 1)[B(k + 1)]
                   for j in range(1, q + r + 1)] for k in K]
            lits = {'printed': (Ul, Vl)}
        elif pair == 2:
            Ul = [[(b[B(k + 2)] * c[B(k + 2)] ** (i - 1)) if i <= q else
                   sum(gamma_row[B(l)] * matApow(a, i - q - 1)[B(l)][B(k + 2)] for l in range(2, s + 1))
                   for k in K] for i in range(1, q + r + 1)]
            Vl = [[(c[B(k + 2)] ** (j - 1) * dA[B(k + 2)]) if j <= q else Apow(a, eps, j - q - 1)[B(k + 2)]
                   for j in range(1, q + r + 1)] for k in K]
            lits = {'printed': (Ul, Vl)}
        else:
            st = lambda k: 2 if k == 1 else k + 2  # Butcher stage used in row/col k of U_3, V_3
            Ul = [[(b[B(st(k))] * c[B(st(k))] ** (i - 1)) if i <= q else
                   sum(gamma_row[B(l)] * matApow(a, i - q - 1)[B(l)][B(st(k))] for l in range(2, s + 1))
                   for k in K] for i in range(1, q + r + 1)]
            Cd = Cv(c, delta)

            def V3(k, j, mode):
                if j <= q:
                    return c[B(st(k))] ** j * d[B(st(k))]
                if j == q + 1:
                    return Cd[B(st(k))]
                if mode == 'printed':      # (A^{j-q-1} delta)_{k+2} for every k
                    return Apow(a, delta, j - q - 1)[B(k + 2)]
                if mode == 'typo':         # row k=1 read as stage 2
                    return Apow(a, delta, j - q - 1)[B(st(k))]
                return Apow(a, delta, j - q)[B(st(k))]   # corrected
            lits = {mode: (Ul, [[V3(k, j, mode) for j in range(1, q + r + 1)] for k in K])
                    for mode in ('printed', 'typo', 'corrected')}
        for mode, (Ul, Vl) in lits.items():
            P = [[sum(Ul[i][k] * Vl[k][j] for k in range(s - 2)) for j in range(q + r)] for i in range(q + r)]
            fm = formal
            if pair == 3 and mode != 'corrected':
                # formal product of the printed columns C^j d, C delta, A^1 delta, ..., A^{r-1} delta
                pcols = cols[:q + 1] + [Apow(a, delta, t) for t in range(1, r)]
                fm = [[sum(rows[i][k] * pcols[j][k] for k in range(N)) for j in range(q + r)] for i in range(q + r)]
            diff = [(i, j) for i in range(q + r) for j in range(q + r) if P[i][j] != fm[i][j]]
            res[(pair, mode)] = diff
        # staircase / pivots (formal vectors restricted to 'used')
        if True:
            pos = {k: t for t, k in enumerate(used)}
            piv_ok = True
            # rows (last r): pivot = last nonzero entry on 'used'
            for t in range(r):
                vec = rows[q + t]
                pv = (N - 2 - t) if pair == 1 else (N - 1 - t)
                if pv not in pos or any(vec[k] != 0 for k in used if k > pv):
                    piv_ok = False
                prod_a = Fr(1)
                for u in range(t + 1 if pair == 1 else t):
                    prod_a *= a[N - 1 - u][N - 2 - u]
                cN = c[N - 2] if pair == 1 else c[N - 1]
                if vec[pv] != (1 - cN) * b[N - 1] * prod_a:
                    piv_ok = False
            for t in range(r):
                vec = cols[q + t]
                if pair == 1:
                    pv = t; val = c[0] * d[0]
                    for u in range(t): val *= a[u + 1][u]
                elif pair == 2:
                    pv = t + 1; val = c[1] * a[1][0] * d[0]
                    for u in range(t): val *= a[u + 2][u + 1]
                else:
                    if t == 0:
                        pv = 0; val = c[0] ** 2 * d[0]
                    else:
                        pv = t + 1; val = c[0] * d[0]
                        for u in range(t + 1): val *= a[u + 1][u]
                if pv not in pos or any(vec[k] != 0 for k in used if k < pv) or vec[pv] != val:
                    piv_ok = False
            # omitted stage: rows (pair 1) / cols (pairs 2,3) vanish there
            om = [k for k in range(N) if k not in used]
            if pair == 1:
                piv_ok &= all(rows[i][k] == 0 for i in range(q + r) for k in om)
            else:
                piv_ok &= all(cols[j][k] == 0 for j in range(q + r) for k in om)
            res[(pair, 'pivots')] = piv_ok
    return res


_mp_cache = {}


def matApow(a, t):
    key = (id(a), t)
    if key in _mp_cache:
        return _mp_cache[key]
    N = len(a)
    M = [[Fr(int(i == j)) for j in range(N)] for i in range(N)]
    for _ in range(t):
        M = [[sum((a[i][k] * M[k][j] for k in range(N)), Fr(0)) for j in range(N)] for i in range(N)]
    _mp_cache[key] = M
    return M


print("=== Part 1: literal Butcher matrices vs formal products (exact random rationals) ===")
all1 = True
for (s, p) in [(7, 7), (8, 8), (9, 8), (10, 9), (10, 10), (11, 11), (12, 12)]:
    q = (p - 1) // 2; r = (s - q) // 2
    for (m, n) in [(1, 0), (2, 3)]:
        _mp_cache.clear()
        res = part1(s, q, r, m, n)
        line = []
        for key in sorted(res, key=str):
            v = res[key]
            if key[1] == 'pivots':
                line.append(f"pair{key[0]} pivots/omitted-stage: {v}")
                all1 &= v
            else:
                line.append(f"pair{key[0]} {key[1]}: {'== formal' if not v else 'DIFFERS at ' + str(v)}")
                if key[1] in ('printed', 'corrected') and key[0] in (1, 2) and v:
                    all1 = False
                if key[1] == 'corrected' and v:
                    all1 = False
        print(f"(s,p)=({s},{p}) q={q} r={r} (m,n)=({m},{n}): " + "; ".join(line))
print("Part 1 pairs 1,2 printed and pair 3 corrected equal formal products, pivots as in table:", all1)


# ---------------------------------------------------------------- Part 2
def model(w, m, n):
    poly = {m: Fr(1, factorial(m))}
    for L in reversed(w):
        poly = {k + 1: (v / (k + 1) if L == 'A' else v) for k, v in poly.items()}
    return sum(v * sum(Fr(comb(n, j) * (-1) ** j, k + j + 1) for j in range(n + 1)) / factorial(n)
               for k, v in poly.items())


def opmul(X, Y):
    Z = {}
    for wx, cx in X.items():
        for wy, cy in Y.items():
            Z[wx + wy] = Z.get(wx + wy, 0) + cx * cy
    return {w: v for w, v in Z.items() if v != 0}


def W(*ws):
    return {tuple(w): 1 for w in ws}


def ops(pair, q, r, m, n):
    A, C = ('A',), ('C',)
    if pair == 1:
        rows = [{A + C * i: 1} for i in range(q)]
        beta = {A: 1, A + C: -1, A + A: -(n + 2)}
        rows += [opmul(beta, {A * t: 1}) for t in range(r)]
        cols = [{C * j: 1} for j in range(q)]
        delta = {C: 1, A: -(m + 1)}
        cols += [opmul({A * t: 1}, delta) for t in range(r)]
    else:
        rows = [{C * i: 1} for i in range(q)]
        gam = {(): 1, C: -1, A: -(n + 1)}
        rows += [opmul(gam, {A * t: 1}) for t in range(r)]
        if pair == 2:
            cols = [{C * j + A: 1} for j in range(q)]
            eps = {C + A: 1, A + A: -(m + 2)}
            cols += [opmul({A * t: 1}, eps) for t in range(r)]
        else:
            delta = {C: 1, A: -(m + 1)}
            cols = [{C * (j + 1): 1} for j in range(q)] + [opmul({C: 1}, delta)]
            cols += [opmul({A * (t + 1): 1}, delta) for t in range(1, r)]
    return rows, cols


def H(pair, i, j, m, n):  # 1-based
    if pair == 1:
        return Fr(factorial(i + j + m - 2), factorial(m) * factorial(i + j + m + n))
    if pair == 2:
        return Fr(factorial(i + j + m - 1), factorial(m + 1) * factorial(i + j + m + n))
    return Fr(factorial(i + j + m - 1), factorial(m) * factorial(i + j + m + n))


print("\n=== Part 2: formal products under the (m,n)-conditions ===")
all2 = True
bad_pairs = []
mvcache = {}
for p in range(5, PMAX + 1):
    for s in range(1, 2 * p):
        if not (p + 2 <= 2 * s <= 3 * p - 5):
            continue
        q = (p - 1) // 2; r = (s - q) // 2
        for (m, n) in [(1, 0), (0, 2), (3, 1)]:
            for pair in (1, 2, 3):
                rows, cols = ops(pair, q, r, m, n)
                undet = []
                for i in range(q + r):
                    for j in range(q + r):
                        E = opmul(rows[i], cols[j])
                        val = Fr(0); beyond = {}
                        for w, co in E.items():
                            if len(w) + 2 <= p:
                                key = (w, m, n)
                                if key not in mvcache:
                                    mvcache[key] = model(w, m, n)
                                val += co * mvcache[key]
                            else:
                                beyond[w] = co
                        if beyond:
                            undet.append((i, j))
                            if not (i >= q and j >= q and (i - q) + (j - q) >= p - 4):
                                all2 = False
                            continue
                        expect = H(pair, i + 1, j + 1, m, n) if (i < q and j < q) else Fr(0)
                        if val != expect:
                            all2 = False
                e_rows = len({i for (i, j) in undet})
                e = max(0, 2 * r + 3 - p)
                if e_rows > e or not (2 * (q + r) - (s - 2) > q + e_rows):
                    all2 = False
                if undet and (m, n) == (1, 0) and pair == 1:
                    bad_pairs.append((s, p, q, r, undet))
print(f"Part 2, 5<=p<={PMAX}: blocks as claimed, undetermined entries only at lower-right t+t'>=p-4, "
      f"rank count holds with them: {all2}")
print("pairs (s,p) where some entry needs trees of order > p (pair 1, (m,n)=(1,0)):")
for s, p, q, r, u in bad_pairs:
    print(f"   (s,p)=({s},{p}) q={q} r={r} 2s={2*s} 3p-6={3*p-6} undetermined entries {u}")
ok_char = all(p % 2 == 0 and 2 * s == 3 * p - 6 for s, p, *_ in bad_pairs)
print("all such pairs have p even and 2s = 3p-6:", ok_char)
# conversely, every even p with 2s = 3p-6 in range appears
conv = all(((3 * p - 6) // 2, p) in [(s, pp) for s, pp, *_ in bad_pairs] for p in range(6, PMAX + 1, 2))
print("every even p in range with 2s = 3p-6 appears:", conv)
# example entry at (6,6)
rows, cols = ops(1, 2, 2, 1, 0)
print("(6,6) pair 1 entry (q+1,q+1) words:", opmul(rows[3], cols[3]))
sys.exit(0 if (all1 and all2 and ok_char and conv) else 1)
