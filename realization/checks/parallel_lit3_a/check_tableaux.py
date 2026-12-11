"""Independent exact check of the [X] items of realization/parallel/LITERATURE3.md.

Written independently of realization/parallel/truncgbs_check/rkx.py: trees are generated as
level sequences (Beyer-Hedetniemi successor rule), elementary weights by recursion on the
sequence. Tableaux typed by the checker from the page images (strict lower part of A given as
row dicts {column: value}, 0-based, in units of the small step h; then normalized to the macro-step).
Run from anywhere: python3 check_tableaux.py   (< 1 s)
"""
from fractions import Fraction as F


def level_sequences(n):
    """All rooted trees with n vertices as canonical level sequences (Beyer-Hedetniemi 1980)."""
    if n == 1:
        yield (0,)
        return
    L = list(range(n))              # path: the first sequence
    while True:
        yield tuple(L)
        p = max((i for i in range(n) if L[i] != 1), default=0)
        if p == 0:
            return
        q = max(i for i in range(p) if L[i] == L[p] - 1)
        for i in range(p, n):
            L[i] = L[i - (p - q)]


def children(seq, i):
    """indices of the children of vertex i in a level sequence"""
    out, j = [], i + 1
    while j < len(seq) and seq[j] > seq[i]:
        if seq[j] == seq[i] + 1:
            out.append(j)
        j += 1
    return out


def subtree_size(seq, i):
    j = i + 1
    while j < len(seq) and seq[j] > seq[i]:
        j += 1
    return j - i


def gamma(seq, i=0):
    g = subtree_size(seq, i)
    for c in children(seq, i):
        g *= gamma(seq, c)
    return g


def stage_vec(seq, i, A, s):
    """vector over stages of prod over children c of (A v_c)"""
    v = [F(1)] * s
    for c in children(seq, i):
        w = stage_vec(seq, c, A, s)
        Aw = [sum((a * w[j] for j, a in A[k].items()), F(0)) for k in range(s)]
        v = [x * y for x, y in zip(v, Aw)]
    return v


def defects(A, b, nmax):
    s = len(b)
    out = {}
    for n in range(1, nmax + 1):
        d = []
        for seq in level_sequences(n):
            phi = sum((bi * vi for bi, vi in zip(b, stage_vec(seq, 0, A, s))), F(0))
            d.append(phi - F(1, gamma(seq)))
        out[n] = d
    return out


def levels(A):
    lev = []
    for k in range(len(A)):
        lev.append(1 + max((lev[j] for j, a in A[k].items() if a != 0), default=-1))
    return lev


def summary(name, A, b, nmax, exact=True, tol=0):
    D = defects(A, b, nmax)
    order = 0
    for n in range(1, nmax + 1):
        ok = all(d == 0 for d in D[n]) if exact else all(abs(float(d)) <= tol for d in D[n])
        if not ok:
            break
        order = n
    lev = levels(A)
    widths = [lev.count(L) for L in range(max(lev) + 1)]
    sat = {n: (sum(1 for d in D[n] if d == 0), len(D[n])) for n in D}
    mx = {n: max(abs(float(d)) for d in D[n]) for n in D}
    print(f'{name}: s = {len(b)}, order = {order}, depth = {max(lev) + 1}, levels = {lev}, widths = {widths}')
    print('    conditions satisfied exactly per order:', sat)
    print('    max |defect| per order:', {n: float('%.3g' % v) for n, v in mx.items()})
    return order, D


def scale(A, b, H):
    return [{j: F(a) / H for j, a in r.items()} for r in A], [F(x) / H for x in b]


# tree counts as positive control
assert [len(list(level_sequences(n))) for n in range(1, 9)] == [1, 1, 2, 4, 9, 20, 48, 115]

# positive controls: classical RK4 (order 4), RKF45 fifth-order solution (order 5)
summary('control RK4', [{}, {0: F(1, 2)}, {1: F(1, 2)}, {2: F(1)}],
        [F(1, 6), F(1, 3), F(1, 3), F(1, 6)], 5)
rkf = [{}, {0: F(1, 4)}, {0: F(3, 32), 1: F(9, 32)},
       {0: F(1932, 2197), 1: F(-7200, 2197), 2: F(7296, 2197)},
       {0: F(439, 216), 1: F(-8), 2: F(3680, 513), 3: F(-845, 4104)},
       {0: F(-8, 27), 1: F(2), 2: F(-3544, 2565), 3: F(1859, 4104), 4: F(-11, 40)}]
summary('control RKF45 (5th-order weights)', rkf,
        [F(16, 135), 0, F(6656, 12825), F(28561, 56430), F(-9, 50), F(2, 55)], 6)

# Cash 1983 (2.9): printed already for the macro-step H = 2h (p. 181); three variants
for nm, A, b in [('EDE', [{}, {0: F(1, 2)}, {1: F(1)}], [F(1, 4), F(1, 2), F(1, 4)]),
                 ('max real stab.', [{}, {0: F(1, 2)}, {0: F(1, 2), 1: F(1, 2)}], [F(1, 2), 0, F(1, 2)]),
                 ('max imag. stab.', [{}, {0: F(1, 2)}, {1: F(1)}], [F(1, 2), 0, F(1, 2)])]:
    summary('Cash 1983 (2.9) ' + nm, A, b, 4)

# Cash 1983 (2.10): macro-step H = 3h, printed for H (p. 182); a6j are 10-digit decimals
A = [{}, {0: F(1, 3)}, {0: F(4, 27), 1: F(2, 27)}, {1: F(2, 3)},
     {0: F(8, 81), 1: F(-8, 81), 2: F(10, 27), 3: F(2, 27)},
     {0: F('0.9173076923'), 1: F('-2.807692308'), 2: F('0.3923076923'), 3: F('1.073076923'), 4: F('1.425')}]
b = [F(35, 504), 0, F(39, 112), F(23, 48), 0, F(13, 126)]
summary('Cash 1983 (2.10), printed decimals', A, b, 5, exact=False, tol=1e-9)
# the internal-point weights (rows under the dashed lines) against the explicit formulas of p. 181
assert [F(1, 4) / 3, F(3, 4) / 3] == [F(1, 12), F(1, 4)]
assert [F(9, 32) / 3, F(21, 32) / 3, F(7, 32) / 3, F(27, 32) / 3] == [F(3, 32), F(7, 32), F(7, 96), F(9, 32)]

# Cash 1985 p. 406, order 5 at n+2, printed in units of h; macro-step 2h
A = [{}, {0: F(1, 4)}, {1: F(1, 2)}, {1: F(56, 175), 2: F(84, 175)},
     {0: F(21, 16), 1: F(-3, 2), 2: F(-1, 2), 3: F(35, 16)},
     {0: F(-9, 2), 1: F(5), 2: F(15, 2), 3: F(-60, 7), 4: F(18, 7)}]
b = [F(1, 6), 0, F(16, 27), F(125, 378), F(288, 378), F(4, 27)]
A, b = scale(A, b, 2)
summary('Cash 1985 p. 406 order 5 at n+2', A, b, 6)

# Milne Method IV as in Rosser (3.2)-(3.9), N = 4, in units of h; macro-step 4h
W = {1: [F(c, 720) for c in (251, 646, -264, 106, -19)],
     2: [F(c, 90) for c in (29, 124, 24, 4, -1)],
     3: [F(c, 80) for c in (27, 102, 72, 42, -3)],
     4: [F(4 * c, 90) for c in (7, 32, 12, 32, 7)]}
for m in W:
    assert sum(W[m]) == m
for R in range(1, 8):
    A = [{}]                       # stage 0: f(x0, y0)
    idx = {}
    for r in range(R):             # stages f(x_m, Y_{m,r}), r = 0..R-1
        for m in range(1, 5):
            if r == 0:
                row = {0: F(m)}
            else:
                row = {0: W[m][0]}
                for k in range(1, 5):
                    row[idx[(r - 1, k)]] = W[m][k]
            idx[(r, m)] = len(A)
            A.append(row)
    b = [F(0)] * len(A)
    b[0] = W[4][0]
    for k in range(1, 5):
        b[idx[(R - 1, k)]] = W[4][k]
    AA, bb = scale(A, b, 4)
    summary(f'Milne IV, output Y_(4,{R})', AA, bb, 8)

# Rosser N = 2, (7.2)-(7.13), in units of h; macro-step 2h
A = [{}, {0: F(1)}, {0: F(1, 2), 1: F(1, 2)}, {2: F(2)},
     {0: F(5, 12), 2: F(8, 12), 3: F(-1, 12)}, {0: F(1, 3), 2: F(4, 3), 3: F(1, 3)}]
b = [F(1, 3), 0, 0, 0, F(4, 3), F(1, 3)]
A, b = scale(A, b, 2)
summary('Rosser N = 2', A, b, 6)

# Extra (not an [X] item of the report): Cash 1985 (2.8), BERK 6(4) at n+2, printed decimals (p. 401).
# Rows 1-6 are RKF45 in units of h; rows 7-9 and the weights are printed as hat values = (value)/2,
# i.e. already normalized to the step 2h; so the 2h-normalized tableau is (RKF45 rows)/2 and the hat values.
D = F
hat = {7: {0: D('0.35975120961266'), 1: D('-0.86224271919200'), 2: D('0.73120442102461'),
           3: D('0.41795375522140'), 4: D('-0.02'), 5: D('0.04')},
       8: {0: D('0.042'), 1: D(0), 2: D('-0.11820740453763'), 3: D('-0.16326058622224'),
           4: D('-0.0029387129511302'), 5: D('0.66228844284226'), 6: D('0.38011826086874')},
       9: {0: D('0.021750375791556'), 1: D('0.027867628747571'), 2: D('1.8993139588266'),
           3: D('3.1587264575862'), 4: D('-1.4578558372802'), 5: D('-2.5845649081833'),
           6: D('-0.82335536635621'), 7: D('0.75811769096784')}}
b6 = [D('0.061127856579938'), 0, D('0.25730091748205'), D('0.44273044460810'), D('-0.19812765957208'), 0,
      D('0.12185592044369'), D('0.24933510638300'), D('0.065777414075296')]
b4 = [D('0.064692974176768'), 0, D('0.24624098022336'), D('0.46685592244943'), D('-0.20476584493447'), 0,
      D('0.105'), D('0.25617596808491'), D('0.0658')]
A = [{j: v / 2 for j, v in r.items()} for r in rkf] + [hat[7], hat[8], hat[9]]
print('row sums (2h units) of stages 7-9:', [float(sum(r.values())) for r in A[6:]], '(expect 4/3, 8/5, 2 over 2)')
summary('Cash 1985 (2.8) order-6 weights at n+2, printed decimals', A, b6, 7, exact=False, tol=1e-9)
summary('Cash 1985 (2.8) order-4 weights at n+2, printed decimals', A, b4, 5, exact=False, tol=1e-9)
