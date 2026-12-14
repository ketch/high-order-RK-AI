"""Exact values of D(w,Y) = det M(w, yg - Y h) and of chosen adjugate entries at integer grid points,
interpolated exactly in Y for each integer w0.

usage: grid.py M.json out_prefix w_start w_stop
For each w0 in [w_start, w_stop): Y0 = 0..70; det(M) and the entries of adjugate columns ADJCOLS at the
25 quartic monomials f_m^3 f_i (m, i = 1..5).  adj(M)[:, j] = det(M) M^{-1} e_j (exact rational solve,
asserted integral).  Then exact interpolation in Y (degree <= 70 for det, <= 69 for adjugate entries; the
extra node Y0 = 70 is used as a check for the adjugate entries).  One JSON line per w0 with the
Y-coefficient lists (decimal strings).
"""
import json, sys, time
import flint

h = [1, 3, -4, 7, 13]          # round4.md
yg = [3, -7, 2, 5, -4]         # own choice: separating coordinate Y = yg(g)/h(g)
ADJCOLS = [0, 17, 41]          # three row indices of M (4-subsets of the eight forms)

d = json.load(open(sys.argv[1]))
M = d['M']
monos = [tuple(m) for m in d['monos']]
need = []
for m in range(5):
    for i in range(5):
        e = [0] * 5
        e[m] += 3
        e[i] += 1
        need.append(monos.index(tuple(e)))
w_start, w_stop = int(sys.argv[3]), int(sys.argv[4])
out = open(sys.argv[2] + f'_{w_start}_{w_stop}.jsonl', 'w')

NY = 71
Ys = list(range(10, 10 + NY))


def vander_inv(n):
    V = flint.fmpq_mat([[flint.fmpq(Ys[i]) ** k for k in range(n)] for i in range(n)])
    return V.inv()


Vinv71 = vander_inv(71)
Vinv70 = vander_inv(70)
B = flint.fmpz_mat([[1 if i == j else 0 for j in ADJCOLS] for i in range(70)])
t0 = time.time()
for w0 in range(w_start, w_stop):
    wp = [w0**e for e in range(5)]
    base = [[[sum(M[c][e][i][j] * wp[e] for e in range(5)) for j in range(70)] for i in range(70)] for c in range(5)]
    dets = []
    adjv = []   # per Y0: list over (col, monomial) of values
    for Y0 in Ys:
        u = [yg[c] - Y0 * h[c] for c in range(5)]
        mat = flint.fmpz_mat([[sum(u[c] * base[c][i][j] for c in range(5)) for j in range(70)] for i in range(70)])
        dt = mat.det()
        if dt == 0:
            raise SystemExit(f'zero determinant at w0={w0} Y0={Y0}: choose other nodes')
        X = mat.solve(B)
        vals = []
        for jj in range(len(ADJCOLS)):
            for i in need:
                v = X[i, jj] * dt
                assert v.q == 1
                vals.append(v.p)
        dets.append(dt)
        adjv.append(vals)
    # interpolate in Y
    dco = Vinv71 * flint.fmpq_mat([[flint.fmpq(x)] for x in dets])
    dco = [dco[k, 0] for k in range(71)]
    assert all(c.q == 1 for c in dco)
    nent = len(adjv[0])
    Vals = flint.fmpq_mat([[flint.fmpq(adjv[r][c]) for c in range(nent)] for r in range(70)])
    aco = Vinv70 * Vals
    # check at the extra node Y0 = 70
    for c in range(nent):
        s = sum((aco[k, c] * Ys[70]**k for k in range(70)), flint.fmpq(0))
        assert s == adjv[70][c], 'adjugate Y-degree check failed'
        assert all(aco[k, c].q == 1 for k in range(70))
    rec = {'w': w0, 'det': [str(c.p) for c in dco],
           'adj': [[str(aco[k, c].p) for k in range(70)] for c in range(nent)],
           'adjcols': ADJCOLS, 'need': need}
    out.write(json.dumps(rec) + '\n')
    out.flush()
    print('w0', w0, 'done', round(time.time() - t0, 1), flush=True)
