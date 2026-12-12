"""Compare eo7r.jl residual rows (written by cmp_eo7r.jl at perturbed points) with the own code mpcheck.py, tree by
tree: gamma from the table vs own gamma, row value vs own gamma(t) E(t) with the same A, b, beta.
Usage: python3 cmp_rows.py FILE [FILE ...]"""
import sys
import mpmath as mp
import mpcheck as m

for fn in sys.argv[1:]:
    A, b, beta, rep, hdr = m.read_method(fn)
    s = len(b)
    rows = {}
    for l in open(fn):
        w = l.split()
        if w and w[0] == 'row':
            v = mp.mpc(mp.mpf(w[3]), mp.mpf(w[4])) if len(w) == 5 else mp.mpf(w[3])
            rows[m.parse_tree(w[1])] = (int(w[2]), v)
    Phi, APhi = m.weights(A, s)
    alpha = {t: mp.fsum(b[i] * Phi[t][i] for i in range(s)) for t in m.ALL}
    bs = {t: mp.mpf(0) for t in m.ALL}
    bs.update(beta)
    R = m.residuals(alpha, bs)
    assert set(rows) == set(m.ALL), 'row trees differ from the 85 trees of order <= 7'
    gbad = sum(1 for t in m.ALL if rows[t][0] != m.gamma(t))
    dif = max(abs(rows[t][1] - R[t]) for t in m.ALL)
    big = max(abs(R[t]) for t in m.ALL)
    c = [mp.fsum(A[i, k] for k in range(s)) for i in range(s)]
    print('%s: %d rows, gamma mismatches %d, max |row - own gamma E| %s (rows up to %s); |c_%d - c_%d| %s'
          % (fn.split('/')[-1], len(rows), gbad, mp.nstr(dif, 3), mp.nstr(big, 3), rep[0], rep[1],
             mp.nstr(abs(c[rep[0] - 1] - c[rep[1] - 1]), 3)))
