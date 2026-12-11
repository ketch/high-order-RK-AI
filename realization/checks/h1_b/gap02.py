"""Family W = kernel in V_k of {I_0(xi), I_2(xi)} for xi in a set (the 'gap' at index 1).
Hand proof (CHECK.md): h = I_0(xi), l = I_1(xi) give h in N_xi, Rh = 0, h != 0 on W1, so Lemma I fails.
Here: exact x, b, H_J, monomial (over Q); Lemma I and the closure mod 41, 53, 59."""
from lemi import *
for xis in ([1], [2], [3], [1, 2], [1, 3], [2, 5], [1, 2, 3]):
    for k in range(4, 15):
        W = space_from_functionals([f for xi in xis for f in (I_func(0, xi, k), I_func(2, xi, k))], k)
        inv = invariants_q(W); x, b = inv['x'], inv['b']
        if b < 2: continue
        out = []
        for p in (41, 53, 59):
            ms = good_prime(W, inv, p)
            if ms is None: out.append('%d:bad' % p); continue
            ok, tot, rk, lv = ms.lemmaI(); cl, clW, dims = ms.closure()
            out.append('%d:%s(%d/%d) cl=%d dims=%s' % (p, 'ok' if ok else 'FAIL', rk, tot, cl, dims))
        print('xi=%s k=%d x=%d b=%d x>=2b-1:%s mono=%d HJ=%d wt=%d | %s' % (xis, k, x, b, x >= 2 * b - 1, inv['mono'], inv['HJ'], inv['wt'], ' '.join(out)))
