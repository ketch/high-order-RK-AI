"""Planted-zero controls for opening_tests.py.

For each of the eight tests: choose nodes at random mod p, put v := h (the opening quintic at these
nodes), so that [h] = [th] = [Jh] = 0 and (state beta) the four columns have rank <= 2; in opening II
choose zeta so that N_7(v) = 0 (root of a polynomial mod p); for F2 choose psi with <J^2 h, psi> = 0.
Then every generator must vanish at the planted point, and no Macaulay matrix can have full column
rank; the search must report 'not certified'.  Also: with a random v (and psi) the same tests are
certified (they usually are), which shows that the certificate is not trivially out of reach.
"""
import random, sys
import flint
from opening_tests import Field, build_tests, find_full_rank, run_tests

p = int(sys.argv[1]) if len(sys.argv) > 1 else 1009
F = Field(p)
random.seed(7)
ok_all = True
for name in ['Ia F4', 'Ia F2', 'Ib F4', 'Ib F2', 'IIa F4', 'IIa F2', 'IIb F4', 'IIb F2']:
    opening, state = name.split()[0][:-1], name.split()[0][-1]
    zlist = [None] * 200 if opening == 'I' else []
    if opening == 'II':
        xi0, X0 = random.randrange(1, p), random.randrange(1, p)
        zlist = [z_ for z_ in range(1, p) if z_ != xi0]
        random.shuffle(zlist)
    for attempt in range(len(zlist)):
        if opening == 'I':
            xi, ze, X = random.randrange(1, p), random.randrange(1, p), random.randrange(1, p)
        else:
            xi, ze, X = xi0, zlist[attempt], X0
        # opening quintic h at these nodes, as numbers: build with nodes (n:1)
        tq = [0, 1, 0, 0, 0, 0, 0, 0]
        def mul_lin(P, n):   # P * (t - n)
            R = [0] * 8
            for i in range(7):
                R[i] = (R[i] - n * P[i]) % p
                R[i + 1] = (R[i + 1] + P[i]) % p
            return R
        def J(P):
            return [0] + [P[i] * pow(i + 1, p - 2, p) % p for i in range(7)]
        half = xi * pow(2, p - 2, p) % p
        if opening == 'I':
            q = mul_lin(mul_lin(mul_lin(tq, 0), xi), xi)
        else:
            q = mul_lin(mul_lin(mul_lin(tq, xi), half), ze)
        h = J(q) if state == 'a' else mul_lin(q, X)
        v = h[:6]
        assert h[6] == 0 and h[7] == 0
        if opening == 'II':
            # N_7(v) = v(ze) - Upsilon(ze/xi) v(xi) must vanish (it does for v = h: h lies in U_5(9))
            ev = lambda P, a: sum(P[i] * pow(a, i, p) for i in range(len(P))) % p
            k = ze * pow(xi, p - 2, p) % p
            Ups = pow(k, 3, p) * (6 * k * k - 15 * k + 10) % p
            if (ev(v, ze) - Ups * ev(v, xi)) % p != 0:
                continue
        psi = [random.randrange(p) for _ in range(7)] + [0]
        psi[0] = 0
        if name.endswith('F2'):
            J2h = J(J(h))
            pn = lambda i, j: F.pair_num(i, j)
            s = sum(J2h[i] * psi[j] * pn(i, j) for i in range(8) for j in range(8)) % p
            # adjust psi_6 to make the pairing zero
            c6 = sum(J2h[i] * pn(i, 6) for i in range(8)) % p
            if c6 == 0:
                continue
            psi[6] = (psi[6] - s * pow(c6, p - 2, p)) % p
        break
    else:
        print(name, ': no planted point found'); ok_all = False; continue
    tests = build_tests(F, v, psi)
    gens, groups = tests[name]
    pt = [xi, 1, ze, 1, X, 1]
    vals = [int(g(*pt)) if not g.is_zero() else 0 for g in gens]
    zero_ok = all(vv == 0 for vv in vals)
    out = find_full_rank(F, gens, groups, cap=10)
    print('%-7s planted nodes xi=%d zeta=%d X=%d: generators vanish at the point: %s; certified: %s'
          % (name, xi, ze, X, zero_ok, 'NO (as required)' if out is None else 'YES (ERROR) %s' % (out,)))
    ok_all &= zero_ok and out is None
    # random data: tests should be certifiable
    vr = [0] + [random.randrange(1, p) for _ in range(5)]
    psir = [0, 0] + [random.randrange(1, p) for _ in range(5)] + [0]
    gens_r, groups_r = build_tests(F, vr, psir)[name]
    out_r = find_full_rank(F, gens_r, groups_r, cap=10)
    print('        random v, psi: certified %s' % (out_r[:1] if out_r else None))
print('ALL PLANTED CONTROLS OK' if ok_all else 'CONTROL FAILURE')
