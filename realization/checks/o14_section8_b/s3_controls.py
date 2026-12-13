"""Controls for opening_tests.py.
Positive: for each state and flag, put v = h0 (the opening polynomial at chosen nodes) and choose w
with B(J^2 h0, w) = 0; in II-alpha choose Y so that the stage-seven functional kills h0.  The test
must then NOT give full rank (a true common zero exists).
Negative: random v, w: expect full rank (exclusion) for most tests.
"""
import random
import opening_tests as OT

p = 1009
rnd = random.Random(7)


def numeric_h(state, cval, Yval, Xval):
    h, dh, q, dq = OT.opening(state, p)
    def ev(poly):
        return sum(cf * pow(cval, e[0], p) * pow(Yval, e[1], p) * pow(Xval, e[2], p) for e, cf in poly.items()) % p
    return [ev(a) for a in h]


fails = 0
for state in OT.STATES:
    for trial in range(3):
        while True:
            cval, Yval, Xval = rnd.randrange(2, p), rnd.randrange(2, p), rnd.randrange(2, p)
            if len({cval, Yval, Xval}) < 3:
                continue
            h0 = numeric_h(state, cval, Yval, Xval)
            h0 = h0 + [0] * (6 - len(h0))
            if state == 'IIa':
                st = OT.stage7_quot(h0, p)
                val = sum(cf * pow(cval, e[0], p) * pow(Yval, e[1], p) for e, cf in st.items()) % p
                if val:
                    continue
            break
        J2h = OT.tpoly_J(OT.tpoly_J([{(0, 0, 0): x} if x else {} for x in h0], p), p)
        w = [0] + [rnd.randrange(p) for _ in range(6)]
        val = OT.pairing(J2h, w, p).get((0, 0, 0), 0)
        # adjust w_1 to make the pairing zero
        unit = OT.pairing(J2h, [0, 1], p).get((0, 0, 0), 0)
        w[1] = (w[1] - val * pow(unit, -1, p)) % p
        assert OT.pairing(J2h, w, p).get((0, 0, 0), 0) == 0
        for fl in ('F2', 'F4'):
            ok, D, r = OT.run_test(state, fl, h0, w, p)
            print('positive control', state, fl, 'nodes', (cval, Yval, Xval), 'full rank found:', ok, flush=True)
            fails += ok
print('positive controls wrongly excluded:', fails)

excl = 0
tot = 0
for trial in range(2):
    v = [0] + [rnd.randrange(p) for _ in range(5)]
    w = [0] + [rnd.randrange(p) for _ in range(6)]
    res = OT.all_eight(v, w, p)
    for kk, val in res.items():
        tot += 1
        excl += val[0]
        print('negative control', kk, 'excluded', val[0], 'degree', val[1], flush=True)
print('negative controls excluded: %d of %d' % (excl, tot))
