"""Bound arithmetic of claims 3 and 5 from the inputs established in this check (check B).

Inputs: scale bidegrees, moment and T bidegrees (bidegrees.py); (d_a, d_b) = (deg_b C, deg_a C)
(degab_control.py, FINDINGS 213/236); deg_a U, deg_b U, deg H (identity_degrees.py);
accepted fibres (count_fibres.py; I-alpha: run log, FINDINGS 213).
"""
src = {
    'Ia': dict(P=(4, 3), Q=(6, 4), mom=(2, 2), Tpair=None, da=18, db=36, dU=477, dbU=17, dH=439,
               fib=1196),
    'Ib': dict(P=(13, 6), Q=(18, 9), mom=(8, 3), Tpair=(5, 2), da=54, db=90, dU=2501, dbU=53,
               dH=2409, fib=3876),
    'IIa': dict(P=(13, 6), Q=(18, 9), mom=(8, 3), Tpair=(5, 2), da=54, db=90, dU=2433, dbU=53,
                dH=2341, fib=3806),
}
claimed = {'Ia': (34, 278, 70, 5214, 14412, 21528), 'Ib': (225, 1827, 675, 34911, 174735, 209304),
           'IIa': (225, 1827, 675, 34911, 171063, 205524)}
for k, s in src.items():
    (r, ss), (u, v) = s['P'], s['Q']
    degc = r * v + ss * u                      # Bezout on P^1 x P^1
    da, db = s['da'], s['db']
    df = s['mom'][0] * da + s['mom'][1] * db + 5 * degc
    if s['Tpair'] is None:                     # I-alpha: T is the coordinate b
        dcT = degc + db
    else:
        dcT = degc + s['Tpair'][0] * da + s['Tpair'][1] * db
    tr = 3 * (6 * df + dcT)
    assert s['dbU'] <= da - 1
    resid = tr + da * max(s['dU'], s['dH'] + db) + db * (da - 1)
    zeros = s['fib'] * da
    got = (degc, df, dcT, tr, resid, zeros)
    print(k, 'deg c <=', degc, '| d_f <=', df, '| d_cT <=', dcT, '| trace <=', tr,
          '| residual <=', resid, '| zeros', zeros, '| zeros > residual:', zeros > resid,
          '| fibres needed:', resid // da + 1, '| matches claim:', got == claimed[k])
    assert got == claimed[k], (k, got, claimed[k])
