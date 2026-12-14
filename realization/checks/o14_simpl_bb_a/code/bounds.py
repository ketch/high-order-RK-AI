"""Arithmetic of the 'Nine B-B pairs' bounds, with the proposal's inputs and with the sharper
own scale equations (row E6 instead of the round-5/6 second polynomial)."""
rows = {
    # source: (d_a, d_b, moment bidegree, T: ('coord', d) or pair bidegree, degH, deg_aU, accepted)
    'Ia':  (18, 36, (2, 2), ('coord', 36), 439, 477, 1196),
    'Ib':  (54, 90, (8, 3), ('pair', (5, 2)), 2409, 2501, 3876),
    'IIa': (54, 90, (8, 3), ('pair', (5, 2)), 2341, 2433, 3806),
}
scale = {'proposal': {'Ia': ((4, 3), (6, 4)), 'Ib': ((13, 6), (18, 9)), 'IIa': ((13, 6), (18, 9))},
         'own E1,E6': {'Ia': ((4, 3), (4, 3)), 'Ib': ((13, 6), (13, 6)), 'IIa': ((13, 6), (13, 6))}}
for name, sc in scale.items():
    print(f'--- scale equations: {name}')
    for st, (da, db, (ma, mb), Tinfo, dH, daU, acc) in rows.items():
        (r, s), (u, v) = sc[st]
        degc = r * v + s * u
        df = ma * da + mb * db + 5 * degc
        degT = Tinfo[1] if Tinfo[0] == 'coord' else Tinfo[1][0] * da + Tinfo[1][1] * db
        dcT = degc + degT
        tr = 3 * (6 * df + dcT)
        res = tr + da * max(daU, dH + db) + db * (da - 1)
        z = da * acc
        print(f'{st:4s} deg c <= {degc:4d}  d_f <= {df:5d}  deg T <= {degT:4d}  d_cT <= {dcT:4d}  '
              f'trace <= {tr:6d}  residual <= {res:6d}  zeros = {da}*{acc} = {z:6d}  '
              f'margin {z - res:6d}  fibres needed {res // da + 1}')
