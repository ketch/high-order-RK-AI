"""Spec files for the free pencil of ordinary II-alpha F2 over its cubic point set (Singular component in
logs/pencil_chart2.out) and, once known, the isolated pencil bases of ordinary II-beta F2."""
import sys, json, sympy as sp
sys.path.insert(0, '../o14_a2_endcharts_b')
import a2lib
a, b, T = a2lib.a, a2lib.b, sp.Symbol('T')
def terms(p):
    P = sp.Poly(sp.expand(p), a, b)
    return [[int(i), int(j), str(sp.Rational(c).p), str(sp.Rational(c).q)] for (i, j), c in zip(P.monoms(), P.coeffs())]
def coeffs(p):
    P = sp.Poly(sp.expand(p), T)
    return [str(sp.Rational(P.coeff_monomial(T**e))) for e in range(P.degree() + 1)]
def write(name, chart, m, aT, bT):
    rows, h, q, g = a2lib.chart(chart)
    json.dump(dict(name=name, m=coeffs(m), a=coeffs(aT) if aT != 0 else ['0'], b=coeffs(bT) if bT != 0 else ['0'],
                   h=[terms(x) for x in h], q=[terms(x) for x in q]), open('specs/%s.json' % name, 'w'))
if __name__ == '__main__':
    # chart 2: 137781 b^3 - 181035 b^2 - 18750 b - 5500 = 0, 122472 b^2 + 83450 a - 122175 b - 88350 = 0
    write('pencil_chart2_cubic', 2, 137781 * T**3 - 181035 * T**2 - 18750 * T - 5500,
          sp.Rational(1, 83450) * (-122472 * T**2 + 122175 * T + 88350), T)
    print('ok')

def chart3_bases():
    # isolated pencil bases of ordinary II-beta F2 (chart 3; (a, b) = (k, x)); theta = b
    write('pencil_chart3_d2', 3, 8 * T**2 - 22 * T + 17, (13 - 4 * T) / sp.Integer(6), T)
    m10 = (49392*T**10 - 353976*T**9 + 1111460*T**8 - 1998118*T**7 + 2253004*T**6 - 1642463*T**5 + 772525*T**4
           - 228480*T**3 + 40402*T**2 - 3845*T + 150)
    a10 = -(327148429282416*T**9 - 2309555840275320*T**8 + 7109633831290340*T**7 - 12444479300645494*T**6
            + 13517980999724484*T**5 - 9332146887908607*T**4 + 4037531491669689*T**3 - 1042923975498306*T**2
            + 145314287328902*T - 8302746544885) / sp.Integer(148469647174)
    write('pencil_chart3_d10', 3, m10, a10, T)
    write('pencil_chart3_d3', 3, 34 * T**3 - 135 * T**2 + 163 * T - 63, -(68 * T**2 - 185 * T + 81) / sp.Integer(33), T)

if __name__ == '__main__':
    chart3_bases(); print('chart 3 bases written')

def special_points():
    """Exact special points of the chart curves over base-point values (Section 5): theta = a."""
    import json as _j
    cub = 18 * T**3 - 39 * T**2 + 25 * T - 3
    write('pt_chart1_half', 1, 2 * T - 1, T, sp.Integer(-1))
    write('pt_chart3_cubic_half', 3, cub, T, sp.Rational(1, 2))
    write('pt_chart3_cubic_x2', 3, cub, T, sp.Rational(36, 17) * T**2 - sp.Rational(63, 17) * T + sp.Rational(45, 17))
    for n in ('pt_chart3_cubic_half', 'pt_chart3_cubic_x2'):
        d = _j.load(open('specs/%s.json' % n)); d['flag'] = 'F4'; _j.dump(d, open('specs/%s.json' % n, 'w'))

if __name__ == '__main__':
    special_points(); print('special points written')
