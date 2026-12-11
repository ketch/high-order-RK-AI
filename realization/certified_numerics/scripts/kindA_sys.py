"""kindA_sys.py OUTDIR: square systems for kind A of ../one_more/order16_30b (NOTES Section 3), built
from the same formulas as ../one_more/order16_30b/kindA.sing.py (copied below, unchanged in meaning).
Unknowns b, a, u (u = 1/x).  Equations: the three third differences of Q_j = P(j) u^j m_j, j = 1..6,
each divided by the largest power of u (u != 0) and by its content.  Extras (step 4): the three
exclusion conditions of the NOTES (q3^2 - 3 q2 q4, q2, q4), the nonzero conditions of the state and
the moments Q_1..Q_6 (N9 != 0).  Writes OUTDIR/kindA_<state>.sys."""
import sys, os
import sympy as S
out = sys.argv[1]
P = lambda j: (j+1)*(j+2)*(j+3)*(j+4)
st = {}
st['Ia'] = dict(m=['b', 'a', '6', '12', '20', '30'], non='u')
st['IIa'] = dict(m=['b']+['%d*(a^%d-(6*a^4-15*a^3+10*a^2))' % (j, j-2) for j in range(2, 7)], non='u*a*(a-1)')
n = ['0']; F = ['(1+b)', '2', '3', '4', '5']
for j in range(5):
    n.append('(a*%s+%s)' % (n[-1], F[j]))
p = '(5*a^4-6*a^5+2*a^6)'; r = '(-(5*%s-6*%s+2*%s))' % (n[3], n[4], n[5])
st['Ib'] = dict(m=['%s*a^%d+%s*%s' % (r, j, p, n[j-1]) for j in range(1, 7)], non='u*a')
sg = '(4*b^3-9*b^2+5*b+a*(-6*b^2+15*b-10))'; bb = '(b*(4*a-5)-(6*a-5)*(a-1))'
st['IIb'] = dict(m=['a^3*(a-1)*%s*b^%d+%s*b^3*((1-b)*a^%d-a^2*(6*a^2-15*a+10)*(a-b))' % (bb, j, sg, j-1) for j in range(1, 7)], non='u*a*(a-1)*b')
b, a, u = S.symbols('b a u')
loc = {'a': a, 'b': b, 'u': u}
def E(s):
    return S.sympify(s.replace('^', '**'), locals=loc)
def fmt(e):
    s = str(S.expand(e)).replace('**', '^')
    assert '(' not in s and '/' not in s
    return s
for name, d in st.items():
    Q = [None] + [P(j) * u**j * E(d['m'][j-1]) for j in range(1, 7)]
    eqs = []
    for j in (1, 2, 3):
        e = S.expand(Q[j+3] - 3*Q[j+2] + 3*Q[j+1] - Q[j])
        pe = S.Poly(e, b, a, u)
        k = min(m[2] for m in pe.monoms())
        e = S.expand(e / u**k)
        e = S.Poly(e, b, a, u).primitive()[1].as_expr()
        eqs.append(e)
    A = S.expand((Q[3] - 2*Q[2] + Q[1]) / 2); B = S.expand(Q[2] - Q[1] - 10*A); C = S.expand(Q[1] - 20*A - 5*B)
    def integ(e):
        return S.Poly(e, b, a, u).clear_denoms(convert=True)[1].as_expr()
    with open(os.path.join(out, 'kindA_%s.sys' % name), 'w') as fh:
        fh.write('vars: b a u\n')
        for i, e in enumerate(eqs):
            fh.write('E%d: %s\n' % (i+1, fmt(e)))
        fh.write('extra_q3q3m3q2q4: %s\n' % fmt(integ(B**2 - 3*A*C)))
        fh.write('extra_q2: %s\n' % fmt(integ(A)))
        fh.write('extra_q4: %s\n' % fmt(integ(C)))
        fh.write('extra_nonzero: %s\n' % fmt(E(d['non'])))
        for j in range(1, 7):
            fh.write('extra_Q%d: %s\n' % (j, fmt(integ(Q[j]))))
    print(name, [S.Poly(e, b, a, u).total_degree() for e in eqs])
