"""kindA_sys2.py OUTDIR: kind A systems of ../one_more/order16_30b (NOTES Section 3), with the degenerate
components removed by exact operations over Q (no Groebner basis):
 (1) the moment vector (Q_1..Q_6) is a functional up to scale, and N9 != 0 at an admissible point, so all
     Q_j may be divided by G = gcd(Q_1, ..., Q_6) (over Q[b,a,u]): where G != 0 the divided vector is a
     nonzero multiple; where G = 0 the original vector is 0 (not admissible).  [P]
 (2) each third difference E_i is divided by the largest power of each factor of the state's nonzero
     product (u, a, a-1, b as in kindA.sing.py), checked exactly by polynomial division.  [P]
 (3) state II alpha: the change of unknowns b = q(a,u) + (a-1) beta (q read off from the component
     {a = 1, b = q} found modulo a prime; any polynomial q gives a valid change of unknowns where a != 1),
     then division by powers of a-1.  [P]
Extras (step 4) are rewritten in the new unknowns.  Writes OUTDIR/kindA2_<state>.sys."""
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
b, a, u, be, v = S.symbols('b a u be v')
loc = {'a': a, 'b': b, 'u': u}
E_ = lambda s: S.sympify(s.replace('^', '**'), locals=loc)
def fmt(e):
    s = str(S.expand(e)).replace('**', '^')
    assert '(' not in s and '/' not in s
    return s
def divide_out(e, fac, gens):
    k = 0
    while True:
        q, rem = S.div(S.Poly(e, *gens), S.Poly(fac, *gens))
        if rem.is_zero and not q.is_zero:
            e = q.as_expr(); k += 1
        else:
            return e, k
qIIa = -(336*a**4*u**3 - 378*a**4*u**2 - 840*a**3*u**3 + 108*a**4*u + 945*a**3*u**2 + 504*a**2*u**3
         - 270*a**3*u - 630*a**2*u**2 + 180*a**2*u + 63*a*u**2 - 18*u)
for name, d in st.items():
    Q = [P(j) * u**j * E_(d['m'][j-1]) for j in range(1, 7)]
    G = Q[0]
    for q in Q[1:]:
        G = S.gcd(G, q)
    G = S.factor(G)
    Q = [S.cancel(q / G) for q in Q]
    log = ['gcd of the moments: %s' % G]
    gens = (b, a, u)
    if name == 'IIa':
        Q = [S.expand(q.subs(b, qIIa + (a - 1) * be)) for q in Q]
        gens = (be, a, u)
    if name == 'Ib':
        # (4) state I beta: at u = infinity the closure contains the curve {a = 0}; new unknown v = a u
        #     (u = v/a, a != 0), moments multiplied by a^7 (a common nonzero factor of the functional)
        Q = [S.expand(S.cancel(q.subs(u, v / a) * a**7)) for q in Q]
        gens = (b, a, v)
    non0 = a * v if name == 'Ib' else E_(d['non'])
    eqs = []
    for j in range(3):
        e = S.expand(Q[j+3] - 3*Q[j+2] + 3*Q[j+1] - Q[j])
        divs = []
        for fac in S.factor_list(non0)[1]:
            e, k = divide_out(e, fac[0], gens)
            divs.append('%s^%d' % (fac[0], k))
        e = S.Poly(e, *gens).primitive()[1].as_expr()
        eqs.append(e); log.append('E%d divided by %s; factors: %s' % (j+1, ' '.join(divs),
                                  [(str(f) if len(str(f)) < 40 else 'deg %d' % S.Poly(f, *gens).total_degree(), m) for f, m in S.factor_list(e)[1]]))
    A = S.expand((Q[2] - 2*Q[1] + Q[0]) / 2); B = S.expand(Q[1] - Q[0] - 10*A); C = S.expand(Q[0] - 20*A - 5*B)
    integ = lambda e: S.Poly(S.expand(e), *gens).clear_denoms(convert=True)[1].as_expr() if S.expand(e) != 0 else S.Integer(0)
    non = E_(d['non'])
    if name == 'IIa':
        non = S.expand(non.subs(b, qIIa + (a - 1) * be))
    if name == 'Ib':
        non = a * v
    vn = [str(g) for g in gens]
    with open(os.path.join(out, 'kindA2_%s.sys' % name), 'w') as fh:
        fh.write('# ' + '\n# '.join(log) + '\n')
        fh.write('vars: %s\n' % ' '.join(vn))
        for i, e in enumerate(eqs):
            fh.write('E%d: %s\n' % (i+1, fmt(e)))
        fh.write('extra_q3q3m3q2q4: %s\n' % fmt(integ(B**2 - 3*A*C)))
        fh.write('extra_q2: %s\n' % fmt(integ(A)))
        fh.write('extra_q4: %s\n' % fmt(integ(C)))
        fh.write('extra_nonzero: %s\n' % fmt(non))
        for j in range(6):
            fh.write('extra_Q%d: %s\n' % (j+1, fmt(integ(Q[j]))))
    print(name, '\n  ' + '\n  '.join(log), '\n  degrees', [S.Poly(e, *gens).total_degree() for e in eqs])
