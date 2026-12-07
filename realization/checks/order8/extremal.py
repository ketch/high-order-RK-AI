"""Does a 10-stage datum of order 8 and index m exist in characteristic P when P divides 17m^3-5m^2-680m-1600?  (m,P) = (2,79), (3,1613), (4,23); P > m+8, so every step of the
proof except the last one holds modulo P.  If the data exist, the statements of the proof (D(1) on both sides, dimensions, supports, types (iii), (3), c/2, ...) are tested
on real 10-stage data, and the last arithmetic step is seen to be necessary.
Construction.  Left side: stages 1..4 with nodes 0,c2,c3,c and a row p on 2..4 with functional x^k -> c^(k+1)/(mu+k+1) that kills F_3 (mu = 0); right side: the same for the reflected datum
(mu = m, nodes 0,1-c9,1-c8,d).  S_4 is then known as P_4 + F_4, F_4 = K^3 (values at stages 2,3,4).  A stage with node x is a functional on S_4 with lam(C y) = x lam(y), y in S_3: a two-dimensional
space L(x).  The pairing T_3 x E_4 + T_4 x E_3 is a linear system for the node tensors; A is the solution of a linear system.     Run: python3 -B extremal.py"""
import random
from own import *
from methods import integ
class Side:
    def __init__(S, F, mu, nodes):
        P = F.P; S.F, S.mu = F, mu; c = nodes[-1]; S.N = nodes; u, v = nodes[1], nodes[2]
        p = F.solve([[pow(x, k, P) for x in nodes[1:]] + [pow(c, k + 1, P)*F.inv(mu + k + 1)] for k in (1, 2, 3)], 3)[0]; assert all(p)
        # unknown a32,a42,a43: pA = p(c-C) at stages 2,3;  p C A C eta = c^4/((mu+4)(mu+2))
        a, N = F.solve([[p[1], p[2], 0, p[0]*(c - u)], [0, 0, p[2], p[1]*(c - v)], [p[1]*v*u, p[2]*c*u, p[2]*c*v, pow(c, 4, P)*F.inv((mu + 4)*(mu + 2))]], 3); assert not N
        i1 = F.inv(mu + 1); A = [[0]*4, [u*i1, 0, 0, 0], [v*i1 - a[0], a[0], 0, 0], [c*i1 - a[1] - a[2], a[1], a[2], 0]]
        S.D = D = Datum(F, A, nodes, [1]*4, [0]*4, 0, 5, mu, kmax=4); assert D.f == [0, 0, 1, 2, 3] and not any(D.dot([0] + p, y) for y in D.Fk[3])
        # abstract S_4: coordinates (P_0..P_4 ; defect at stages 2,3,4), vector at stage i = P(c_i) + defect_i
        S.S4 = [[int(i == j) for j in range(8)] for i in range(8)]; S.S3 = S.S4[:4] + [[0]*5 + y[1:] for y in D.Fk[3]]
    def vec(S, y): P = S.F.P; return [(sum(y[k]*pow(x, k, P) for k in range(5)) + (y[4 + i] if i else 0)) % P for i, x in enumerate(S.N)]
    def back(S, w, q): P = S.F.P; return q + [(w[i] - sum(q[k]*pow(S.N[i], k, P) for k in range(5))) % P for i in (1, 2, 3)]
    def opC(S, y): assert y[4] % S.F.P == 0; return S.back([a*b for a, b in zip(S.N, S.vec(y))], [0] + y[:4])
    def opA(S, y): assert y[4] % S.F.P == 0; return S.back(S.D.Av(S.vec(y)), [0] + [y[i]*S.F.inv(S.mu + i + 1) % S.F.P for i in range(4)])
    def L(S, x):
        """(evaluation of P at x ; 0) and (0 ; phi), phi(C-x)F_3 = 0, normalized so that the stages 2,3,4 are (1;1)"""
        P = S.F.P; ph = S.F.ker([[(a - x)*b for a, b in zip(S.N[1:], y[5:])] for y in S.S3[4:]], 3); assert len(ph) == 1; ph = ph[0]
        if x % P in S.N[1:]: j = S.N[1:].index(x % P); assert sum(map(bool, ph)) == 1; ph = [a*S.F.inv(ph[j]) % P for a in ph]
        B = [[pow(x, k, P) for k in range(5)] + [0]*3, [0]*5 + ph]
        for y in S.S3:
            z = S.opC(y); assert all((sum(a*b for a, b in zip(l, z)) - x*sum(a*b for a, b in zip(l, y))) % P == 0 for l in B)
        return B
def attempt(P, m, rng, c=None, d=None):
    F = Field(P); dot = lambda u, v: sum(a*b for a, b in zip(u, v)) % P
    if c is None: De = F.inv((m + 8)*(2*m + 5)); c, d = 2*(7*m + 20)*De % P, 2*(m + 4)*(m + 5)*De % P
    c1 = (1 - d) % P; c2, c3, c8, c9 = [rng.randrange(1, P) for _ in range(4)]; nodes = [0, c2, c3, c, c1, c8, c9, 1]
    if len(set(nodes)) < 8: return None
    try: S, T = Side(F, 0, [0, c2, c3, c]), Side(F, m, [0, (1 - c9) % P, (1 - c8) % P, d])
    except AssertionError: return None                                          # special random nodes: draw again
    Lx, Ly = [S.L(x) for x in nodes], [T.L((1 - x) % P) for x in nodes]; rows = []; ix = lambda k, a, b: 4*k + 2*a + b; fac = F.inv(factorial(m))
    pairs = [(w, y) for w in T.S3 for y in S.S4] + [(w, y) for w in T.S4 for y in S.S3]
    for w, y in pairs: rows.append([dot(Ly[k][a], w)*dot(Lx[k][b], y) % P for k in range(8) for a in (0, 1) for b in (0, 1)] + [integ(F, w[:5], y[:5], m)*fac % P])
    def lin(*t):
        v = [0]*33
        for i, x in t: v[i] = x
        rows.append(v)
    for a in (0, 1): lin((ix(0, a, 1), 1)); lin((ix(7, 1, a), 1))                # stage 1: (1;0); stage 10: (1;0) for the rows
    for k in (1, 2): [lin((ix(k, a, 0), 1), (ix(k, a, 1), -1)) for a in (0, 1)]  # stages 2,3: (1;1)
    for k in (5, 6): [lin((ix(k, 0, b), 1), (ix(k, 1, b), -1)) for b in (0, 1)]  # stages 8,9 for the rows
    sol = F.solve(rows, 32)
    if sol is None: return 'pairing system inconsistent'
    M, N = sol; info = f'pairing system solvable, {len(N)} free parameters'
    for v in N: t = rng.randrange(P); M = [(a + t*b) % P for a, b in zip(M, v)]
    M = [[[M[ix(k, a, b)] for b in (0, 1)] for a in (0, 1)] for k in range(8)]   # M[k][row index a][column index b]
    def split(X, p0, p1):                                                       # X[a][b] = q0[a] p0[b] + q1[a] p1[b]
        D = F.inv(p0[0]*p1[1] - p0[1]*p1[0]); return [(X[a][0]*p1[1] - X[a][1]*p1[0])*D % P for a in (0, 1)], [(X[a][1]*p0[0] - X[a][0]*p0[1])*D % P for a in (0, 1)]
    E, B = [None]*10, [None]*10; node = [0, 1, 2, 3, 3, 4, 4, 5, 6, 7]; tr = lambda X: [[X[b][a] for b in (0, 1)] for a in (0, 1)]
    E[0] = [1, 0]; B[0] = [M[0][0][0], M[0][1][0]]
    for i in (1, 2): E[i] = [1, 1]; B[i] = [M[i][0][0], M[i][1][0]]
    E[3], E[4] = [1, 1], [1, rng.randrange(2, P)]; B[3], B[4] = split(M[3], E[3], E[4])
    for i, k in ((7, 5), (8, 6)): B[i] = [1, 1]; E[i] = [M[k][0][0], M[k][0][1]]
    B[9] = [1, 0]; E[9] = [M[7][0][0], M[7][0][1]]
    B[6], B[5] = [1, 1], [1, rng.randrange(2, P)]; E[6], E[5] = split(tr(M[4]), B[6], B[5])
    comb = lambda l, v: [(v[0]*a + v[1]*b) % P for a, b in zip(*l)]; ev = [comb(Lx[node[i]], E[i]) for i in range(10)]; co = [comb(Ly[node[i]], B[i]) for i in range(10)]
    assert all(sum(dot(co[i], w)*dot(ev[i], y) for i in range(10)) % P == integ(F, w[:5], y[:5], m)*fac % P for w, y in pairs)
    var = {(i, j): t for t, (i, j) in enumerate((i, j) for i in range(10) for j in range(i))}; n = len(var); rows = []
    for y in S.S3:                                                              # A ev(y) = ev(A y)
        ay = S.opA(y)
        for i in range(10):
            v = [0]*(n + 1); v[n] = dot(ev[i], ay)
            for j in range(i): v[var[i, j]] = dot(ev[j], y)
            rows.append(v)
    for w in T.S3:                                                              # co(w) A = co(w A)
        aw = T.opA(w)
        for j in range(10):
            v = [0]*(n + 1); v[n] = dot(co[j], aw)
            for i in range(j + 1, 10): v[var[i, j]] = dot(co[i], w)
            rows.append(v)
    sol = F.solve(rows, n)
    if sol is None: return info + '; system for A inconsistent'
    a, N = sol; info += f'; system for A solvable, {len(N)} free parameters'
    for v in N: t = rng.randrange(P); a = [(x + t*y) % P for x, y in zip(a, v)]
    A = [[a[var[i, j]] if j < i else 0 for j in range(10)] for i in range(10)]; one = [1] + [0]*7
    return info, Datum(F, A, [nodes[k] for k in node], [dot(l, one) for l in ev], [dot(l, one) for l in co], m, 8)
def test(D, P, m):
    """every statement of Section 2 (q = 4) on a 10-stage datum"""
    F, q = D.F, 4; R = D.reflect(); bad = D.violations(8); print('  violations by word length 0..8:', bad); assert not any(bad[:8]) and D.b[9]
    for X, nm in ((D, 'columns'), (R, 'rows')):
        assert check_lemmas(X, nm, 8) == (True, False) and X.f[1:5] == [0, 1, 2, 3] and X.e[:5] == [1, 2, 4, 6, 8] and all(X.sep[:5])
    (nx, xr), (nv, vr) = D.low(3), R.low(3); assert nx == 5 and nv == 5; x, g, v, om = xr[:10], xr[10:], vr[:10], vr[10:]
    Mv, Tv = types(D, v[::-1], 4); Mx, Tx = types(R, x[::-1], 4); print('  v:', Tv, ' x:', Tx); assert Tv == ['iii'] == Tx
    assert D.dot(v[::-1], x) == 0 == D.dot(v[::-1], D.Av(x)) and integ(F, om, g, m) == 0 == integ(F, om, D.lA(xr)[10:], m)
    c, d, n = D.c[4], R.c[4], m + 6; assert D.c[3] == c and R.c[3] == d; pr = lambda a, b: [a*b % P, -(a + b) % P, 1]
    mon = lambda f: [y*F.inv(f[3]) % P for y in f[1:4]]
    assert mon(g) == pr(c, c*F.inv(2)) and mon(om) == pr(d, d*F.fr(m + 2, m + 4)), 'lam, kap'
    Qm = lambda t: (24 - 36*n*t + 12*n*(n + 1)*t*t - n*(n + 1)*(n + 2)*t**3) % P; assert Qm(c) == 0 == Qm(c*F.inv(2)) == Qm(1 - d) and (1 - d*F.fr(m + 2, m + 4) - c*F.inv(2)) % P == 0
    print(f'  all statements of the proof up to the last line hold; c_4=c_5={c}, c_6=c_7={(1-d)%P}, third root c/2={c*F.inv(2)%P}')
if __name__ == '__main__':
    rng = random.Random(1)
    for m, P in ((2, 79), (3, 1613), (4, 23)):
        assert (17*m**3 - 5*m**2 - 680*m - 1600) % P == 0 and P > m + 8; print(f'm={m}, P={P}'); seen = {}
        for t in range(3000):
            r = attempt(P, m, rng)
            if isinstance(r, tuple): break
            seen[r] = seen.get(r, 0) + 1
        print('  attempts:', seen, '| last:', r if not isinstance(r, tuple) else r[0])
        if not isinstance(r, tuple): continue
        D = r[1]; test(D, P, m)
        with open(f'datum_m{m}_F{P}.txt', 'w') as f:
            f.write(f'# 10-stage datum of order 8 and index {m} over F_{P} (extremal.py): b w eta = l_m(w^ 1) for |w| <= 7.  It exists because {P} divides 17m^3-5m^2-680m-1600.\n')
            f.write('c ' + ' '.join(map(str, D.c)) + '\neta ' + ' '.join(map(str, D.eta)) + '\nb ' + ' '.join(map(str, D.b)) + '\n' + ''.join('A ' + ' '.join(map(str, r_)) + '\n' for r_ in D.A))
    # controls: the same construction for other primes (c, d from the two linear equations), and for random c, d
    for m, P in ((2, 83), (0, 79), (1, 101), (3, 79)):
        res = {}
        for t in range(200): r = attempt(P, m, rng); k = r if not isinstance(r, tuple) else 'EXISTS'; res[k] = res.get(k, 0) + 1
        print(f'control m={m}, P={P}:', res); assert 'EXISTS' not in res
    res = {}
    for t in range(3000): r = attempt(79, 2, rng, rng.randrange(1, 79), rng.randrange(1, 79)); k = r if not isinstance(r, tuple) else f'EXISTS c={r[1].c[3]} d={(1-r[1].c[6])%79}'; res[k] = res.get(k, 0) + 1
    print('m=2, P=79, random c, d:', res)
