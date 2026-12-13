"""Rational reconstruction of the per-node norms modulo p and the gcd test.
Usage: reconstruct.py p nodes1.out nodes2.out ...
Degree bounds (numerator, denominator): Norm(y/h) and Norm(z/k): (125, 125);
Norm(Q/(h^2 k^4)): (910, 750).  The first n = a + b + 1 accepted nodes are used, the rest check."""
import sys
from flint import nmod_poly, nmod

p = int(sys.argv[1])
data = {}
for fn in sys.argv[2:]:
    for line in open(fn):
        t = line.split()
        if t[1] == 'ok':
            data[int(t[0])] = [int(x) for x in t[2:6]]
nodes = sorted(data)
print('prime', p, 'accepted nodes', len(nodes), 'range', nodes[0], nodes[-1])

def interp(xs, ys):
    """Newton interpolation mod p, returns nmod_poly of degree < len(xs)."""
    n = len(xs); c = [y % p for y in ys]
    for j in range(1, n):
        for i in range(n - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) * pow((xs[i] - xs[i - j]) % p, -1, p) % p
    P = nmod_poly([c[n - 1]], p)
    X = nmod_poly([0, 1], p)
    for i in range(n - 2, -1, -1):
        P = P * (X - xs[i]) + c[i]
    return P

def ratrec(xs, ys, a, b):
    n = a + b + 1
    xs0, ys0 = xs[:n], ys[:n]
    P = interp(xs0, ys0)
    X = nmod_poly([0, 1], p)
    M = nmod_poly([1], p)
    for x in xs0: M = M * (X - x)
    r0, r1, t0, t1 = M, P, nmod_poly([0], p), nmod_poly([1], p)
    while r1.degree() > a:
        q, r = divmod(r0, r1)
        r0, r1 = r1, r
        t0, t1 = t1, t0 - q * t1
    num, den = r1, t1
    assert den.degree() <= b, ('denominator too large', den.degree())
    g = den.gcd(num)
    num, den = num // g, den // g
    lc = den.coeffs()[-1]; inv = pow(int(lc), -1, p)
    num, den = num * inv, den * inv
    # check all nodes
    bad = 0
    for x, y in zip(xs, ys):
        if int(den(x)) == 0 or int(num(x)) * pow(int(den(x)), -1, p) % p != y % p:
            bad += 1
    return num, den, bad

def monic(P):
    return P * pow(int(P.coeffs()[-1]), -1, p)

res = {}
names = ['QL', 'QR', 'Y', 'Z']
import os
if os.environ.get('LOOSE'):
    # proved a priori bounds: hyperplane degrees <= 175 (Bezout count 35*5 on the full central curve),
    # w-degree 40, so deg N <= 2*175+4*175+4*40 = 1210 and the normalizer has degree <= 6*175 = 1050
    bounds = {'QL': (1210, 1050), 'QR': (1210, 1050), 'Y': (175, 175), 'Z': (175, 175)}
else:
    bounds = {'QL': (910, 750), 'QR': (910, 750), 'Y': (125, 125), 'Z': (125, 125)}
print('degree bounds', bounds)
for k, nm in enumerate(names):
    ys = [data[x][k] for x in nodes]
    a, b = bounds[nm]
    num, den, bad = ratrec(nodes, ys, a, b)
    res[nm] = (num, den)
    print(f'Norm {nm}: numerator degree {num.degree()}, denominator degree {den.degree()}, '
          f'checked on {len(nodes)} nodes ({len(nodes) - a - b - 1} beyond interpolation), mismatches {bad}')
Dh = res['Y'][1]; Dk = res['Z'][1]
print('D_h degree', Dh.degree(), ' D_k degree', Dk.degree())
X = nmod_poly([0, 1], p)
out = {}
for nm in ['QL', 'QR']:
    num, den = res[nm]
    T = num * Dh**2 * Dk**4 if nm == 'QL' else num * Dh**4 * Dk**2   # Q_L has bidegree (2,4), Q_R (4,2)
    q, r = divmod(T, den)
    assert r == 0, f'{nm}: not a polynomial'
    out[nm] = monic(q)
    print(f'N_{nm[1]} = Norm(Q_{nm[1]} / normalizing powers) * D_h^a D_k^b is a polynomial of degree {q.degree()}')
NL, NR = out['QL'], out['QR']
# reflection: N_R(w) vs N_L(1-w)
NL_refl = monic(NL(1 - X))
print('[M] reflection identity N_R(w) = c N_L(1-w):', NR == NL_refl)
g = monic(NL.gcd(NR))
print('gcd degree', g.degree())
A = nmod_poly([-1, 2], p)
Bq = nmod_poly([1, -18, 84, -132, 66], p)
target = monic(A**10 * Bq**2)
print('[M] gcd(N_L, N_R) = (2w-1)^10 (66w^4-132w^3+84w^2-18w+1)^2 up to a unit:', g == target)
q, r = divmod(NL, target)
print('[M] A^10 B^2 divides N_L:', r == 0, '; quotient coprime to A*B:', q.gcd(A * Bq).degree() == 0)
print('B squarefree mod p:', Bq.gcd(Bq.derivative()).degree() == 0, '; gcd(A,B) = 1:', A.gcd(Bq).degree() == 0)
# orders at 0 and 1, factorization degrees of the gcd
def order_at(P, c):
    k = 0
    L = nmod_poly([-c % p, 1], p)
    while True:
        q, r = divmod(P, L)
        if r != 0: return k
        P = q; k += 1
print('ord_0 N_L', order_at(NL, 0), 'ord_1 N_L', order_at(NL, 1), 'N_L(0), N_L(1) nonzero:', int(NL(0)) != 0, int(NL(1)) != 0)
print('ord_0 D_h, D_k:', order_at(Dh, 0), order_at(Dk, 0), ' ord_1:', order_at(Dh, 1), order_at(Dk, 1))
import os
open(os.environ.get('SAVE', '/dev/null'), 'w').write(' '.join(str(int(c)) for c in NL.coeffs()) + '\n')
fac = NL.factor()
print('N_L factor degrees (deg:mult):', sorted([(f.degree(), m) for f, m in fac[1]]))
