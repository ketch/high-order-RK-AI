"""Build the exact 19-stage order-12 tableau on the branch v8 = 1/2 in the tower
K12 = Q(t) (h12(t) = 0, t = v6), K24 = K12(w) (w^2 = delta, v9, v10 = (-q1 +- w)/(2 q2)),
K48 = K24(s) (s^2 = disc, the discriminant of the sigma2-quadratic, an element of K12),
K96 = K48(r) (r^2 = disc_r = sigma1^2 - 4 sigma2; r2, r3 = (sigma1 +- r)/2),
for rational x11, h6, c2; check every step exactly and write the tableau in the tower layout of spancheck.py.
python3 build_exact.py X11 H6 C2 OUT"""
import sys, time, pickle
sys.set_int_max_str_digits(0)
from fractions import Fraction as Fr
T0 = time.time()
X11s, H6s, C2s, OUT = sys.argv[1:5]
sys.argv = [sys.argv[0], X11s, H6s, C2s]
src = open('step2_line.py').read()
src = src[:src.index("# discriminant of N and a numerical look")]
exec(src)                                    # K12, K24 (T2), X, L, al, be, N (sigma2-quadratic)
disc = N[1]*N[1]-4*N[2]*N[0]
assert disc.u1 == 0
import fields
K48, c48 = fields.quad_ext(fields.t2_conv, T2(disc.u0), 'K48')
S_ = K48(T2.const(0), T2.const(1))          # s = sqrt(disc)
sig2 = (K48(-N[1])+S_)/K48(2*N[2])
sig1 = K48(al)+K48(be)*sig2
discr = sig1*sig1-4*sig2
K96, c96 = fields.quad_ext(c48, discr, 'K96')
R_ = K96(K48.const(0), K48.const(1))        # r = sqrt(disc_r)
r2 = (K96(sig1)+R_)/2; r3 = (K96(sig1)-R_)/2
print('tower built', time.time()-T0, flush=True)
# everything in K96 now
def up(x):                                   # K24 (T2) -> K96
    return K96(K48(x))
H.set_field(c96)
Xb = [up(x) for x in X]; X11b = K96.const(Fr(X11s)); H6b = K96.const(Fr(H6s)); C2b = K96.const(Fr(C2s))
print('linear system zero in K96:', all(v == 0 for v in H.linear_system(Xb, X11b)), time.time()-T0, flush=True)
Lb = H.left_half(C2b, Xb, X11b)
Rb = H.right_half(r2, r3, H6b, Xb)
import construct
t19, e2, Sb = construct.step2_eqs(Lb, Rb, Xb)
print('t19 == 0:', t19 == 0, ' S1 - y S0 == 0:', e2 == 0, time.time()-T0, flush=True)
th_ = construct.theta(Lb, Rb, Sb)
nl = H.nonlinear(Lb, Rb, th_, Sb)
print('three nonlinear equations zero:', [v == 0 for v in nl], time.time()-T0, flush=True)
A, b, c = H.tableau(Lb, Rb, th_, Sb)
print('tableau assembled', time.time()-T0, flush=True)
# row sums = nodes, and b sums to 1
print('row sums equal nodes:', all(sum(A[i][:i], K96.const(0)) == c[i] for i in range(19)), ' sum b = 1:', sum(b, K96.const(0)) == 1, flush=True)
# export (pickle of the components first)
def comps(x):
    """K96 element -> dict {(i, j, k, l): Fraction} for t^i w^j s^k r^l"""
    out = {}
    for l, u in enumerate((x.u0, x.u1)):
        for k, v in enumerate((u.u0, u.u1)):
            for j, z in enumerate((v.u0, v.u1)):
                for i, cf in enumerate(z.v.coeffs()):
                    if cf != 0: out[(i, j, k, l)] = Fr(int(cf.p), int(cf.q))
    return out
def fmt(dct):
    if not dct: return '0'
    parts = []
    for (i, j, k, l), cf in sorted(dct.items()):
        mon = '*'.join(x for x in (('t^%d' % i if i > 1 else 't') if i else '', ('w' if j else ''), ('s' if k else ''), ('r' if l else '')) if x)
        cs = str(cf)
        parts.append(('(%s)' % cs if '/' in cs or cs.startswith('-') else cs)+('*'+mon if mon else ''))
    return ' + '.join(parts)
def k12poly(z, var='t'):
    return ' + '.join('(%s)*%s^%d' % (Fr(int(c.p), int(c.q)), var, i) for i, c in enumerate(z.v.coeffs()) if c != 0)
pickle.dump(dict(A=[[comps(x) for x in row] for row in A], b=[comps(x) for x in b]), open(OUT+'.pkl', 'wb'))
print('pickled', time.time()-T0, flush=True)
lc = NF.m.coeffs()[-1]
hmon = [Fr(int(c.p), int(c.q))/Fr(int(lc.p), int(lc.q)) for c in NF.m.coeffs()]
with open(OUT, 'w') as f:
    f.write('# exact explicit Runge-Kutta method, 19 stages, classical order 12 (realization/one_more/order12_exact, build_exact.py)\n')
    f.write('# branch c_8 = c_3 = a/2 of CHECK.md (one_more_order12_nonlinear); parameters x11 = %s, h6 = %s, c2 = %s\n' % (X11s, H6s, C2s))
    f.write('# tower: t = c_6/c_4 (degree 12), w^2 = delta(t) (c_9, c_10 conjugate), s^2 = disc(t), r^2 = disc_r(t, w, s); total degree 96\n')
    f.write('var t ' + ' + '.join('(%s)*t^%d' % (cf, i) for i, cf in enumerate(hmon) if cf != 0) + '\n')
    f.write('var w w^2 - (' + k12poly(T2.delta) + ')\n')
    f.write('var s s^2 - (' + k12poly(disc.u0) + ')\n')
    f.write('var r r^2 - (' + fmt(comps(K96(discr))) + ')\n')
    for i in range(19):
        for j in range(i):
            if not A[i][j] == 0: f.write('a %d %d %s\n' % (i+1, j+1, fmt(comps(A[i][j]))))
    for i in range(19): f.write('b %d %s\n' % (i+1, fmt(comps(b[i]))))
print('wrote', OUT, time.time()-T0, flush=True)
