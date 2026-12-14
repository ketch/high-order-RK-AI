"""Group D verifier: the msolve parametrization (discovery only) is checked in the algebra F_p[X]/(m).

Usage: python3 pure_verify.py MSOLVE_OUT [--perturb]
Checks (own code): m squarefree; the seven equations vanish in the algebra; the 7x7 Jacobian, the guards
(X, X-1, d0, z, 1+z, y, k, k-1, n1, 4X-5) and the coordinate functions E3, u, n6 at the centre are units;
the leading moment n1 is a unit (o_p = 0).  Then Hensel gives deg m distinct characteristic-zero
centres, each the origin of one smooth germ with Delta = t (v(Delta) = 1).
"""
import ast
import sys
import sympy as sp
from common import *  # noqa
import pure_system as ps


def main(path, perturb=False):
    s = open(path).read().strip().rstrip(':')
    d = ast.literal_eval(s)
    pchar, nv, deg, names, lin = d[1][0], d[1][1], d[1][2], d[1][3], d[1][4]
    assert pchar == P and lin == [0] * (nv - 1) + [1], 'parametrization not in the last variable'
    blk = d[1][5][1]
    elim = blk[0][1]
    assert blk[1] == [0, [1]]
    A = Algebra(elim, P)
    assert is_squarefree(elim, P)
    Xv = A.gen()
    vals = {}
    # entries are [[deg, coeffs]] (prime field, denominator 1); the sign convention is tested below
    for name, ent in zip(names[:-1], blk[2]):
        vals[name] = A.elt(ent[0][1])
    vals['X'] = Xv
    eqs_, conts = ps.reduced_system()
    gens = (ps.W, ps.F, ps.B, ps.H, ps.y, ps.z, ps.X)
    order = ['W', 'F', 'B', 'H', 'y', 'z', 'X']
    pt = [vals[nm] for nm in order]
    if perturb:
        pt[5] = pt[5] + 1
    terms = [ps.sp.Poly(e, *gens) for e in eqs_]
    tl = [[[list(m), int(c)] for m, c in zip(Pe.monoms(), Pe.coeffs())] for Pe in terms]

    def F(v):
        one = v[0] * 0 + 1
        return [eqs.evalpoly(tt, v, one) for tt in tl]
    r = F(pt)
    if any(x for x in r):
        pt = [-x for x in pt[:-1]] + [pt[-1]]
        r = F(pt)
    if any(x for x in r):
        return 'REJECTED: equations do not vanish'
    J, _ = jacobian(F, pt, A)
    det = det_berkowitz(J, A.elt(1), A.elt(0))
    unit(det, '7x7 Jacobian')
    W_, F_, B_, H_, y_, z_, X_ = pt
    one = A.elt(1)
    d0 = 6 * X_ * X_ - 15 * X_ + 10
    guards = dict(X=X_, Xm1=X_ - 1, d0=d0, z=z_, onez=1 + z_, y=y_, fourXm5=4 * X_ - 5,
                  knum=4 * X_ * X_ - 9 * X_ + 5, km1=4 * X_**3 - 15 * X_ * X_ + 20 * X_ - 10,
                  Xm2=X_ - 2, q3=3 * X_ * X_ - 7 * X_ + 5)
    for nm, g in guards.items():
        unit(g, nm)
    # centre point in original coordinates: k = K(X), D = X(1+z), T = X, c = y/X
    kk = (4 * X_**3 - 9 * X_ * X_ + 5 * X_) * d0.inv()
    D_ = X_ * (1 + z_)
    c_ = y_ * X_.inv()
    n = eqs.nvals(kk, X_, one)
    unit(n[1], 'n1')
    unit(n[6], 'n6')
    E3 = eqs.evalpoly(eqs.P()['E3'], (kk, X_), one)
    unit(E3, 'E3')
    u = [eqs.evalpoly(eqs.P()['u%d' % i], (kk, X_), one) for i in range(3)]
    unit(u[0] + u[1] * D_ + u[2] * D_ * D_, 'u')
    # separation from the j and q recurrence bases
    jb = 18 * kk**3 - 39 * kk * kk + 25 * kk - 3
    qb = 6 * kk * kk - 15 * kk + 10
    return dict(places=A.n, jacobian_unit=True, E3_u_n6_units=True, j_base_unit=jb.is_unit(),
                q_base_unit=qb.is_unit(), ell_each=3, sum_ell=3 * A.n,
                contents=[str(c) for c in conts])


if __name__ == '__main__':
    print(main(sys.argv[1], '--perturb' in sys.argv))
