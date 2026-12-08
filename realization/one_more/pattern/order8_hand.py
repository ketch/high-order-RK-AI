"""Order 8 with 11 stages from the splitting criterion; exact fractions for the reduced equations.
Left: evaluations at 0, al, be of order 3 (al = 3a/2, a = node of order 2), u = t(t-al)(t-be) spans U_3.  Right, reflected: uh = (1-t)(t-p)(t-q) spans Uh_3.
One more stage on the left, order 4, functional nu(f) = <f uh>, node y.  Conditions: <uh Ju> = 0 (one equation, linear in q), y = <t u uh>/<u uh>, <u uh> != 0."""
from fractions import Fraction as Fr
import mpmath as mp, hp, build13 as B
mul = lambda a, b: [sum(a[i]*b[k-i] for i in range(len(a)) if 0 <= k-i < len(b)) for k in range(len(a)+len(b)-1)]
I = lambda a: sum(x/(i+1) for i, x in enumerate(a)); J = lambda a: [Fr(0)]+[x/(i+1) for i, x in enumerate(a)]
def data(al, be, p):
    u = mul([Fr(0), Fr(1)], mul([-al, Fr(1)], [-be, Fr(1)])); w = mul([Fr(1), Fr(-1)], [-p, Fr(1)])      # uh = w (t-q)
    q = I(mul(mul(w, [Fr(0), Fr(1)]), J(u)))/I(mul(w, J(u))); uh = mul(w, [-q, Fr(1)]); assert I(mul(uh, J(u))) == 0
    d = I(mul(u, uh)); assert d != 0; return q, I(mul([Fr(0), Fr(1)], mul(u, uh)))/d, uh
if __name__ == '__main__':
    al, be, p = Fr(1, 2), Fr(4, 5), Fr(2, 5); q, y, uh = data(al, be, p); print('al, be, p =', al, be, p, ' q =', q, ' y =', y)
    m = lambda x: mp.mpf(x.numerator)/x.denominator; ev = lambda x, j: [m(x)**i for i in range(1, j+1)]; S = B.Sys(); S.stage(1, mp.mpf('0.3'), [mp.mpf('0.3')], mp.mpf(1))
    S.stage(2, m(2*al/3), ev(2*al/3, 2), mp.mpf(1)); S.stage(3, m(al), ev(al, 3), mp.mpf(1)); S.stage(3, m(be), ev(be, 3), mp.mpf(1))
    S.stage(4, m(y), [m(I(mul([Fr(0)]*j+[Fr(1)], uh))) for j in range(1, 5)], mp.mpf('0.37'))
    R = B.Sys(); a, b = 1-p, 1-q; R.stage(1, m(a), [m(a)], mp.mpf(1)); R.stage(2, m(b), ev(2*a/3, 2), mp.mpf('0.6')); R.stage(3, m(a), ev(a, 3), mp.mpf(1)); R.stage(3, m(b), ev(b, 3), mp.mpf(1))
    hp.join(S, R, 8, 3, 'methods/model8_s11.txt', 'Model for the recipe: order8_hand.py.')
