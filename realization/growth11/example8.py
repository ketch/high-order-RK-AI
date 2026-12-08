"""example8.py (exact over Q): eight functionals with two alpha, so the number m1 of growth10/NOTES.md, Section 9, is not bounded by seven for functionals.
Z = <x1, I_0, ..., I_6>, x1(f) = f'(0), I_i(f) = i-fold integral of f from 0 to 1;  W = {a x1+sum p_i I_i : p_6 = 0, a+sum l_i p_i = 0}, l_i = (-ka)^i/(i+1)!.
Checked on V_k: independence; w(J.) and w(t.) are in Z for w in W; eight entries (a basis of Z*) with e(wC) = c e(w) on W and e(wA) in the span of the later entries on W.
So with respect to the stages A is strictly lower triangular and C is diagonal with the nodes printed. Run: python3 example8.py"""
from sympy import Matrix, Rational as Q, factorial as F, zeros, eye
ka = Q(1); nodes = [Q(0), Q(1), 1 + ka, Q(1), 1 + ka, Q(3), Q(4), Q(5)]             # from the last stage to the first
for k in (8, 9, 13, 20):
    fn = lambda K: Matrix([[Q(int(j == 1)) for j in range(1, K + 1)]] + [[Q(1)/F(j + i) for j in range(1, K + 1)] for i in range(7)])   # on t^j/j!
    Z, Z1 = fn(k), fn(k + 1); assert Z.rank() == 8
    W = Matrix([[-(-ka)**i/F(i + 1)] + [int(m == i) for m in range(7)] for i in range(6)]); w1 = W*Z1
    WA = Matrix(6, k, lambda a, j: w1[a, j + 1]); WC = Matrix(6, k, lambda a, j: (j + 2)*w1[a, j + 1])           # J: t^j/j! -> t^(j+1)/(j+1)!,  t: -> (j+1) t^(j+1)/(j+1)!
    G = Z.T*(Z*Z.T).inv(); A, C = WA*G, WC*G; assert A*Z == WA and C*Z == WC and A.rank() == 6
    E = []
    for c in nodes:
        S = (C - c*W).nullspace(); B = Matrix.hstack(*S); L = Matrix.hstack(*[W*e for e in E]) if E else zeros(6, 1)
        sol = Matrix.hstack(A*B, -L).nullspace(); cand = [B*v[:B.cols, :] for v in sol]
        e = next(e for e in cand if Matrix.hstack(*(E + [e])).rank() == len(E) + 1); E.append(e)
    T = Matrix.hstack(*E); assert T.rank() == 8 and all((W*e) .is_zero_matrix is False for e in E[:5])
    onW = [Matrix.hstack(*[W*e for e in E[:i + 1]]).rank() for i in range(8)]
    print('k = %d: eight independent functionals, all conditions hold; nodes from the last stage to the first %s; rank of the entries on W %s' % (k, [str(c) for c in nodes], onW))
