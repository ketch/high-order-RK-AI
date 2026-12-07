"""Independent test of PROOF.md, Steps 3-4: the 15 equations v w x = <(sigma^2)' w^ (theta^2)'>, |w| <= 3, for a four-stage block (stages 6..9), from the definitions.
Writes a Singular input.  Usage: python3 block.py CHAR 0 > file.sing     or: python3 -B block.py control
Chain case a_76 a_87 a_98 x_6 != 0 (forced if E != 0), scaled to 1.  Unknown: c, d=c', nodes, the rest of A, x, v.  The control allows entries C_76 = k and C_98 = l
and evaluates the same equations at the two relaxed solutions: residuals near 0 with k, l as given there, not near 0 with k = l = 0."""
import sys, itertools
from sympy import *
control = sys.argv[1] == 'control'; ch, rel = (0, 1) if control else (int(sys.argv[1]), int(sys.argv[2]))
t, c, d = symbols('t c d'); n6, n7, n8, n9, x7, x8, x9, v6, v7, v8, v9, p, q, r, k, l, z = symbols('n6:10 x7:10 v6:10 p q r k l z')
A = Matrix([[0, 0, 0, 0], [1, 0, 0, 0], [p, 1, 0, 0], [q, r, 1, 0]]); C = diag(n6, n7, n8, n9)
if rel: C[1, 0], C[3, 2] = k, l
x = Matrix([1, x7, x8, x9]); v = Matrix([[v6, v7, v8, v9]])
om = expand(diff(((1-t)*(t-d))**2, t)); g = expand(diff((t*(t-c))**2, t)); eqs = []
for m in range(4):
    for w in itertools.product('AC', repeat=m):
        y, f = x, g
        for a in reversed(w): y, f = (A*y, integrate(f, t)) if a == 'A' else (C*y, expand(t*f))
        e = expand(12600*(v*y)[0] - 12600*integrate(expand(om*f), (t, 0, 1))); eqs.append(e)
if control:
    import mpmath as mp, test_data
    for c0, d0, X, V, A0, C0 in test_data.relaxed():
        mp.mp.dps = 60; sub = lambda Q: mp.matrix(4, 4) + mp.matrix([[Q[5+i][5+j] for j in range(4)] for i in range(4)])
        Am, Cm = sub(A0), sub(C0)                               # unipotent change of basis G that removes the entries of C between stages {6,7} and {8,9}
        L4, rh = mp.matrix(4, 4), mp.matrix(4, 1)               # Cm[2:,:2] + Cb Y = Y Ca
        for i in range(2):
            for j in range(2):
                rh[2*i+j] = -Cm[2+i, j]
                for u in range(2): L4[2*i+j, 2*u+j] += Cm[2+i, 2+u]; L4[2*i+j, 2*i+u] -= Cm[u, j]
        Y = mp.lu_solve(L4, rh); Gm = mp.eye(4)
        for i in range(2):
            for j in range(2): Gm[2+i, j] = Y[2*i+j]
        Gi = Gm**-1; A0, C0 = Gi*Am*Gm, Gi*Cm*Gm; X, V = Gi*mp.matrix(X[5:9]), mp.matrix([V[5:9]])*Gm
        h = [X[0]]                                              # diagonal scaling with x_6 = a_76 = a_87 = a_98 = 1
        for i in (1, 2, 3): h.append(A0[i, i-1]*h[-1])
        X, V = [X[i]/h[i] for i in range(4)], [V[i]*h[i] for i in range(4)]
        M = lambda Q, i, j: Q[i, j]*h[j]/h[i]
        vals = dict(zip((c, d, n6, n7, n8, n9, x7, x8, x9, v6, v7, v8, v9, p, q, r, k, l), [c0, d0] + [M(C0, i, i) for i in range(4)] + X[1:] + V
                        + [M(A0, 2, 0), M(A0, 3, 0), M(A0, 3, 1), M(C0, 1, 0), M(C0, 3, 2)]))
        syms = list(vals); res = lambda vv: max(abs(lambdify(syms, e, 'mpmath')(*vv)) for e in eqs)
        rest = max(abs(M(C0, i, j)) for i in range(4) for j in range(i) if (i, j) not in ((1, 0), (3, 2)))
        full, diag0 = res(list(vals.values())), res(list(vals.values())[:-2] + [0, 0])
        print('control: 15 equations at the relaxed block: largest residual', mp.nstr(full, 3), '; other entries of C <=', mp.nstr(rest, 3), '; with k = l = 0:', mp.nstr(diag0, 3))
        assert len(eqs) == 15 and full < 1e-35 and diag0 > 1e-3
    sys.exit()
eqs.append(1 - z*v9*c*(1-d))
vs = [z, v6, v7, v8, v9, x7, x8, x9, p, q, r] + ([k, l] if rel else []) + [n6, n7, n8, n9, c, d]
print(f'ring R={ch},({",".join(map(str, vs))}),dp;\noption(redSB);\nideal i=' + ',\n'.join(str(e).replace('**', '^') for e in eqs)
      + f';\nideal g=slimgb(i);\nif(reduce(poly(1),g)==0){{"char {ch} relaxed {rel}: UNIT";}}else{{"char {ch} relaxed {rel}: NONUNIT, dim",dim(std(g)),"size",size(g);}}\nquit;')
