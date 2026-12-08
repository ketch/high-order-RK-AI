"""Symbolic check of the formulas of pattern X (NOTES.md, Section 3): on W = <F,u,p> modulo M_3, J and t are triangular in the flag <fF-u>, <F>, <p>, with diagonal entries (0,k2,0) and (y1,y2,y3)."""
from sympy import symbols, Matrix, simplify, eye
w1, w2, f, y1, y3 = symbols('w1 w2 f y1 y3'); e = eye(3); F, u, p = e[:, 0], e[:, 1], e[:, 2]      # u = (t-y3)p
w = Matrix([w1, w2, 0]); r = (1+f)*w+(y3-y1)*F                                                     # JF = w, tF = y1 F+r, tu = y1 u+f r, Jp = F, tp = u+y3 p, Ju = tF-JF-y3 F
J = Matrix.hstack(w, y1*F+r-w-y3*F, F); T = Matrix.hstack(y1*F+r, y1*u+f*r, u+y3*p); B = Matrix.hstack(f*F-u, F, p)
s = lambda M: M.applyfunc(simplify); j, t = s(B.inv()*J*B), s(B.inv()*T*B); k2 = w1+f*w2
assert j.is_upper and t.is_upper and [simplify(j[i, i]-x) for i, x in enumerate((0, k2, 0))] == [0]*3 and [simplify(t[i, i]-x) for i, x in enumerate((y1, y3+(1+f)*k2, y3))] == [0]*3
E = s(T*J-J*T-J*J); assert E*p == Matrix([0, 0, 0]); print('ok; rank of tJ-Jt-J^2 on W:', E.rank())
