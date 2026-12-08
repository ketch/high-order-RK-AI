# w = I: V orthogonal to pi*P_(I-1) + pi'*(s-x_I)*P_(I-1) on [0,1/d]; rank of this space inside P_(g+I-1), exact arithmetic
from sympy import *
import random
s=symbols('s'); random.seed(1)
def rk(K,I,coll=False):
    g=K+2-I; R=lambda: Rational(random.randint(1,60),61); marks=[Rational(0)]
    while len(marks)<g:
        r=R()
        if r not in marks: marks.append(r)
    d=Rational(7,9); pi=prod([1-d*s-m for m in marks]); x=(1-marks[2])/d if coll else Rational(5,13)
    L=[expand(pi*s**i) for i in range(I)]+[expand(diff(pi,s)*(s-x)*s**i) for i in range(I)]
    return g, Matrix([[p.coeff(s,k) for k in range(g+I)] for p in L]).rank(), g+I
for K,I in ((8,5),(10,6),(9,6),(13,8)): print(K,I,rk(K,I),rk(K,I,True))
