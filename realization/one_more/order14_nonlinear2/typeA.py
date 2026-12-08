"""Right ends of type A over I alpha: v0 = t + a P0 + b P1 (F2: a = e, b = e g; F4: one parameter e).  Conditions: X (F2), and K(ct) in Q_2(v0).  Unit: node of stage 4' = 1."""
import sympy as sp, pickle
t,a,b,e,c=sp.symbols('t a b e c'); Q=sp.Rational
J=lambda f: sp.integrate(sp.expand(f),(t,0,t)); h=J(t**2*(t-1)**2); hc=lambda j: sp.expand(h).coeff(t,j)
K=429*t**7-1287*t**6+1485*t**5-825*t**4+225*t**3-27*t**2+t
F4=t+sum(e*hc(j)/(j-1)*t**j for j in range(2,6))
F2=t+sum((a*hc(j)-b*hc(j+1))*Q(j+1,j-1)*t**j for j in range(2,6))
def det(v,w):
    j=J(v); L=[v,t*v,t**2*v,j,t*j,J(j),w]; M=sp.Matrix([[sp.expand(f).coeff(t,i) for i in range(1,8)] for f in L]); return sp.factor(M.det(method='berkowitz'))
if __name__=='__main__':
    print('v0 F4:',sp.expand(F4)); print('v0 F2:',sp.expand(F2))
    k4=det(F4,K.subs(t,c*t)); print('F4: K',k4)
    X=det(F2,J(J(h))); print('F2: X',X)
    k2=det(F2,K.subs(t,c*t)); print('F2: K',k2)
    pickle.dump((F4,F2,k4,X,k2),open('tmp/typeA.pkl','wb'))
