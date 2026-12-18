from sympy import *
kp,lamp,mu,b0,b1,xi,sg,J,T = symbols('kp lamp mu b0 b1 xi sg J T')
e = (sg+1)*kp - lamp
N = lambda T: (b0-(sg+1)*mu-mu*T)*T + b1*xi
E = lambda T: xi*N(T+1)*(kp*T+e) - (kp*N(T)+mu*T*(kp*T+e))*(T+1)*(kp*T+kp+e)
T0 = J - sg
Ek = [E(T0+k) for k in range(4)]
V = Matrix(4,4, lambda k,i: (T0+k)**i)
W = V.inv()
def combo(l):
    return [simplify(expand(sum(l[i]*W[i,k] for i in range(4)))) for k in range(4)]
L1 = [kp**3, -kp**3-kp**2*e, kp**3+2*kp**2*e+kp*e**2-kp**2*xi, -kp**3-3*kp**2*e-3*kp*e**2-e**3+2*kp**2*xi+2*kp*e*xi-kp*xi**2]
L2 = [kp**3*sg, -kp**3*sg-kp**2*e*sg+kp**2*xi, kp**3*sg+2*kp**2*e*sg+kp*e**2*sg-kp**2*xi*sg-2*kp**2*xi-kp*e*xi+kp*xi**2,
      -kp**3*sg-3*kp**2*e*sg-3*kp*e**2*sg-e**3*sg+2*kp**2*xi*sg+2*kp*e*xi*sg-kp*xi**2*sg+3*kp**2*xi+3*kp*e*xi+e**2*xi-3*kp*xi**2-e*xi**2]
C1 = combo(L1); C2 = combo(L2)
assert expand(sum(C1[k]*Ek[k] for k in range(4)) - kp**2*mu*xi**3) == 0
assert expand(sum(C2[k]*Ek[k] for k in range(4)) - kp**2*b0*xi**3) == 0
# c2 combo with mu=b0=0: target kp^2*xi*b1 = -c2
C3 = combo([0,0,-1,0])
Ek0 = [x.subs({mu:0,b0:0}) for x in Ek]
assert expand(sum(C3[k]*Ek0[k] for k in range(4)) - kp**2*xi*b1) == 0
# Step 3: F(T) quadratic, nodes T0+1..T0+3
F = lambda T: xi*T*(b0-(sg+1)*mu-mu*T) + xi**2*b1 + lamp*mu*T*(T-1)
Fk = [F(T0+k) for k in (1,2,3)]
V2 = Matrix(3,3, lambda k,i: (T0+1+k)**i); W2 = V2.inv()
def combo2(l): return [simplify(expand(sum(l[i]*W2[i,k] for i in range(3)))) for k in range(3)]
D0 = combo2([1,0,0])  # c0 = xi^2 b1
D1 = combo2([0,1,0])  # c1 = xi(b0-(sg+1)mu) - lamp mu
D2 = combo2([0,0,1])  # c2 = mu(lamp - xi)
assert expand(sum(D0[k]*Fk[k] for k in range(3)) - xi**2*b1)==0
assert expand(sum(D1[k]*Fk[k] for k in range(3)) - (xi*(b0-(sg+1)*mu) - lamp*mu))==0
assert expand(sum(D2[k]*Fk[k] for k in range(3)) - mu*(lamp-xi))==0
def lean(x):
    s = str(x)
    s = s.replace('**','^').replace('kp',"κ'").replace('lamp',"lam'").replace('mu','μ').replace('b0','β0').replace('b1','β1').replace('xi','ξ').replace('sg','σ').replace('J','(jl:K)')
    return '(' + s + ')'
def lc(C, names): return ' + '.join(f'{lean(C[k])} * {names[k]}' for k in range(len(C)))
out = {}
out['C1'] = lc(C1, ['E0','E1','E2','E3'])
out['C2'] = lc(C2, ['E0','E1','E2','E3'])
out['C3'] = lc(C3, ['E0','E1','E2','E3'])
out['D0'] = lc(D0, ['F1','F2','F3'])
out['D1'] = lc(D1, ['F1','F2','F3'])
out['D2'] = lc(D2, ['F1','F2','F3'])
import json
json.dump(out, open('dk_certs.json','w'))
for k,v in out.items(): print(k, len(v))
