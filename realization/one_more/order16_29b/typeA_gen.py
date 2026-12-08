# typeA_gen.py CHAR OUT : msolve input for "type A, dim Q_2(v0) = 6": Phi = J^3 v0 = t^4+f5 t^5+..+f8 t^8, g = t^2-e1 t+e2,
#  (*)  t g Phi''' - 2 g Phi'' = (L0+L1 t) Phi' + L2 Phi
#  (K)  K = k0 g Phi''' + k1 g Phi'' + (m0+m1 t) Phi' + m2 Phi
# unknowns: e1,e2,L0,L1,L2,f5..f8,k0,k1,m0,m1,m2 (K normalized with K'(0) = 1)
import sys, sympy as sp
ch=sys.argv[1]; out=sys.argv[2]
t=sp.symbols('t'); names='k0 k1 m0 m1 m2 f8 f7 f6 f5 L2 L1 L0 e1 e2'.split(); V=sp.symbols(names); d=dict(zip(names,V))
Phi=t**4+d['f5']*t**5+d['f6']*t**6+d['f7']*t**7+d['f8']*t**8
g=t**2-d['e1']*t+d['e2']
D=lambda f,n: sp.diff(f,t,n)
s=sp.symbols('s0:8'); L=sum(s[i]*t**i for i in range(8))
sol=sp.solve([sp.integrate(sp.expand(L*t*(1-t)*t**j),(t,0,1)) for j in range(7)]+[s[0]-1],s,dict=True)[0]
K=sp.expand(t*L.subs(sol)); print('K =',K)
E1=sp.Poly(sp.expand(t*g*D(Phi,3)-2*g*D(Phi,2)-(d['L0']+d['L1']*t)*D(Phi,1)-d['L2']*Phi),t)
E2=sp.Poly(sp.expand(d['k0']*g*D(Phi,3)+d['k1']*g*D(Phi,2)+(d['m0']+d['m1']*t)*D(Phi,1)+d['m2']*Phi-K),t)
eqs=[c for c in E1.all_coeffs()+E2.all_coeffs() if c!=0]
S=[str(sp.expand(sp.numer(sp.together(e)))).replace('**','^').replace(' ','') for e in eqs]
assert not any('(' in x for x in S)
open(out,'w').write(','.join(names)+'\n'+ch+'\n'+',\n'.join(S)+'\n'); print(len(S),'equations')
