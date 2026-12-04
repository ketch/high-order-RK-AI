# D(1) sub-case of Sp_n(9,12): c_12=1, 5-stage tail 8..12, v = right words<=3 vanishing on 2..7, h general.
# Krylov e_i = A^i v; b^T w v = L(w.h), |w|<=4 (budget 7); triangular: H_4 != 0; c_11 != 1.
import sympy as sp, itertools, sys
n=int(sys.argv[1]); hcase=sys.argv[2]; out=sys.argv[3]; d1=(len(sys.argv)<=4 or sys.argv[4]!='nod1')
t,z=sp.symbols('t z'); g=sp.symbols('g1:5')
def mom(k): return sp.Rational(sp.factorial(k)*sp.factorial(n),sp.factorial(n+k+1))
def L(f):
    f=sp.expand(f)
    if f==0: return sp.Integer(0)
    p=sp.Poly(f,t); return sum(co*mom(mo[0]) for mo,co in zip(p.monoms(),p.coeffs()))
J=lambda f: sp.integrate(f,(t,0,t))
H={'4':[g[0],g[1],g[2],1],'3':[g[0],g[1],1,0],'2':[g[0],1,0,0],'1':[1,0,0,0]}[hcase]
h=sum(H[i]*t**(i+1) for i in range(4)); pv=[x for x in H if isinstance(x,sp.Symbol)]
T=sp.zeros(5); tv=[]
for i in range(5):
    for j in range(i+1):
        s=sp.Symbol('t%d%d'%(i,j)); T[i,j]=s; tv.append(s)
N=sp.zeros(5)
for k in range(4): N[k+1,k]=1
ell=[]; f=h
for k in range(5): ell.append(L(f)); f=J(f)
ell=sp.Matrix([ell]); e0=sp.zeros(5,1); e0[0]=1
eqs=[T[4,4]-1]
for k in range(5):
  for w in itertools.product('AC',repeat=k):
    if 'C' not in w: continue
    M=sp.eye(5); f=h
    for Z in reversed(w):
        M=(N if Z=='A' else T)*M; f=J(f) if Z=='A' else sp.expand(t*f)
    eqs.append(sp.expand((ell*M*e0)[0]-L(f)))
if d1:  # delta = A^T b - (I-C)b/(n+1) = 0 on the tail: ell N - ell (I-T)/(n+1) = 0
    row=ell*N-ell*(sp.eye(5)-T)/(n+1)
    eqs+= [sp.expand(row[0,j]) for j in range(5)]
eqs.append(sp.expand(z*ell[0,4]*(1-T[3,3])-1))
vars_=tv+pv+[z]
eqs=[e for e in eqs if e!=0]
eqs=[sp.Poly(e*sp.lcm([sp.denom(co) for co in sp.Poly(e,*vars_).coeffs()]),*vars_).as_expr() for e in eqs]
with open(out,'w') as fo:
    fo.write(','.join(str(v) for v in vars_)+'\n1073741827\n')
    s=[str(sp.expand(e)).replace('**','^') for e in eqs]
    for q in s: assert '(' not in q
    fo.write(',\n'.join(s)+'\n')
print(out,len(vars_),'vars',len(eqs),'eqs')
