"""Gb, conditional on the necessary right-end tests. Run with Python 3 and SymPy."""
from rank import check
import sympy as S,itertools,time,math
st=time.perf_counter()
print("SymPy",S.__version__)
k,c=S.symbols('k c')
d=36*k**4-432*k**3+801*k**2-315*k+31
P=-(612*k**4-1338*k**3+722*k**2-78*k)
s=S.cancel(((11682*k**3-135441*k**2+206868*k+24123)*P+(198594*k**3-353550*k**2+123619*k+105261)*d)/83669)
assert S.gcd(d,P)==1
def J(f):return [0]+[a*S.Rational(1,i+2)for i,a in enumerate(f)]
def mul(f,g):return [sum(a*g[j-i]for i,a in enumerate(f) if 0<=j-i<len(g))for j in range(len(f)+len(g)-1)]
q=[-k/2,(1+3*k)/2,-S.Rational(3,2)-k,1]
check(k,q,J,mul,d,P,s)
m=[P,-s,d];g=J(J(q));b=mul(q,m)
K=[1,-27,225,-825,1485,-1287,429]
M=S.Matrix([(v+[0]*7)[:7]for v in [g,[0]+g,J(g),mul(m,J(q)),b]]+[[v*c**i for i,v in enumerate(K)]])
E=[S.Poly(M[:,ix].det(method='domain-ge'),c,k).clear_denoms(convert=True)[1].as_expr() for ix in itertools.combinations(range(7),6)]
E=[f for f in E if f!=0]
assert E
G=S.gcd_list([S.resultant(E[0],f,c)for f in E[1:]])
factors=S.factor_list(G,k)[1]
print('factors',[(S.degree(t,k),r)for t,r in factors])
R,=[t for t,r in factors if S.degree(t,k)==66]
assert all(S.rem(P,t,k)==0 for t,r in factors if t!=R)
p=1000039;a=794614;v=228351
assert S.isprime(p) and S.Poly(R,k).is_irreducible
assert R.subs(k,a)%p==0 and R.diff(k).subs(k,a)%p!=0
L=[S.Poly(f.subs(k,a),c,modulus=p)for f in E]
assert any(l.degree()==S.degree(f,c) for l,f in zip(L,E))
h=L[0]
for f in L[1:]:h=h.gcd(f)
assert h.degree()==1 and h.eval(v)==0
print('simple base, unit leading coefficient, scale',h,'elapsed',time.perf_counter()-st)
assert d.subs(k,a)%p and a*(a-1)*v%p
sv=int(s.subs(k,a))*pow(int(d.subs(k,a)),-1,p)%p
pv=int(P.subs(k,a))*pow(int(d.subs(k,a)),-1,p)%p
assert pv and (sv*sv-4*pv)%p

k,c=a,v
def iv(x):return pow(int(x),-1,p)
d=(36*k**4-432*k**3+801*k**2-315*k+31)%p
P=-(612*k**4-1338*k**3+722*k**2-78*k)*iv(d)%p
s=((11682*k**3-135441*k**2+206868*k+24123)*P+198594*k**3-353550*k**2+123619*k+105261)*iv(83669)%p
assert (s,P)==(sv,pv)
q=[-k*iv(2)%p,(1+3*k)*iv(2)%p,(-3*iv(2)-k)%p,1]
def J(f):return [0]+[a*iv(i+2)%p for i,a in enumerate(f)]
def T(f):return [0]+f
def mul(f,g):return [sum(a*g[j-i] for i,a in enumerate(f) if 0<=j-i<len(g))%p for j in range(len(f)+len(g)-1)]
def sc(f):return [a*pow(c,-i-1,p)%p for i,a in enumerate(f)]
def pad(f,l):return f+[0]*(l-len(f))
K=[1,-27,225,-825,1485,-1287,429]
m=[P,-s,1];g=J(J(q));b=mul(q,m)
U=[sc(g),sc(b)]
def rref(M):
 M=[r[:] for r in M];r=0;js=[]
 for j in range(len(M[0])):
    i=next((i for i in range(r,len(M))if M[i][j]%p),None)
    if i is None:continue
    M[i],M[r]=M[r],M[i];M[r]=[x*iv(M[r][j])%p for x in M[r]]
    for i in range(len(M)):
       if i!=r:M[i]=[(a-M[i][j]*b)%p for a,b in zip(M[i],M[r])]
    js.append(j);r+=1
 return M[:r],js
V,js=rref([pad(sc(f),7)for f in [g,T(g),J(g),mul(m,J(q)),b,T(b),J(b)]]+[K])
assert len(js)==5 and len(rref(U)[1])==2
y=S.Symbol('y')
rows=[[a-y*b for a,b in zip(T(f),pad(f,7))]for f in U]+[J(f)for f in U]+[K]
M=S.Matrix([[f[j]for j in js] for f in rows])
red=lambda h:S.Poly(h,y,modulus=p)
Q=red(M.det(method='domain-ge'))
assert Q.degree()==2 and Q.gcd(Q.diff()).degree()==0
print('B quadratic',Q)
def vproj(coeff):
 return [red(coeff[0]*x+coeff[1]*v).rem(Q).as_expr()for x,v in zip(*U)]
for j in range(5):
 a=[(-1)**i*M.minor_submatrix(i,j).det()for i in range(5)]
 if Q.gcd(red(a[0]*a[3]-a[1]*a[2])).degree()==0:break
else:raise ValueError('dependent')
def jv(f):return [0]+[x*iv(i+2) for i,x in enumerate(f)]
u=vproj(a[:2]);v=vproj(a[2:4])
w=S.Matrix([pad(v,7),jv(u),K,jv(v),T(v)])
G=Q
for ix in itertools.combinations(range(7),5):
 G=G.gcd(red(w[:,ix].det(method='domain-ge')))
 if not G.degree():break
assert not G.degree()
print('B independent cofactor',j,'rank 5 cols',ix,'gcd',G.degree())
assert not G.degree()
fac=math.factorial
R,piv=rref([[sum(x*fac(i)*fac(j)*iv(fac(i+j+1)) for i,x in enumerate(f,1))%p for j in range(1,7)]for f in V])
assert len(piv)==4
A=[]
for j in range(6):
 if j in piv:continue
 v=[0]*6;v[j]=1
 for a,r in zip(piv,R):v[a]=-r[j]%p
 A.append(v)
assert any(v[0] for v in A)
e=[(i+1)*(A[1][0]*A[0][i]-A[0][0]*A[1][i])%p for i in range(1,6)]
assert len(rref(A+[e+[0],T(e)])[1])==4
print('A rank',len(rref(A+[e+[0],T(e)])[1]))
F=red(sum(v*y**i for i,v in enumerate(K)));a=[0]*6;a[5]=K[6]
for i in range(5,0,-1):a[i-1]=a[i]*y+K[i]
for ix in itertools.combinations(range(6),3):
 F=F.gcd(red(S.Matrix(U+[a])[:,ix].det()))
 if F.degree()==0:break
assert F.degree()==0
print('P gcd',F.degree(),'seconds',time.perf_counter()-st)
