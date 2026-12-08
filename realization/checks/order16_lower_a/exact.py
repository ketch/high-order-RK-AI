# exact.py: own recomputation of the exact facts used in the proof (rational arithmetic; no code of the author)
import sympy as sp
t,k=sp.symbols('t k')
# (1) K = tL: solve <t(1-t) L t^j> = 0, j = 0..6, L(0) = 1
def solve(M):                      # kernel of a matrix over Q with one-dimensional kernel
    K=sp.Matrix(M).nullspace(); assert len(K)==1; return list(K[0])
mom=lambda m: sp.Rational(1,(m+2)*(m+3))     # int t^(m+1)(1-t)
L=solve([[mom(i+j) for i in range(8)] for j in range(7)]); L=[x/L[0] for x in L]; K=[sp.Integer(0)]+L
print('(1) K coefficients',K); assert K[1:]==[1,-35,385,-1925,5005,-7007,5005,-1430]
pK=sum(c*t**i for i,c in enumerate(K)); JK=sp.integrate(pK,(t,0,t)); print('(2) gcd(K,JK) =',sp.gcd(pK,JK),'; <K> =',sp.integrate(pK,(t,0,1)))
R=sp.resultant(sp.cancel(pK/t),sp.cancel(JK/t**2),t); print('    resultant of K/t and JK/t^2 =',R); assert R!=0
Le=sp.legendre(8,2*t-1); print('    Legendre polynomial of degree 8 at 1:',Le.subs(t,1))
# (3) Q_2(q)
jj=lambda f: sp.expand(sp.integrate(sp.expand(f),(t,0,t)))
def mat(q,d=6):
    P=[q,t*q,t*t*q,jj(q),t*jj(q),jj(jj(q))]; return sp.Matrix([[sp.expand(f).coeff(t,j) for j in range(1,d+1)] for f in P])
M=mat(t**2*(t-1)**2); print('(3) opening I: rank',M.rank(),'kernel',[list(v) for v in M.nullspace()])
M=mat(t*(t-1)*(t-sp.Rational(1,2))*(t-k)); D=sp.factor(M.det()); print('(4) opening II: det =',D)
F=18*k**3-39*k**2+25*k-3; assert sp.rem(sp.Poly(sp.expand(M.det()),k),sp.Poly(F*k**2,k)).is_zero; assert sp.Poly(F,k).is_irreducible
# work in the number field Q[k]/(F) with sympy's algebraic field
r=sp.CRootOf(F,0); KK=sp.QQ.algebraic_field(r); g=KK.from_sympy(r)
def emb(e):
    P=sp.Poly(e,k); s=KK.zero
    for c in P.all_coeffs(): s=s*g+KK.from_sympy(sp.nsimplify(c))
    return s
N=[[emb(x) for x in M.row(i)] for i in range(6)]
def rref(N):
    N=[r[:] for r in N]; piv=[]; i=0
    for c in range(len(N[0])):
        p=next((r for r in range(i,len(N)) if N[r][c]!=KK.zero),None)
        if p is None: continue
        N[i],N[p]=N[p],N[i]; iv=KK.one/N[i][c]; N[i]=[x*iv for x in N[i]]
        for r in range(len(N)):
            if r!=i and N[r][c]!=KK.zero: f=N[r][c]; N[r]=[x-f*y for x,y in zip(N[r],N[i])]
        piv.append(c); i+=1
    return N,piv
Rr,piv=rref(N); free=[c for c in range(6) if c not in piv]; print('    rank over Q(k):',len(piv),'free column',free); assert free==[5]
rho=[-Rr[piv.index(c)][5] for c in range(5)]+[KK.one]; a=[rho[j]/KK.from_sympy(sp.factorial(j+1)) for j in range(6)]
assert all(x!=KK.zero for x in a)
# (j+1-th)a_j = xi a_(j-1), j = 2..6: unknown (th, xi), coefficients (a_j, a_(j-1)), right side (j+1)a_j
S=[[a[j-1],a[j-2],a[j-1]*KK.from_sympy(sp.Integer(j+1))] for j in range(2,7)]; Sr,pv=rref(S); print('(5) system for (th,xi): pivots',pv,'(solvable and unique iff [0, 1])'); assert pv==[0,1]
th,xi=Sr[0][2],Sr[1][2]; print('    xi != 0:',xi!=KK.zero,'; th != -1:',th+KK.one!=KK.zero); print('    th =',KK.to_sympy(th).evalf(12),' xi =',KK.to_sympy(xi).evalf(12))
# (6) polynomial identities used in the text
f=sp.Function; cs=sp.symbols('c1:6'); v=sum(c*t**(i+1) for i,c in enumerate(cs)); w,y,c=sp.symbols('w y c'); G=(t-w)*(t-y); o=jj(v); u=jj(o)
assert sp.expand(jj(G*v)-(G*o-(2*t-w-y)*u+2*jj(u)))==0; assert sp.expand((t-c)*jj(v)-jj(jj(v))-jj((t-c)*v))==0; assert sp.expand(jj(jj(v))-t*jj(v)+jj(t*v))==0
a0,a1,a2,b0,b1,gg=sp.symbols('a0 a1 a2 b0 b1 g'); A_=lambda h:a2*t**2*h+a1*t*h+a0*h
lhs=jj(A_(v)+(b1*t+b0)*o+gg*u); rhs=A_(o)+((b1*t+b0)-(2*a2*t+a1))*u+(2*a2-b1+gg)*jj(u); assert sp.expand(lhs-rhs)==0
print('(6) identities for J(Gv0), (t-c)J-J^2-J(t-c), Z, and A times the relation in Lemma 3: ok')
