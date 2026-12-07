"""Final step of (I)x(I') over Z: coprimality of univariate eliminants (python-flint). Needs elim_own.pkl from case_II_res.py."""
import pickle, time
from flint import fmpz_mpoly_ctx, Ordering, fmpz_poly, fmpq_poly
ctx=fmpz_mpoly_ctx.get(('a','c','d'),Ordering.lex); A,C,D=ctx.gens()
fS,fU=pickle.load(open('elim_own.pkl','rb'))
big=lambda L:[ctx.from_dict({tuple(int(i) for i in k):int(v) for k,v in f.items()}) for f,m in L]
pick=lambda L,dg:[f for f in big(L) if tuple(f.degrees())==dg]
(S,),(U,)=pick(fS,(0,12,9)),pick(fU,(0,36,27))
Q=lambda x:42*x**4-84*x**3+56*x**2-14*x+1
rest=[f for f in big(fS)+big(fU) if f not in (S,U)]; assert all(f in (Q(C),D) for f in rest),rest
swap=lambda f: ctx.from_dict({(k[0],k[2],k[1]):v for k,v in f.to_dict().items()})
St,Ut=swap(S),swap(U)                          # S(d,c), U(d,c)
def uni(f,i):
    d=f.to_dict(); assert all(k[j]==0 for k in d for j in range(3) if j!=i); n=max(k[i] for k in d); L=[0]*(n+1)
    for k,v in d.items(): L[k[i]]=v
    return fmpz_poly(L)
def rep(nm,p): print(nm,'degree',p.degree(),'factor degrees',sorted((g.degree(),m) for g,m in p.factor()[1]),flush=True)
t0=time.time()
R1=uni(S.resultant(St,'d'),1); assert R1!=0; rep('R1=Res_d(S(c,d),S(d,c))',R1); print(time.time()-t0,flush=True)
R2=uni(S.resultant(U,'d'),1); assert R2!=0; rep('R2=Res_d(S(c,d),U(c,d))',R2); print(time.time()-t0,flush=True)
g=R1.gcd(R2); print('gcd(R1,R2) =',g); 
T1=uni(St.resultant(Q(C),'c'),2); T2=uni(Ut.resultant(Q(C),'c'),2); assert T1!=0 and T2!=0; rep('T1',T1); rep('T2',T2); h=T1.gcd(T2); print('gcd(T1,T2) =',h)
# Q(c)=0: F(a,c) is (unit mod Q) times (Q(a)-Q(c))/(a-c)
from case_II_own import F as Fs, a, c
from sympy import Poly, rem, quo, cancel, expand, resultant
q=lambda x:42*x**4-84*x**3+56*x**2-14*x+1
B=Poly(cancel((q(a)-q(c))/(a-c)),a); Fp=Poly(Fs,a); la=Fp.LC()
dif=expand(42*Fs-la*B.as_expr()); print('42F - lc_a(F)*(Q(a)-Q(c))/(a-c) mod Q(c) =',rem(Poly(dif,c,a,domain='QQ').as_expr(),q(c),c)); print('Res(lc_a F,Q) =',resultant(la,q(c),c))
assert g.degree()==0 and h.degree()==0; print('generic and mixed parts: EMPTY over Q-bar')
