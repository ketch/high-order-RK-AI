"""Sharpness example for Lemma 4; the O(p log p) relaxed scheme is not a system with one diagonal C.  Usage: python3 test_misc.py"""
import random, itertools, numpy as np
from fractions import Fraction as Q
from lib import *
p=BIG; random.seed(3); inv=lambda x:pow(int(x)%p,-1,p)
# Lemma 4: m = q r, corank r, rank(CA-AC-A^2) = q-1; and random tests of the lemma
def stats(A,c):
    n=len(c); A=A%p; L=(((np.array(c)[:,None]-np.array(c)[None,:])%p)*A-matmul(A,A,p))%p
    return n,n-rank(A,p),rank(L,p)
for q,r in ((2,3),(4,3),(5,4),(8,2)):
    n=q*r; c=random.sample(range(1,p),n); u=[random.randrange(1,p) for _ in range(n)]; A=np.zeros((n,n),dtype=np.int64)
    for gap in range(1,q):
        A2=matmul(A,A,p)
        for i in range(n):
            for l in range(n):
                if i//r-l//r==gap: A[i,l]=(u[i]*u[l] if gap==1 else int(A2[i,l]))*inv(c[i]-c[l])%p
    s=stats(A,c); assert s==(n,r,q-1),s; print(f'Lemma 4 example q={q} r={r}: (m, corank, rank L) =',s,' bound',2*q*r)
for _ in range(3000):
    n=random.randrange(1,13); nod=[random.randrange(p) for _ in range(random.randrange(1,4))]; c=[random.choice(nod) for _ in range(n)]
    A=np.zeros((n,n),dtype=np.int64)
    for i in range(n):
        for l in range(i):
            if random.random()<.4: A[i,l]=random.randrange(p)
    m,r,rho=stats(A,c); assert m<=2*(rho+1)*r
print('Lemma 4: 3000 random matrices, no violation')
# relaxed model, five products at order five (numbers from CONNECTIONS.md 1c); functionals on 1, t, t^2
c=[Q(0),Q(1,2),Q(1,3),Q(2,3),Q(1)]; b=[Q(37,240),Q(7,15),Q(9,80),Q(9,80),Q(37,240)]
A=[[],[Q(1,2)],[Q(1,9),Q(2,9)],[Q(-16,9),Q(4,9),Q(2)],[Q(26,37),Q(38,37),Q(-36,37),Q(9,37)]]
T=[[Q(1)]*5,c,[Q(x,823) for x in(-79,237,139,401,747)]]
ok=0
for r in range(1,6):
    for ks in itertools.product(range(3),repeat=r):
        if sum(ks)+r>5: continue
        x=[Q(1)]*5; e=0; v=Q(1)
        for i,k in enumerate(reversed(ks)):
            if i: x=[sum((a*y for a,y in zip(A[s],x)),Q(0)) for s in range(5)]
            x=[a*y for a,y in zip(T[k],x)]; e+=k+1; v/=e
        assert sum(a*y for a,y in zip(b,x))==v,ks; ok+=1
print('relaxed five-product scheme:',ok,'conditions with letters M_0,M_1,M_2 of weight <=5 hold; b C_1^2 1 =',sum(x*y*y for x,y in zip(b,c)),
      ' b A C_1^2 1 =',sum(b[i]*sum((a*c[l]**2 for l,a in enumerate(A[i])),Q(0)) for i in range(5)),'(exact 1/12)')
bad=[]
for r in range(0,5):
    for w in itertools.product('AC',repeat=r):
        x=[Q(1)]*5; v=Q(1)
        for i,ch in enumerate(reversed(w)):
            if ch=='A': x=[sum((a*y for a,y in zip(A[s],x)),Q(0)) for s in range(5)]; v/=i+1
            else: x=[a*y for a,y in zip(c,x)]
        if sum(a*y for a,y in zip(b,x))!=v/(r+1): bad.append(''.join(w))
assert bad and all('CC' in w for w in bad)
print('   words in A, C_1 of length <=4 whose order condition fails:',bad)
# relaxed divide and conquer: m y_m = sum_{k+n=m-1} M_k y_n
def dc(P):
    inp=[];fun=[]; Y=[{} for _ in range(P+1)]; Y[0]={-1:1}           # y_m as combination of stage outputs; -1 is y_0
    def rec(lo,hi):
        if hi-lo==1:
            if lo: Y[lo]={k:v*inv(lo)%p for k,v in Y[lo].items()}
            return
        mid=(lo+hi)//2; rec(lo,mid); N=hi-lo-1; xs=random.sample(range(1,p),N)
        V,_=echelon(np.hstack([np.array([[pow(x,k,p) for k in range(N)] for x in xs],dtype=np.int64),np.eye(N,dtype=np.int64)]),p)
        for i in range(N-1,-1,-1):
            for r in range(i): V[r]=(V[r]-V[r,i]*V[i]%p)%p
        Vi=V[:,N:]                                                    # coefficients k of the interpolant of the unit values
        for i,x in enumerate(xs):
            comb={}
            for n in range(lo,mid):
                for k,v in Y[n].items(): comb[k]=(comb.get(k,0)+v*pow(x,mid-1-n,p))%p
            s=len(inp); inp.append(comb); fun.append([int(Vi[k,i]) if k<N else 0 for k in range(P)])
            for m in range(mid,hi): Y[m][s]=(Y[m].get(s,0)+pow(x,m-mid,p))%p
        rec(mid,hi)
    rec(0,P+1); n=len(inp); A=np.zeros((n,n),dtype=np.int64); z=np.zeros(n,dtype=np.int64); b=np.zeros(n,dtype=np.int64)
    for s,cb in enumerate(inp):
        for k,v in cb.items():
            if k<0: z[s]=v
            else: A[s,k]=v*fun[k][0]%p                                # scale so that M_0 acts as the identity
    for m in range(1,P+1):
        for k,v in Y[m].items(): b[k]=(b[k]+v*fun[k][0])%p
    L=[np.array([f[k]*inv(f[0])%p for f in fun],dtype=np.int64) for k in range(P)]
    return A,L,z,b
def dot(a,b): return sum(int(x)*int(y) for x,y in zip(a,b))%p
for P in (6,8,16):
    A,L,z,b=dc(P); n=len(z); cnt=0
    ws=[w for r in range(1,P+1) for w in itertools.product(range(P),repeat=r) if sum(w)+r<=P] if P<=8 else [tuple(random.choice((0,0,1,2,3)) for _ in range(random.randrange(1,9))) for _ in range(3000)]
    for w in ws:
        if sum(w)+len(w)>P: continue
        x=z; e=0; v=1
        for i,k in enumerate(reversed(w)):
            if i: x=matmul(A,x[:,None],p)[:,0]
            x=L[k]*x%p; e+=k+1; v=v*inv(e)%p
        assert dot(b,x)==v,w; cnt+=1
    S=filtration(A,np.diag(L[1]),z,p,6)
    print(f'divide and conquer, order {P}: {n} products, {cnt} conditions hold; b C_1^2 z = 1/3:',dot(b,L[1]*L[1]%p*z%p)==inv(3),
          '; C_2 = C_1^2:',bool((L[2]==L[1]*L[1]%p).all()),'; A z = C_1 z:',bool((matmul(A,z[:,None],p)[:,0]==L[1]*z%p).all()),'; (A,C_1,z): polynomials well defined to degree',S['kmax'],', dim F =',[len(x) for x in S['pF']])
