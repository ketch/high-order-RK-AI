"""Own exact check of the polynomial facts in ../order14_idea/NOTES.md and their analogues for p = 2q.
Polynomials are lists of Fractions (coefficient of t^i); no computer algebra system except for two resultants."""
from fractions import Fraction as Fr
from math import comb
def trim(p):
    p=list(p)
    while p and p[-1]==0: p.pop()
    return p
def add(p,q,a=1,b=1):
    n=max(len(p),len(q)); return trim([a*(p[i] if i<len(p) else 0)+b*(q[i] if i<len(q) else 0) for i in range(n)])
def mul(p,q):
    if not p or not q: return []
    r=[Fr(0)]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q): r[i+j]+=x*y
    return trim(r)
J=lambda p:[Fr(0)]+[Fr(x)/(i+1) for i,x in enumerate(p)]
ev=lambda p,x:sum(c*Fr(x)**i for i,c in enumerate(p))
I=lambda p:sum(Fr(c)/(i+1) for i,c in enumerate(p))
T=[Fr(0),Fr(1)]; T1=[Fr(-1),Fr(1)]
def rank(M):
    M=[list(r) for r in M]; r=0
    for c in range(len(M[0]) if M else 0):
        i=next((i for i in range(r,len(M)) if M[i][c]!=0),None)
        if i is None: continue
        M[r],M[i]=M[i],M[r]
        for k in range(r+1,len(M)):
            if M[k][c]!=0:
                f=M[k][c]/M[r][c]; M[k]=[x-f*y for x,y in zip(M[k],M[r])]
        r+=1
    return r
pad=lambda p,n:list(p)+[Fr(0)]*(n-len(p))
def gcd(p,q):
    p,q=trim(p),trim(q)
    while q:
        while len(p)>=len(q):
            f=p[-1]/q[-1]; s=len(p)-len(q); p=trim([x-(f*q[i-s] if i>=s else 0) for i,x in enumerate(p)][:-1])
        p,q=q,p
    return [x/p[-1] for x in p]
def res(p,q):
    m,n=len(p)-1,len(q)-1
    S=[[Fr(0)]*i+list(p[::-1])+[Fr(0)]*(n-1-i) for i in range(n)]+[[Fr(0)]*i+list(q[::-1])+[Fr(0)]*(m-1-i) for i in range(m)]
    return rank(S)==m+n       # True: resultant not 0
def ortho(q):
    """L of degree q-1 orthogonal for t(1-t), L(1)=1: from the derivative of the shifted Legendre polynomial of degree q"""
    P=[Fr((-1)**(q+k)*comb(q,k)*comb(q+k,k)) for k in range(q+1)]
    D=[i*P[i] for i in range(1,q+1)]; s=ev(D,1); return [x/s for x in D]
for q in (6,7,8,9,10):
    p=2*q; L=ortho(q); K=mul(T,L)
    W=mul(T,[Fr(1),Fr(-1)])
    print('q',q,'L =',[str(x) for x in L[::-1]] if q==7 else '(not printed)')
    print('  L orthogonal:',all(I(mul(mul(W,L),[Fr(0)]*a+[Fr(1)]))==0 for a in range(q-1)),' L(1-t)=(-1)^(q-1) L(t):',
          all(ev(L,1-Fr(a,7))==(-1)**(q-1)*ev(L,Fr(a,7)) for a in range(q+1)))
    print('  <K t^a> a<=q-1 all equal to',I(K),':',all(I(mul(K,[Fr(0)]*a+[Fr(1)]))==I(K) for a in range(q)),' 1/(q(q+1)) =',Fr(1,q*(q+1)))
    lev={q+1:[mul(T1,K),J(K)]}
    for k in range(q+2,q+5): lev[k]=lev[k-1]+[mul(T,x) for x in lev[k-1]]+[J(x) for x in lev[k-1]]
    print('  dim PP_k:',{k:rank([pad(x,k+2) for x in v]) for k,v in lev.items()},' 2k-p:',{k:2*k-p for k in lev})
    print('  in I_k (P(0)=0, <t^a P>=0 for a<=p-1-k):',all(ev(x,0)==0 and all(I(mul(x,[Fr(0)]*a+[Fr(1)]))==0 for a in range(p-k)) for k,v in lev.items() for x in v))
    Pq=add(J(K),mul(T1,K),q+1,-1)
    print('  P_q=(q+1)JK-(t-1)K: degree',len(Pq)-1,' P_q(1) =',ev(Pq,1),' <P_q t^(q-1)> =',I(mul(Pq,[Fr(0)]*(q-1)+[Fr(1)])))
    g=[]
    for x in lev[q+2]: g=gcd(add(x,Pq,1,-ev(x,1)/ev(Pq,1)),g) if trim(add(x,Pq,1,-ev(x,1)/ev(Pq,1))) else g
    print('  gcd of P - P(1)/P_q(1) P_q over PP_(q+2):',[str(x) for x in g])
    L2=[x*2**i for i,x in enumerate(L)]
    print('  Res(L(t),L(2t)) != 0:',res(L,L2),' L(1/2) =',ev(L,Fr(1,2)),' L(2) =',ev(L,2))
