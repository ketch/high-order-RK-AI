"""Systems in which one block contains several elements of D_j.
Choose word combinations x_1..x_m of length <= j with prescribed polynomials P_i. Part 1: many stages at which all x_i vanish
(for each new stage these are m linear equations for its row of A). Part 2 (the block): few stages with prescribed values of x_i.
Part 3: random stages, until all words of length <= j+2 are independent, so polynomials are well defined to degree j+2.
Usage: python3 test_big_block.py [case ...]   cases: monomials distinct square overlap"""
import sys, random, numpy as np
from lib import *
p=BIG; inv=lambda x:pow(int(x)%p,-1,p); rnd=lambda:random.randrange(1,p)
def affine(M,b):                      # random solution of M x = b (raises if none)
    m,n=M.shape; R,pv=echelon(np.hstack([M,np.array(b,dtype=np.int64)[:,None]%p]),p); assert not pv or pv[-1]<n,'no solution'
    x=np.array([random.randrange(p) for _ in range(n)],dtype=np.int64)
    for r,c in reversed(list(zip(R,pv))): x[c]=(int(r[n])-sum((r[c+1:n]*x[c+1:n]%p).tolist()))%p
    return x
def build(j,polys,nodes,Ablock,V,seed=1,chain=4,margin=3):
    random.seed(seed); m=len(polys); r=len(nodes)
    words=['']; 
    for L in range(j): words+=[c+w for w in words if len(w)==L for c in 'AC']
    idx={w:i for i,w in enumerate(words)}; top=[w for w in words if len(w)==j]
    def phi(w):                       # coefficient of t^|w|
        v=1
        for d,ch in enumerate(reversed(w)): 
            if ch=='A': v=v*inv(d+1)%p
        return v
    co=np.zeros((m,len(words)),dtype=np.int64)
    for i,P in enumerate(polys):      # x_i = P_i(C) z + (top-degree words with polynomial zero), zero on a chain with nodes 1
        M=np.array([[phi(w) for w in top]]+[[int(w.count('A')==k) for w in top] for k in range(chain)],dtype=np.int64)
        f=affine(M,[0,-sum(P)]+[0]*(chain-1))
        for w,v in zip(top,f): co[i,idx[w]]=v
        for d,v in enumerate(P): co[i,idx['C'*d]]=(co[i,idx['C'*d]]+v)%p
    lead=[(len(w)-len(w.lstrip('C')),w.lstrip('C')) for w in words]
    total=2**(j+3)-1; n1=total-7*m+margin; N=n1+r+7*m+margin
    A=np.zeros((N,N),dtype=np.int64); c=[0]*N; z=np.zeros(N,dtype=np.int64); W=np.zeros((len(words),N),dtype=np.int64)
    for s in range(N):
        block=n1<=s<n1+r
        c[s]=1 if s<chain else nodes[s-n1]%p if block else random.randrange(p); z[s]=1 if s==0 else random.randrange(p)
        pw=[pow(c[s],k,p) for k in range(j+1)]
        if s<n1+r and s>=chain:       # impose the values of x_i at this stage
            # x_i(s) = sum_w' T[i,w'] (a_s . w'z) + q_i z_s
            Mx=np.zeros((m,len(words)),dtype=np.int64); q=[0]*m
            for w,(k,u) in enumerate(lead):
                for i in range(m):
                    if u=='': q[i]=(q[i]+int(co[i,w])*pw[k])%p
                    else: e=idx[u[1:]]; Mx[i,e]=(int(Mx[i,e])+int(co[i,w])*pw[k])%p
            rhs=[((V[i][s-n1] if block else 0)-q[i]*int(z[s]))%p for i in range(m)]
            M=matmul(Mx,W[:,:n1 if block else s],p)
            if block:
                for l in range(n1,s): A[s,l]=Ablock[s-n1][l-n1]%p
                ex=matmul(Mx,matmul(W[:,n1:s],A[s,n1:s][:,None],p),p)[:,0] if s>n1 else np.zeros(m,dtype=np.int64)
                A[s,:n1]=affine(M,[(a-int(b))%p for a,b in zip(rhs,ex)])
            else: A[s,:s]=affine(M,rhs)
        else: A[s,:s]=[random.randrange(p) for _ in range(s)]
        Wa=matmul(W[:,:s],A[s,:s][:,None],p)[:,0] if s else np.zeros(len(words),dtype=np.int64)
        for w,(k,u) in enumerate(lead): W[w,s]=pw[k]*(int(z[s]) if u=='' else int(Wa[idx[u[1:]]]))%p
    return A,np.diag(np.array(c,dtype=np.int64)),z,n1,r
def J(P): return [0]+[a*inv(i+1)%p for i,a in enumerate(P)]
def mono(k): return [0]*k+[1]
def cases(name):
    random.seed(7); u=lambda d:[rnd() for _ in range(d+1)]
    if name=='monomials': return 6,[mono(0),mono(3),mono(6)],[0,0,0],[[0]*3]*3,np.eye(3,dtype=int).tolist()
    if name=='distinct':  g=u(5); a,b=rnd(),rnd(); return 6,[g,[0]+g],[a,b],[[0,0],[0,0]],[[1,1],[a,b]]
    if name=='square':    g=u(5); a=rnd(); return 6,[g,J(g)],[a,a],[[0,0],[1,0]],[[1,0],[0,1]]
    if name=='overlap':   return 5,[mono(2),mono(5)],[0,0],[[0]*2]*2,[[1,0],[0,1]]
for name in sys.argv[1:] or ['overlap','distinct','square','monomials']:
    j,P,nodes,Ab,V=cases(name); A,C,z,n1,r=build(j,P,nodes,Ab,V)
    S=filtration(A,C,z,p,j+2); assert S['kmax']==j+2,S['kmax']
    res=analyze(S,heavy=len(z)<600); summary(name,S,res)
    for st,jj,g,stats in res:
        if jj==j: 
            print(f"   step {st}, j={j}: growth {g}; blocks (|D|,f) with |D|>0:",[t for t in stats if t[0]])
    D=set(S['pE'][j])-set(S['pF'][j]); print("   D_j in the prepared block:",len([x for x in D if n1<=x<n1+r]),"of",r,"stages")
