"""Random tableau and row (exact rationals): is V_j (from h1,h2) equal to the full space {L q: deg q<=j+1, exact functional 0}?"""
import random
from check_spaces import *
random.seed(2); s=26
A=[[Q(random.randint(-5,5)) if j<i else Q(0) for j in range(s)] for i in range(s)]
L=[Q(random.randint(1,9)) for _ in range(s)]; c=mv(A,[Q(1)]*s); Y=[1-x for x in c]; LY=had(Y,L)
def run(L,A,tag):
    LY=had(Y,L); h1=comb(1,vm(L,A),-1,LY); h2=comb(2,vm(LY,A),-1,had(Y,LY)); V=[h1]
    gA=lambda g:(lambda P:[sum(P)]+[-x for x in P[1:]])([Q(0)]+[x/(i+1) for i,x in enumerate(g)])
    lev=[(L,[Q(1)])]; allp=list(lev); out=[]
    for j in range(4):
        lev=[q for r,g in lev for q in ((vm(r,A),gA(g)),(had(c,r),[Q(0)]+g))]; allp+=lev
        LC=[L]
        for i in range(j+1): LC.append(had(c,LC[-1]))
        full=[]
        for r,g in allp:
            x=list(r)
            for i,gi in enumerate(g): x=[u-w*gi for u,w in zip(x,LC[i])]
            full.append(x)
        out.append((j,rank(V),rank(full),rank(V+full)))
        V=V+[vm(v,A) for v in V]+[had(Y,v) for v in V]+[h2]
    print(tag,'(j, dim V_j, dim Vfull_j, dim sum):',out)
run(L,A,'generic')
