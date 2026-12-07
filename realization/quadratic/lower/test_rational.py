"""Second implementation, over Q, of the two lemmas of NOTES.md by solving linear systems (no explicit representing rows).
Lemma 1: a stage with node c (not used before) and functional nu of order j can be added if nu J and nu (t-c) vanish on U(j-1).
Then the result is tested from the definitions (words, exact rationals)."""
from fractions import Fraction as Fr
import itertools,sys
def rref(M):
    M=[r[:] for r in M]; piv=[]; r=0
    for j in range(len(M[0]) if M else 0):
        q=next((i for i in range(r,len(M)) if M[i][j]!=0),None)
        if q is None: continue
        M[r],M[q]=M[q],M[r]; x=M[r][j]; M[r]=[y/x for y in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][j]!=0: f=M[i][j]; M[i]=[a-f*b for a,b in zip(M[i],M[r])]
        piv.append(j); r+=1
    return M[:r],piv
def J(q): return [Fr(0)]+[x/(i+1) for i,x in enumerate(q[:-1])]
def T(q): return [Fr(0)]+q[:-1]
def stacked(A,c,k,W):               # list over degrees of bases of the stacked columns (column | polynomial)
    n=len(A); B=[[Fr(1)]*n+[Fr(1)]+[Fr(0)]*(W-1)]; res=[B]
    for _ in range(k):
        V=B[:]
        for v in B:
            x,q=v[:n],v[n:]
            V.append([sum(A[i][l]*x[l] for l in range(i)) for i in range(n)]+J(q)); V.append([c[i]*x[i] for i in range(n)]+T(q))
        B,_=rref(V); res.append(B)
    return res
def solve_row(B,n,vals):            # row g with g.x = vals for the stacked basis B; asserts solvability
    M=[v[:n]+[y] for v,y in zip(B,vals)]; R,piv=rref(M); assert n not in piv,"functional is not represented"
    g=[Fr(0)]*n
    for r,p in zip(R,piv): g[p]=r[n]
    return g
def word_op(l,p,q):                 # J^l p(t) q
    s=[Fr(0)]*len(q); u=q[:]
    for a in p:
        s=[x+a*y for x,y in zip(s,u)]; u=T(u)
    for _ in range(l): s=J(s)
    return s
def run(M):
    A=[[Fr(0)]]; c=[Fr(0)]; e=0; nxt=1
    for m in range(1,M+1):
        h=2*m-1; W=e+h+2; nu=[Fr(2)**(d*d%7)+Fr(d*d*d+1,3) for d in range(W)]
        ap=lambda q:sum(a*b for a,b in zip(nu,q))
        for l in reversed(range(h)):
            nl=h-l; nodes=[Fr(nxt+i,40) for i in range(nl)]; nxt+=nl
            for i in range(1,nl+1):
                p=[Fr(1)]
                for y in nodes[i:]: p=[ (p[b-1] if b else 0)-(y*p[b] if b<len(p) else 0) for b in range(len(p)+1)]
                x=nodes[i-1]; n=len(A); B=stacked(A,c,e+i-1,W)[-1]; f=lambda q:ap(word_op(l,p,q))
                g=solve_row(B,n,[f(J(v[n:])) for v in B])
                mp=solve_row(B,n,[-(f(T(v[n:]))-x*f(v[n:])) for v in B])
                mm=[a/(b-x) for a,b in zip(mp,c)]
                z=f([Fr(1)]+[Fr(0)]*(W-1))+sum(mm); assert z!=0
                row=[(g[u]+sum(mm[v]*A[v][u] for v in range(n)))/z for u in range(n)]
                A=[r+[Fr(0)] for r in A]+[row+[Fr(0)]]; c.append(x); assert sum(row)==x
        e+=m
    return A,c,e
M=int(sys.argv[1]) if len(sys.argv)>1 else 2
A,c,k=run(M); n=len(A)
for j,B in enumerate(stacked(A,c,k+1,k+2)):
    R,piv=rref(B); print("degree",j,"dim of stacked columns",len(B),"admissible",all(p<n for p in piv))
    if j<=k: assert all(p<n for p in piv)
# order k+1, all words
B=stacked(A,c,k,k+1)[-1]; b=solve_row(B,n,[sum(x/(i+1) for i,x in enumerate(v[n:])) for v in B]); cnt=0
for L in range(k+1):
    for w in itertools.product('AC',repeat=L):
        x=[Fr(1)]*n; v=Fr(1)
        for d,ch in enumerate(reversed(w)):
            if ch=='A': x=[sum(A[i][l]*x[l] for l in range(i)) for i in range(n)]; v/=d+1
            else: x=[p*q for p,q in zip(c,x)]
        assert sum(p*q for p,q in zip(b,x))==v/(L+1); cnt+=1
print("M",M,"stages",n,"nodes distinct",len(set(c))==n,"order",k+1,"all",cnt,"words over Q")
