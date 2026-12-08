"""Numerical [N] test of the structural statements (Sections 2, 3, 5 of the notes) on the decimal tableau; 100 digits, pivot threshold 1e-40. usage: structure.py TABLEAU"""
import sys
from itertools import combinations_with_replacement
from mpmath import mp, mpf, factorial, nstr
mp.dps=100; A={}; b={}
for l in open(sys.argv[1]):
    q=l.split()
    if q and q[0]=='a': A[int(q[1])-1,int(q[2])-1]=mpf(q[3])
    elif q and q[0]=='b': b[int(q[1])-1]=mpf(q[2])
n=len(b); A=[[A.get((i,j),mpf(0)) for j in range(n)] for i in range(n)]; b=[b[i] for i in range(n)]; c=[sum(r) for r in A]; EPS=mpf(10)**-40
sm=[mpf(10)**9]; lg=[mpf(0)]
def norm(v): m=max(map(abs,v)); return [x/m for x in v]
def ech(vs):
    """echelon basis by first nonzero position; records the smallest accepted and the largest rejected entry"""
    vs=[norm(v) for v in vs if max(map(abs,v))>EPS]; out=[]
    for p in range(len(vs[0]) if vs else 0):
        if not vs: break
        k=max(range(len(vs)),key=lambda i:abs(vs[i][p])); x=abs(vs[k][p])
        if x<EPS: lg[0]=max([lg[0]]+[abs(v[p]) for v in vs]); continue
        sm[0]=min(sm[0],x); w=vs.pop(k); out.append((p,w)); vs=[[a-v[p]/w[p]*e for a,e in zip(v,w)] for v in vs]
        new=[]
        for v in vs:
            if max(map(abs,v[p+1:]),default=mpf(0))>EPS: new.append(v)
            else: lg[0]=max([lg[0]]+list(map(abs,v[p+1:])))
        vs=new
    return out
def spaces(A,c,z):
    ap=lambda x:[sum(p*q for p,q in zip(r,x)) for r in A]; cx=lambda x:[p*q for p,q in zip(c,x)]; F=[[]]; pw=[z]
    for k in range(1,8):
        new=[k*p-q for p,q in zip(ap(pw[-1]),cx(pw[-1]))]; F.append([w for _,w in ech(F[-1]+[ap(x) for x in F[-1]]+[cx(x) for x in F[-1]]+[new])]); pw.append(cx(pw[-1]))
    return F,pw
F,pw=spaces(A,c,[mpf(1)]*n); R=[[A[n-1-j][n-1-i] for j in range(n)] for i in range(n)]; Fh,ph=spaces(R,[1-x for x in reversed(c)],b[::-1])
print('d_k',[len(x) for x in F],' dh_k',[len(x) for x in Fh])
pv=lambda V:{p for p,_ in ech(V)}; pF={k:pv(F[k]) for k in (6,7)}; pE={k:pv(F[k]+pw[:k+1]) for k in (6,7)}; bk=lambda S:{n-1-p for p in S}; qF={k:bk(pv(Fh[k])) for k in (6,7)}; qE={k:bk(pv(Fh[k]+ph[:k+1])) for k in (6,7)}
print('piv(E_7), piv(Fh_6) partition:',pE[7]|qF[6]==set(range(n)) and not pE[7]&qF[6],' stage missed by piv(F_7), piv(Eh_6):',[x+1 for x in set(range(n))-pF[7]-qE[6]])
cut=lambda k,l,s: len([p for p in pE[k] if p>=s])-len([p for p in pF[k] if p>=s])+len([p for p in qE[l] if p<s])-len([p for p in qF[l] if p<s])
print('dim U_7(s)+dim W_6(s), s=1..19:',[cut(7,6,s) for s in range(1,n)],'\ndim U_6(s)+dim W_7(s):        ',[cut(6,7,s) for s in range(1,n)])
print('classes of stages 2..19:',''.join('a' if s in pF[6] else 'c' if s in qF[6] else 'o' if s in pF[7]&qF[7] else 'b' if s in pF[7] else 'd' if s in qF[7] else 'x' for s in range(1,n-1)))
S=[i+1 for i in range(n) if max(abs(v[i]) for v in F[6])>EPS]; print('S (stages where F_6 is nonzero):',S,len(S))
ac=[sum(r[j]*c[j] for j in range(n)) for r in A]; print('max |Ac-c^2/2|',nstr(max(abs(x-y*y/2) for x,y in zip(ac,c)),3)); print('smallest accepted pivot',nstr(sm[0],3),'largest rejected',nstr(lg[0],3))
m=[sum(r[j]*c[j]**2 for j in range(n))-c[i]**3/3 for i,r in enumerate(A)]; m2=[x*x for x in m]; print('b m^2 =',nstr(sum(p*q for p,q in zip(b,m2)),5),' dim(F_6 + m^2) =',len(ech(F[6]+[m2])))
# ---------- rooted trees, as sorted tuples of subtrees
T={1:[()]}
def forests(k,mx):
    if k==0: yield (); return
    for o in range(min(k,mx[0]),0,-1):
        for i,t in enumerate(T[o]):
            if (o,i)<=mx:
                for f in forests(k-o,(o,i)): yield (t,)+f
for o in range(2,9): T[o]=list(forests(o-1,(o-1,10**9)))
memo={}
def col(t):        # column of derivative weights and order, gamma
    if t not in memo:
        x=[mpf(1)]*n; o=1; g=1
        for s in t: y,p,h=col(s); y=[sum(a*e for a,e in zip(r,y)) for r in A]; x=[a*e for a,e in zip(x,y)]; o+=p; g*=h
        memo[t]=(x,o,g*o)
    return memo[t]
for o in range(1,9):
    bad=0
    for t in T[o]: x,p,g=col(t); assert p==o; bad+=abs(sum(a*e for a,e in zip(b,x))-mpf(1)/g)>EPS
    print('order %d: %d trees, %d fail'%(o,len(T[o]),bad))
