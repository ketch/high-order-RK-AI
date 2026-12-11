# Span-closure verifier of all rooted-tree order conditions (idea: Zhang RKResearch
# ai-generated/research/rk-filtered-exact-order-verification). Own implementation.
import sys, heapq
from fractions import Fraction
def read_tab(fn):
    A={};B={};s=0
    for line in open(fn):
        t=line.split()
        if not t or t[0].startswith('#'): continue
        if t[0]=='a': i,j=int(t[1]),int(t[2]); A[(i,j)]=Fraction(t[3]); s=max(s,i)
        elif t[0]=='b': i=int(t[1]); B[i]=Fraction(t[2]); s=max(s,i)
    return s,A,B
def verify(s,A,B,p,P=None):
    # P=None: exact over Q; else modulo prime P
    if P is None:
        conv=lambda x:x; inv=lambda x:1/x
    else:
        conv=lambda x:(x.numerator%P)*pow(x.denominator%P,P-2,P)%P
        inv=lambda x:pow(x,P-2,P)
    red=(lambda x:x) if P is None else (lambda x:x%P)
    Am=[[conv(A.get((i+1,j+1),Fraction(0))) for j in range(s)] for i in range(s)]
    b=[conv(B.get(i+1,Fraction(0))) for i in range(s)]
    n=s+p
    invk=[None]+[inv(conv(Fraction(k))) for k in range(1,p+1)]
    def ext(vec):
        v,f=vec[:s],vec[s:]
        Av=[red(sum(Am[i][j]*v[j] for j in range(i))) for i in range(s)]
        g=[0]*p
        for k in range(p-1): g[k+1]=red(f[k]*invk[k+1])
        return Av+g
    def rsum(x,y):
        v=[red(x[i]*y[i]) for i in range(s)]
        f=[0]*p
        for i in range(p):
            if x[s+i]==0: continue
            for j in range(p-i): f[i+j]=red(f[i+j]+x[s+i]*y[s+j])
        return v+f
    def func(vec):
        return red(sum(b[i]*vec[i] for i in range(s)) - sum(vec[s+k]*invk[k+1] for k in range(p)))
    basis={}  # pivot -> reduced row (echelon)
    def add_if_new(vec):
        w=list(vec)
        for piv in sorted(basis):
            if w[piv]!=0:
                r=basis[piv]; c=w[piv]
                w=[red(w[k]-c*r[k]) for k in range(n)]
        nz=[k for k in range(n) if w[k]!=0]
        if not nz: return False
        piv=nz[0]; c=inv(w[piv]); basis[piv]=[red(x*c) for x in w]
        return True
    leaf=[1 if P else Fraction(1)]*s+[1]+[0]*(p-1)
    heap=[(0,0,leaf)]; cnt=1; retained=[]; nev=0; fails=[]
    while heap:
        g,_,vec=heapq.heappop(heap); nev+=1
        if not add_if_new(vec): continue
        if func(vec)!=0: fails.append(g+1)
        nonleaf=[(gg,vv) for (gg,vv) in retained if gg>0]
        retained.append((g,vec))
        if g+1<p: heapq.heappush(heap,(g+1,cnt,ext(vec))); cnt+=1
        if g>0:
            for (gg,vv) in nonleaf+[(g,vec)]:
                if g+gg<p: heapq.heappush(heap,(g+gg,cnt,rsum(vec,vv))); cnt+=1
    return nev,len(retained),(min(fails) if fails else None)
if __name__=='__main__':
    fn=sys.argv[1]; p=int(sys.argv[2]); P=int(sys.argv[3]) if len(sys.argv)>3 else None
    s,A,B=read_tab(fn)
    print(fn.split('/')[-1],'s=',s,'p=',p,'P=',P,'(evaluations, retained, smallest failing order)=',verify(s,A,B,p,P))
