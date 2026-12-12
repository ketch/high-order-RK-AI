"""Construct an explicit classical order-27 tableau from two certified seeds."""
from fractions import Fraction as F
from pathlib import Path
from math import prod
import sys

here=Path(__file__).resolve().parent
root=here.parents[1]
sys.path.insert(0,str(root/'realization/checks/order14_nonlinear'))
import ball
sys.path.insert(0,str(root/'realization/moderate/explicit2'))
import parts
from mpmath import mp
mp.dps=150

def nonzero(v): return not v.has0()
def nz(v): return v.m!=0 or v.r!=0
def power(x,j): return prod([x]*j, start=ball.Q(1))
def dot(x,y): return sum((a*b for a,b in zip(x,y) if a and b),0)
def lin(w,rows): return [dot(w,col) for col in zip(*rows)]
def tx(v,x): return [a-x*b for a,b in zip([0]+v,v+[0])]
def J(v): return [F(0)]+[a/F(i+1) for i,a in enumerate(v)]
def fJ(v): return [a/F(i) for i,a in enumerate(v) if i]
def ft(v,x): return [b-a*x for a,b in zip(v,v[1:])]
def ev(x,n): return [F(x)**j for j in range(n+1)]
def integ(x,n): return fJ(ev(x,n+1))
def rref(M,n):
    M=[list(map(F,row)) for row in M]
    piv=[]
    for j in range(n):
        i=len(piv)
        k=next((k for k in range(i,len(M)) if M[k][j]),None)
        if k is None: continue
        M[i],M[k]=M[k],M[i]
        u=M[i]=[a/M[i][j] for a in M[i]]
        for k,v in enumerate(M):
            if k!=i and v[j]: M[k]=[a-v[j]*b for a,b in zip(v,u)]
        piv.append(j)
    return M,piv

def kernel(M,n):
    R,p=rref(M,n)
    out=[]
    for j in range(n):
        if j in p: continue
        v=[F(0)]*n
        v[j]=F(1)
        for i,k in enumerate(p): v[k]=-R[i][j]
        out.append(v)
    return out

def choose(M,n):
    N=kernel(M,n)
    assert N
    return lin([F(11)**i for i in range(len(N))],N)

def source(q):
    cfg={14:(25,'../../search/solutions/s25_p14_realization_small.txt',109),15:(28,'../../search/solutions/s28_p15_realization_first.txt',129),12:(19,'../../search/solutions/s19_p12_realization_small.txt',109)}
    s,name,exp=cfg[q]
    A=[[ball.Q(0) for _ in range(s)] for _ in range(s)]
    b=[ball.Q(0) for _ in range(s)]
    for line in (root/'realization/checks'/name).read_text().splitlines():
        w=line.split()
        if not w or w[0].startswith('#'): continue
        x=ball.Q(w[-1]);x.r+=ball.Q(F(1,10**exp)).mag()
        if w[0]=='a':
            i,j=map(int,w[1:3])
            assert j<i
            A[i-1][j-1]=x
        else: b[int(w[1])-1]=x
    c=list(map(sum,A))
    if q==15:
        for j in [1,2,3,4,5,6,7,10]:
            assert b[j].has0()
            b[j]=ball.Q(0) # structural zero in the seed certificate
    return A,b,c

class System:
    def __init__(self,q,reverse):
        A,b,c=source(q)
        size=len(b)
        one=ball.Q(1)
        z=[one]*size
        if reverse:
            A=[[A[size-1-j][size-1-i] for j in range(size)] for i in range(size)]
            c=[one-v for v in reversed(c)]
            z,b=b[::-1],z
        assert c[0].has0() and nonzero(z[0])
        c[0]=ball.Q(0)  # the certified last abscissa is one before reversal
        self.c=c+[one]
        self.z=z+[one]
        self.A=[r+[ball.Q(0)] for r in A+[b]]
        self.rows=[(99,ev(0,28),[1/z[0]]),(q,ev(1,28),[ball.Q(0)]*size+[one])]
        for j in range(q):
            self.rows.append((q-1-j,[F(1,k+j+1) for k in range(q-j)],
                              [v*power(x,j) for v,x in zip(b,c)]))
    @property
    def n(self):return len(self.c)
    def avail(self,j):return [(f[:j+1],r) for k,f,r in self.rows if k>=j]
    def U(self,j):return kernel([f for f,_ in self.avail(j)],j+1)
    def row(self,j,f):
        fs,rs=zip(*self.avail(j))
        M=[list(col)+[y] for col,y in zip(zip(*fs),f)]
        H,p=rref(M,len(rs))
        assert len(M)==j+1 and all(not v[-1] for v in H[len(p):])
        w=[F(0)]*len(rs)
        for i,k in enumerate(p): w[k]=H[i][-1]
        assert lin(w,fs)==list(f[:j+1])
        return [sum((ball.Q(t)*r[i] for t,r in zip(w,rs) if t and i<len(r)),ball.Q(0)) for i in range(self.n)]
    def stage(self,x,j,f,prev=None):
        g=self.row(j-1,fJ(f)[:j])
        if prev is None: prev=self.row(j-1,ft(f,x)[:j])
        y=ball.Q(x)
        m=[-v/(c-y) if nz(v) else ball.Q(0) for v,c in zip(prev,self.c)]
        m += [ball.Q(0)]*(self.n-len(m))
        row=[g[i]+sum((v*r[i] for v,r in zip(m,self.A) if nz(v)),ball.Q(0)) for i in range(self.n)]
        z=ball.Q(f[0])+sum((u*v for u,v in zip(m,self.z)),ball.Q(0))
        for r in self.A:r.append(ball.Q(0))
        self.A.append(row+[ball.Q(0)])
        self.z.append(z);self.c.append(y)
        r=[-u for u in m]+[ball.Q(1)]
        self.rows.append((j,f[:j+1],r))
        return r

def generic(S,orders,node=None):
    for i,j in enumerate(orders):
        x=F(21+i,17) if node is None else node(i)
        U=S.U(j-1)
        M=[v for u in U for v in (J(u),tx(u,x))]
        N=kernel(M,j+1)
        S.stage(x,j,lin([F(17+i)**k for k in range(len(N))],N))

def unitrow(S,j,i):return S.row(j,[F(int(l==i)) for l in range(j+1)])

def left():
    K=12
    S=System(15,False)
    generic(S,[9,10,10,11,11,11])
    ys=[F(j,11) for j in (1,3,6,9)]
    E=[ev(y,K+1) for y in ys]
    H=[integ(y,K) for y in ys]
    for i,k in enumerate(range(4,0,-1)):
        x=F(25+i,13)
        options=H[:k]+[f[:K+1] for f in E[:k-1]]
        M=[[dot(f,v) for f in options] for u in S.U(K-1) for v in (J(u),tx(u,x))]
        w=choose(M,len(options));assert w[k-1]
        S.stage(x,K,lin(w,options))
    marks=[(F(1),28)]
    for y in ys+[F(j,11) for j in (2,4,7,10)]:
        S.stage(y,K+1,ev(y,K+1))
        marks.append((y,S.n-1))
    assert not S.U(K) and all(nonzero(v) for v in S.z)
    B=[[v*z for v,z in zip(unitrow(S,K,i),S.z)] for i in range(K+1)]
    A=[[x*z/S.z[i] for x,z in zip(row,S.z)] for i,row in enumerate(S.A)]
    return A,marks,B

def right(marks,d):
    S=System(12,True)
    e,I=12,4
    generic(S,[8,9,9,10,10,10,11,11,11,11,12,12])
    poly=[F(1)]
    for m in marks:poly=tx(poly,1-m)
    if len(marks)%2:poly=[-v for v in poly]
    mom=[sum(t/F(k+j+1) for j,t in enumerate(poly))/d**(k+1) for k in range(24)]
    nodes=[F(j,17) for j in (3,9,14,18)]
    psi=[mom]
    for x in reversed(nodes):psi.insert(0,ft(psi[0],x))
    Funs=[psi[0]]+[fJ(f) for f in psi[1:]]
    prep=[]
    for h,k in enumerate(range(I,0,-1)):
        opts=[f[:e+1] for f in Funs[:k+1]+psi[1:k]]
        x=F(25+h,13)
        M=[[dot(f,v) for f in opts] for u in S.U(e-1) for v in (J(u),tx(u,x))]
        w=choose(M,len(opts));assert w[k]
        f=lin(w,opts);prep.append(f)
        S.stage(x,e,f)
    x=F(29,13)
    f=lin([1]*(len(prep)+1),[Funs[0][:e+1]]+prep)
    S.stage(x,e,f)
    rho=S.row(e,Funs[0][:e+1])
    for k,x in enumerate(nodes,1):rho=S.stage(x,e+1,psi[k],prev=rho)
    assert not S.U(e)
    for c,v in zip(S.c,rho):
        assert all(nonzero(1-ball.Q(d)*c-ball.Q(m)) for m in marks)
        assert nonzero(v)
    return S,rho,[unitrow(S,e,i) for i in range(e+1)]

def main():
    a,d=F(2,3),F(3,7)
    A1,st,B=left()
    marks=[F(0)]+[a*x for x,_ in st]
    S,rho,H=right(marks,d)
    print('Exact moment solves and interval support and normalization checks passed;',len(A1),'+',S.n,'stages.',flush=True)
    from export import rigorous_join,write
    A,b=rigorous_join(A1,st,B,S,rho,H,marks,a,d)
    write(here/f's{len(b)}-p27.txt',A,b)

if __name__=='__main__':main()
