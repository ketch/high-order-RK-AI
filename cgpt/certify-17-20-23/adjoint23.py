"""Seven rational rank equations for the 60-stage order-23 adjoint, in monomials."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'priority-work'))
from chain21 import constants,b,iv
from trees16 import square,add_poly
from iv import I,val,krawczyk,newton,show,solve
from itertools import zip_longest
src=here.parents[1]/'realization/moderate/explicit9/data'
data=json.loads((src/'g23_1.json').read_text())
J=b.J
def shift(p):return [0]+p
def apply(f,p):return sum((x*y for x,y in zip(f,p)),iv(0))
def add(v,w):return add_poly(v,w)
def basis(n):return [[iv(int(i==j)) for i in range(n)] for j in range(n)]
def select(rows,rank):
    # Full pivoting, using only the centres for discrete chart selection.
    M=[[val(x).mid() for x in r] for r in rows]
    ri=list(range(len(M)));ci=list(range(len(M[0])))
    for k in range(rank):
        i,j=max(((i,j) for i in range(k,len(ri)) for j in range(k,len(ci))),key=lambda ij:M[ij[0]][ij[1]].mig())
        ri[k],ri[i]=ri[i],ri[k]; M[k],M[i]=M[i],M[k];ci[k],ci[j]=ci[j],ci[k]
        for r in M:r[k],r[j]=r[j],r[k]
        for r in M[k+1:]:
            h=r[k]/M[k][k]
            for j in range(k+1,len(ci)):r[j]-=h*M[k][j]
    return ri[:rank],ci[:rank]
def kernel(M,rank=None):
    rank=len(M) if rank is None else rank
    rows,cols=select(M,rank)
    free=[i for i in range(len(M[0])) if i not in cols]
    cf=solve([[M[i][j] for j in cols] for i in rows],[[-M[i][j] for j in free] for i in rows])
    out=[]
    for k,f in enumerate(free):
        w=[iv(0)]*len(M[0]);w[f]=iv(1)
        for j,c in zip(cols,cf):w[j]=c[k]
        out.append(w)
    return out
def annihilate(B,tests,rank=None):
    return [add(B,w) for w in kernel([[apply(f,t) for f in B] for t in tests],rank)]
def restrict(B,rows):
    return [add(B,w) for w in kernel([[apply(r,p) for p in B] for r in rows])]
def polynomials():
    ve,P,M,*_=constants()
    u=J(J(ve));bb=b.mul(ve,[M,-P,1]);F2=[J(u),J(bb)]
    S8=[u,shift(u),J(u),bb,shift(bb)]
    G=list(map(J,F2))+F2+[shift(F2[0])]
    cand=G+[u,shift(u),shift(shift(u)),bb,shift(bb),shift(shift(bb))]
    # Keep G as the first five; complete to U(9).
    U=G[:]
    for p in cand[5:]:
        if len(U)==8:break
        mat=list(zip_longest(*[t[1:] for t in U+[p]],fillvalue=iv(0)))
        try:rows,cols=select(mat,len(U)+1)
        except ZeroDivisionError:continue
        from iv import det
        if det([[mat[i][j] for j in cols] for i in rows]).mig()>iv('1e-80').mag():U.append(p)
    assert len(U)==8
    return [u,bb],S8,U,G,F2
def system(v,marks,pol,detail=False):
    d,a,*other=v
    xs=[iv(data['x'][0]),iv(data['x'][1])]+other[:-1];y=other[-1]
    pi=[1]
    for t in [iv(0),a]+[a*m for m in marks]:pi=b.mul(pi,[1-t,-1])
    raw=[[apply(pi,[iv(F(1,j+k+1)) for j in range(len(pi))])/dk for k,dk in enumerate(b.pw(d,18))]]
    for x in reversed(xs):raw.insert(0,[y-x*t for t,y in zip(raw[0],raw[0][1:])])
    jrow=lambda f:[t/(i+1) for i,t in enumerate(f[1:])]
    sr=lambda f:f[1:]
    T=[raw[1],sr(raw[1]),jrow(raw[1]),jrow(raw[2]),raw[2],jrow(raw[3]),raw[3],jrow(raw[4])]
    # All pairings below are on P10 or lower.
    T=[f[:11] for f in T]
    K=restrict(basis(11)[1:],T)
    row1,row2=raw[4],jrow(raw[5])
    wedge=lambda r,s,p,q:apply(r,p)*apply(s,q)-apply(r,q)*apply(s,p)
    eq=[wedge(row1,row2,*K)]
    S7,S8,U,G,F2=pol
    JG=list(map(J,G));W3,=annihilate(T[:6],JG)
    X=annihilate(T[:4],[J(J(f)) for f in F2])
    tf=[J(add([shift(f),f],[1,-y])) for f in F2]
    eq.append(wedge(*X,*tf))
    # On det=0 one of the two nonzero rows determines the kernel.
    best=max(tf,key=lambda p:max(val(apply(f,p)).mig() for f in X))
    W2,=annihilate(X,[best]);Jf,=restrict(list(map(J,F2)),[W2])
    P1=jrow(raw[1])
    eq.append(apply(P1,J(Jf)))
    laws=[w for r in (W3,W2) for w in (r,sr(r),jrow(r))]
    # Select a complement to Jf by deleting a basis polynomial, with a fixed gauge.
    H=restrict(U,laws)
    ix=max(range(1,len(Jf)),key=lambda k:val(Jf[k]).mig())
    h,=restrict(H,[basis(11)[ix]])
    eq.extend([apply(P1,J(h)),wedge(P1,sr(P1),Jf,h)])
    Nspace=annihilate(T,JG+[J(h)])
    # Quotient by W3, setting a nonzero monomial coordinate of W3 to zero.
    ix=max(range(11),key=lambda k:val(W3[k]).mig())
    nn,=annihilate(Nspace,[basis(11)[ix]])
    eq.extend([apply(nn,h),apply(nn,shift(h))])
    if detail:return raw,W2,W3,nn,h,Jf,xs,y
    return eq
def readblocks(path):
    def dec(x):return I(*x) if len(x)==2 and isinstance(x[0],int) else list(map(dec,x))
    return dec(json.loads(Path(path).read_text()))
def certify(marks):
    pol=polynomials()
    z=[data['d'],data['marks'][0],*data['x'][2:],data['stages'][6][1]]
    fn=lambda v:system(v,marks,pol)
    print('base residuals:',[show(x) for x in fn(list(map(iv,z)))],flush=True)
    center=newton(fn,list(map(iv,z)),2)
    verdict,V=krawczyk(fn,center,iv('1e-85').mag());assert verdict=='PASSED'
    return V,pol
if __name__=='__main__':
    marks=readblocks(sys.argv[1])[2]
    certify(marks)
