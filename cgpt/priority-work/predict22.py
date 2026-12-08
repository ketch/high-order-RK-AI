"""Interval proof for the 30-stage order-eleven dense predictor, branch B."""
from join16 import root,b,iv,krawczyk
from trees16 import square,add_poly
from join21 import pivots
from iv import val,I,P,newton,solve
from fractions import Fraction as F
import json,sympy as sy
base=root/'realization/moderate/explicit3/data'
K=10
def add(*pairs):return add_poly([f for a,f in pairs],[a for a,f in pairs])
def shift(f,x):return b.mul(f,[-x,1])
def kernel(j):
    M=sy.Matrix([[int(i==0) for i in range(j+1)],[1]*(j+1)]+[[sy.Rational(1,i+k+1) for i in range(j+1)] for k in range(12-j)])
    return [list(map(F,w)) for w in M.nullspace()]
q=list(map(iv,kernel(7)[0]))
def seed():
    import tempfile,subprocess,sys
    from pathlib import Path
    with tempfile.TemporaryDirectory() as tmp:
        data=Path(tmp)/'seed.json'
        subprocess.run([sys.executable,'-B',str(Path(__file__).with_name('seed22.py')),str(data)],check=True)
        am,bm=json.loads(data.read_text())
    mat=[[I(*v) for v in r] for r in am];w=[I(*v) for v in bm]
    c=[sum(r,iv(0)) for r in mat];c[0]=iv(0)
    t=[b.dot(r,[b.pw(x,4)[-1] for x in c])-b.pw(y,5)[-1]/5 for r,y in zip(mat,c)]
    return mat,w,c,t
def dual(pol,v,n):
    moment=[iv(F(6,5)**(k+1)/(k+1)) for k in range(25)]
    R=[[b.dot(g,moment[k:]) for k in range(n+1)] for g in pol]
    co=square([[b.dot(f,r) for r in R] for f in pol],v)
    return [b.dot(co,col) for col in zip(*R)]
def restrict(L,f):
    z=[b.dot(f,u) for u in L];p=max(range(len(L)),key=lambda i:val(z[i]).mig())
    return [add((1,u),(-z[i]/z[p],L[p])) for i,u in enumerate(L) if i!=p]
def calc(v,sd,build=False):
    mat,w,cn,prof=sd
    s,h,eta,*_=v
    xs=v[3:6];y1,y2=v[6:8];a1,a2,g1,g2,g3,g4=v[8:14]
    J=b.J;ap=b.dot
    Q=shift(q,s);Jq=J(q);bs=[Q,Jq,J(Jq),J(Q),[0]+Q]
    L=[J(Q),shift(Q,h),add((1,J(Jq)),(-eta,Q))]
    ev=[b.pw(x,11) for x in xs];ins=[[x*t*F(1,j+1) for j,t in enumerate(f)] for x,f in zip(xs,ev)]
    R=[add((1,ins[2]),(g1,ins[0]),(g2,ev[0]),(g3,ins[1]),(g4,ev[1])),add((1,ins[1]),(a1,ins[0]),(a2,ev[0])),ins[0]]
    out=[]
    for i,y in enumerate([y1,y2]):
        f=R[i]
        for j,u in enumerate(L):
            out.extend([ap(f,L[0] if i==0 and j==1 else J(u)),ap(f,shift(u,y))])
        L=restrict(L,f)
    u=L[0];out.append(ap(R[2],J(u)));y3=ap(R[2],[0]+u)/ap(R[2],u)
    zero=iv(0);one=iv(1);nodes=cn+[one];t=prof+[zero]
    rows=[(99,[one]+[zero]*13,[one]+[zero]*19),(12,[one]*14,[zero]*19+[one])]
    for k in range(12):
        rows.append((11-k,[iv(F(1,j+k+1)) for j in range(14)],[bi*b.pw(x,k)[-1] for bi,x in zip(w,cn)]+[zero]))
    A=[list(r)+[zero] for r in mat]+[list(w)+[zero]]
    def row(j,target):
        available=[(f,r) for o,f,r in rows if o>=j]
        ids=pivots([[val(t) for t in f[:j+1]] for f,r in available])
        assert len(ids)==len(available),(j,ids,len(available))
        coeff=square([[f[i] for f,r in available] for i in ids],[target[i] for i in ids])
        return [sum((a*r[i] for a,(_,r) in zip(coeff,available) if i<len(r)),zero) for i in range(len(nodes))]
    def stage(o,x,f,omit=None,mark=False):
        sigma=row(o-1,[f[j+1]-x*f[j] for j in range(o)]) if not mark else [zero]*len(nodes)
        m=[zero if i==omit or mark else v/(x-y) for i,(v,y) in enumerate(zip(sigma,nodes))]
        z=f[0]+sum(m,zero);tn=ap(m,t)/z
        if build:
            g=row(o-1,[f[j+1]/(j+1) for j in range(o)])
            new=[(g[i]+sum((mu*ar[i] for mu,ar in zip(m,A)),zero))/z for i in range(len(nodes))]
            for ar in A:ar.append(zero)
            A.append(new+[zero])
        nodes.append(x);t.append(tn);r=[-mu for mu in m]+[z];rows.append((o,f,r))
        if o==10:out.append(ap(r,[x*x for x in t]))
    stage(8,s,dual([Jq,Q,q],[0,0,1],8))
    stage(9,s,dual(bs,[0,1,0,0,0],9),omit=20)
    stage(9,h,dual(bs,[1,0,eta,0,h],9))
    for y,f in zip([y1,y2,y3],R):stage(10,y,f)
    if not build:return out
    W=[iv(1)]
    for node in [0,1]+xs:
        W=shift(shift(W,node),node)
    denominator=sum(c/(j+1) for j,c in enumerate(W))
    fourth=sum(c/(j+2) for j,c in enumerate(W))/denominator
    marks=xs+[fourth]
    for x in marks:stage(11,x,b.pw(x,11),mark=True)
    B=[row(10,[iv(int(i==j)) for i in range(11)]) for j in range(11)]
    return A,B,marks
def certify(line=0):
    sd=seed()
    init=json.loads((base/'q10B_sc.jsonl').read_text().splitlines()[line],parse_float=F)['v']
    f=lambda v:calc(v,sd)
    center=newton(f,list(map(iv,init)),5)
    verdict,V=krawczyk(f,center,iv('1e-115').mag());assert verdict=='PASSED'
    return calc(V,sd,True)
if __name__=='__main__':certify()
