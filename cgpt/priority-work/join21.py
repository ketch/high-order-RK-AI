"""Enclose the full 52-stage tableau, with a degree-nine adjoint chain."""
from chain21 import run,ratios
from trees16 import b,iv,I,P,sqrt,F,square
from iv import val
import sys,subprocess,tempfile,json
from pathlib import Path
import opening5 as op

def pivots(M):
    A=[list(map(iv,r)) for r in M];ids=[]
    for j in range(len(A[0])):
        i=len(ids)
        if i==len(A):break
        k=max(range(i,len(A)),key=lambda k:A[k][j].mig())
        if A[k][j].has0():continue
        A[i],A[k]=A[k],A[i]
        for r in A[i+1:]:
            w=r[j]/A[i][j]
            for l in range(j+1,len(r)):r[l]-=w*A[i][l]
        ids.append(j)
    return ids
def lin(M,t):
    cols=pivots(M)
    rows=pivots([[r[j] for r in M] for j in cols])
    assert len(rows)==len(cols)
    w=[iv(0)]*len(M[0])
    for j,v in zip(cols,square([[M[i][j] for j in cols] for i in rows],[t[i] for i in rows])):w[j]=v
    assert all((b.dot(r,w)-v).has0() for r,v in zip(M,t))
    return w

def build(chain=run, mark_ratios=None, return_blocks=False, opening_args=(), stage_refs=None):
    if mark_ratios is None:mark_ratios=ratios
    d,a,xs,U,fs,(y1,y2,y4,X),c,E,b1,u,bb=chain()
    S=op.run(*opening_args)
    kpoly=[48,-346,72,723,-738,216]
    lo,hi=op.poly.refine_root(F(149,1000),F(150,1000),eps=op.sy.Rational(1,10**400))
    k=I(iv(F(lo)).a,iv(F(hi)).b)
    def base(x):return b.ev([iv(F(int(t.numerator),int(t.denominator))) for t in x.to_list()[::-1]],k) if x else iv(0)
    radical=sqrt(base(op.disc))
    def cv(t):
        t=op.q(t);return base(t.a)+radical*base(t.b)
    S.A=[[cv(t) for t in r] for r in S.A];S.c=[cv(t) for t in S.c];S.z=[cv(t) for t in S.z]
    S.rows=[(o,list(map(cv,f)),list(map(cv,r))) for o,f,r in S.rows]
    def row(j,t,omit=None):
        avail=[(f,r) for o,f,r in S.rows if o>=j]
        mat=list(zip(*[f[:j+1] for f,r in avail]))
        if omit is not None:
            mat.append([r[omit] if omit<len(r) else iv(0) for f,r in avail]);t=t+[iv(0)]
        w=lin(mat,t)
        return [sum((v*r[i] for v,(_,r) in zip(w,avail) if i<len(r)),iv(0)) for i in range(S.n)]
    def stage(o,x,f,prev=None,omit=None):
        f=f[:o+1]
        g=row(o-1,[f[j+1]/(j+1) for j in range(o)])
        if prev is None: prev=row(o-1,[f[j+1]-x*f[j] for j in range(o)],omit)
        m=[iv(0) if i==omit else v/(x-t) for i,(t,v) in enumerate(zip(S.c,prev))]
        if omit is not None:assert prev[omit].has0()
        r=[-v for v in m]+[iv(1)]
        new=[g[i]+sum(v*ar[i] for v,ar in zip(m,S.A)) for i in range(S.n)]
        for ar in S.A:ar.append(iv(0))
        S.A.append(new+[iv(0)]);S.c.append(x);S.z.append(f[0]+b.dot(m,S.z));S.rows.append((o,f,r));S.n+=1
        return r
    def dual(degree,pol,values):
        m=[[p[j] if j<len(p) else iv(0) for j in range(1,degree+1)] for p in pol]
        assert len(pivots(m))==len(m)
        # Additional free coefficients are harmless; fixing them also keeps the row dense.
        w=lin(m,[v-sum(r,iv(0)) for r,v in zip(m,values)])
        return [iv(0)]+[a+1 for a in w]
    ju=b.J(u)
    tests=[(8,y1,[u,[0]+u,ju,bb,b.J(bb)],[1,y1,0,b1,0]),
           (9,y2,U+[c,E,ju,b.mul(b.lin(y1),u)],[0]*7+[1]),
           (9,y1,U+[c,E,ju],[0]*6+[1]),(9,y4,U+[c,E],[0]*5+[1]),(9,X,U+[c],[0]*4+[1])]
    for i,(o,y,pol,values) in enumerate(tests):
        f=dual(o,pol,values)
        if stage_refs is not None:
            ref=[iv(t)*s for t,s in zip(stage_refs[i],b.pw(d,o))]
            pick=next(j for j,v in enumerate(values) if not val(v).has0())
            scale=b.dot(ref,pol[pick])/values[pick]
            # Set all free coordinates of the correction to zero.
            m=[[p[j] if j<len(p) else iv(0) for j in range(1,o+1)] for p in pol]
            correction=[iv(0)]+lin(m,[v*scale-b.dot(ref,p) for v,p in zip(values,pol)])
            f=[x+y for x,y in zip(ref,correction)]
        stage(o,y/d,[t/s for t,s in zip(f,b.pw(d,o))],omit=15 if i==2 else None)
    # fs uses q=d*s. Physical chain multiplication contributes one factor
    # of 1/d at each link, and the top functional itself carries 1/d.
    psi=[[v/s for v,s in zip(f,b.pw(d,len(f)+len(xs)+1)[len(xs)-k+1:])] for k,f in enumerate(fs)]
    rho=row(9,psi[0][:10])
    for k,x in enumerate(xs,1):rho=stage(10,x/d,psi[k],prev=rho)
    assert len(pivots(list(zip(*[f[:10] for o,f,r in S.rows if o>=9]))))==10
    phys=[iv(0),a]+[a*r for r in mark_ratios]
    assert all(not v.has0() for v in rho) and all(not (1-d*x-m).has0() for x in S.c for m in phys)
    H=[row(9,[iv(int(i==j)) for j in range(10)]) for i in range(10)]
    if return_blocks:return [S.A,S.c,S.z,H,rho,phys,[d,a]]
    # Isolate imports of the existing ball-arithmetic join from the opening modules.
    with tempfile.TemporaryDirectory() as temp:
        temp=Path(temp);arg=temp/'adj.json'
        def enc(v):return [v.a,v.b] if isinstance(v,I) else [enc(q) for q in v]
        arg.write_text(json.dumps(enc([S.A,S.c,S.z,H,rho,phys,[d,a]])))
        subprocess.run([sys.executable,'-B',str(Path(__file__).with_name('export21.py')),str(arg),*map(str,ratios)],check=True)
if __name__=='__main__':build()
