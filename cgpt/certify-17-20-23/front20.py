"""Certify the moving seed and its three quadratic dense-predictor conditions."""
from seed20 import *
def project(B,ref):
    M=list(zip(*B));ids=select(M,len(B))[0]
    return add(B,square([M[i] for i in ids],[ref[i] for i in ids]))
def stage_data(v):
    q,T,tj,FF,marks,jm,tm=left(v[:8],True)
    refs=[list(map(iv,f)) for f in json.loads((here/'gauges20.json').read_text())]
    stages=[]
    for n,K,f in [(6,u6,q),(7,u7,tj),(8,u8,T)]:
        if n==6:du=annihilate(basis(7),[q])
        else:du=annihilate(basis(n+1),restrict(K,[f]))
        stages.append(project(du,refs[len(stages)][:n+1]))
    col=max(zip(*jm),key=lambda t:max(val(x).mig() for x in t));f=add(FF,col)
    H1=project(annihilate(marks,[f]),refs[3][:9])
    H2=project(marks,refs[4][:9])
    g=max(FF,key=lambda p:val(apply(H1,p)).mig())
    y1=apply(H1,shift(g))/apply(H1,g);y2=apply(H2,shift(f))/apply(H2,f)
    return stages+[H1,H2], [v[0],v[0],y1,y2]
def predictor(parameters,fs,ys,marks,full=False):
    from join21 import pivots
    A,w,c,t=seed(parameters,True)
    z=iv(0);one=iv(1);c=c+[one];t=t+[z]
    A=[r+[z]*(14-len(r)) for r in A]+[w+[z]]
    rows=[(99,[one]+[z]*10,[one]),(9,[one]*11,[z]*13+[one])]
    for k in range(9):rows.append((8-k,[iv(F(1,j+k+1)) for j in range(11)],[v*ipow(x,k) for x,v in zip(c,w)]+[z]))
    def row(o,target):
        avail=[(f,r) for j,f,r in rows if j>=o]
        m=list(zip(*[f[:o+1] for f,r in avail]))
        # First independent columns, matching the source echelon convention.
        cols=pivots([[val(v) for v in rr] for rr in m])
        mm=[[r[j] for j in cols] for r in m];ids=select(mm,len(cols))[0]
        a=square([mm[i] for i in ids],[target[i] for i in ids])
        return [sum((v*avail[j][1][i] for j,v in zip(cols,a) if i<len(avail[j][1])),z) for i in range(len(c))]
    eq=[]
    def stage(o,x,f,omit=None,mark=False):
        sig=[z]*len(c) if mark else row(o-1,[s-x*p for p,s in zip(f,f[1:])])
        if omit is not None:assert val(sig[omit]).has0()
        m=[z if mark or i==omit or val(u).a==val(u).b==0 else u/(x-y) for i,(u,y) in enumerate(zip(sig,c))]
        h=f[0]+sum(m,z);tn=apply(m,t)/h
        if full:
            g=row(o-1,[s/(i+1) for i,s in enumerate(f[1:])])
            ar=[(g[i]+sum(mu*r[i] for mu,r in zip(m,A)))/h for i in range(len(c))]
            for r in A:r.append(z)
            A.append(ar+[z])
        c.append(x);t.append(tn);rr=[-y for y in m]+[h];rows.append((o,f,rr))
        if o==8:eq.append(apply(rr,[x*x for x in t]))
    for j,(o,x,f) in enumerate(zip([6,7,8,8,8],[parameters[-1]]+ys,fs)):stage(o,x,f,15 if j==2 else None)
    if not full:return eq
    for x in marks:stage(9,x,b.pw(x,9),mark=True)
    from rank16 import rank_at_least
    rank_at_least([f[:9] for o,f,r in rows if o>=8],9)
    return A,[row(8,r) for r in basis(9)],marks
def run20():
    V,adj=run();fs,ys=stage_data(V);marks=V[2:5]
    v,A,w=inp()
    def fn(v):return seed(v)+predictor(v,fs,ys,marks)
    ff=fn(independent(v));ids=select([x.g for x in ff],11)[1]
    def put(w):
        t=list(v)
        for j,x in zip(ids,w):t[j]=x
        return t
    f=lambda w:fn(put(w));print('Seed and three quadratic residuals',list(map(show,fn(v))),flush=True)
    ok,box=krawczyk(f,[v[i] for i in ids],iv('1e-72').mag());assert ok=='PASSED'
    sv=put(box);AA,ww,*_=seed(sv,True)
    print('Largest absolute error in seed coefficients',show(max((val(x-y) for r,s in zip(AA+[ww],A+[w]) for x,y in zip(r,s)),key=lambda e:e.mag())))
    return predictor(sv,fs,ys,marks,True),adj,V
if __name__=='__main__':run20()
