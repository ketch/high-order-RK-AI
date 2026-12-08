"""Reconstruct the two triples, the degree-ten rows and the six chain stages."""
from adjoint23 import *
from trees16 import sqrt
from iv import P
from join21 import lin
import opening5 as op
def stages(V,pol,marks):
    raw,w2,w3,nn,h,jf,xs,y=system(V,marks,pol,True)
    s7,s8,u9,G,F2=pol
    def triple(n,nz,F2,first,last_r=None):
        zg=iv(data['stages'][first][1])
        # Fix one root; solve for sum and product of the remaining two roots.
        A=[];rr=[]
        for f in F2:
            g=add([shift(f),f],[1,-zg])
            A.append([-apply(n,shift(g)),apply(n,g)])
            rr.append(-(apply(nz,shift(shift(f)))-zg*apply(n,shift(shift(f)))))
        s,p=square(A,rr);disc=sqrt(s*s-4*p);l=(s-disc)/2;r=(s+disc)/2
        q=add([nz,n],[1,-r]);nnz=add([nz,n],[1,-(r+1 if last_r is None else last_r)])
        return [(zg,add([q[1:],q],[1,-l])),(l,q),(r,nnz)]
    # Two functionals on U9 annihilate G+h. Choose lifts to monomial coordinates.
    U=G+[h];units=basis(10)
    # Work in dual coordinates on a monomial minor of U9.
    ids=select(list(zip_longest(*u9,fillvalue=iv(0))),8)[0]
    du=annihilate([units[i] for i in ids],U)
    M=[[apply(f,shift(t)) for f in du]+[-apply(f,t) for f in du] for t in s8]
    w,=kernel(M,3);n=add(du,w[:2]);nz=add(du,w[2:])
    st=triple(n,nz,s7,0)
    # Same pencil at the second triple, with n=nn+t*w3.
    m=[[apply(w3,shift(f)),-apply(nn,f),-apply(w3,f)] for f in G[2:]]
    t,r,k=square(m,[-apply(nn,shift(f)) for f in G[2:]])
    n=add([nn,w3],[1,t]);nz=add([n,w3],[r,k-r*t])
    st+=triple(n,nz,F2,3,r)
    W1=[v/(i+1) for i,v in enumerate(raw[1][1:])]
    f=max([jf,h],key=lambda t:val(apply(W1,t)).mig())
    y1=apply(W1,shift(f))/apply(W1,f)
    f1,=restrict([jf,h],[W1])
    y0=apply(raw[0],shift(f1))/apply(raw[0],f1)
    st += [(y,w2),(y1,W1),(y0,raw[0])]
    for (node,_),(_,ref,_) in zip(st,data['stages']):
        assert (node-iv(ref)).mag()<iv('1e-65').mag(),(show(node),ref)
    return st,xs,[[v/V[0] for v in r] for r in raw]

def build(V,pol,marks):
    S=op.run(('0.321972','0.572584','0.047197','0.894844','-0.138937'),True)
    lo,hi=op.poly.refine_root(F(149,1000),F(150,1000),eps=op.sy.Rational(1,10**400))
    k=I(iv(F(lo)).a,iv(F(hi)).b)
    def base(x):return b.ev([iv(F(int(t.numerator),int(t.denominator))) for t in x.to_list()[::-1]],k) if x else iv(0)
    rad=sqrt(base(op.disc))
    def cv(t):
        t=op.q(t);return base(t.a)+rad*base(t.b)
    S.A=[[cv(t) for t in r] for r in S.A];S.c=list(map(cv,S.c));S.z=list(map(cv,S.z))
    S.rows=[(o,list(map(cv,f)),list(map(cv,r))) for o,f,r in S.rows]
    def row(j,f):
        avail=[(h,r) for o,h,r in S.rows if o>=j]
        w=lin(list(zip(*[h[:j+1] for h,r in avail])),f[:j+1])
        return [sum((v*r[i] for v,(_,r) in zip(w,avail) if i<len(r)),iv(0)) for i in range(S.n)]
    def stage(o,x,f,prev=None):
        g=row(o-1,[v/(j+1) for j,v in enumerate(f[1:])])
        if prev is None:prev=row(o-1,[v-x*t for v,t in zip(f[1:],f)])
        m=[v/(x-y) for v,y in zip(prev,S.c)]
        z=f[0]+apply(m,S.z)
        ar=[g[i]+sum(v*ar[i] for v,ar in zip(m,S.A)) for i in range(S.n)]
        for ar0 in S.A:ar0.append(iv(0))
        S.A.append(ar+[iv(0)]);S.c.append(x);S.z.append(z);S.n+=1
        rr=[-v for v in m]+[iv(1)];S.rows.append((o,f,rr));return rr
    st,xs,raw=stages(V,pol,marks)
    for (x,f),(o,_,ref) in zip(st,data['stages']):
        ref=list(map(iv,ref));scale=max(t.mag() for t in ref);ref=[v/I(scale,scale) for v in ref]
        # Lift the new functional with the numerical method's choice of free moments.
        fs=[h[:o+1] for j,h,_ in S.rows if j>=o]+[f[:o+1]]
        rows=fs[:-1];chosen=[]
        for f0 in rows:
            cand=chosen+[f0]; mat=list(zip(*cand))
            try:
                idx,_=select(mat,len(cand))
                from iv import det
                if det([[mat[i][j] for j in range(len(cand))] for i in idx]).mig()>iv('1e-60').mag():chosen=cand
            except ZeroDivisionError:pass
        fs=chosen+[fs[-1]];M=list(zip(*fs));ids=select(M,len(fs))[0]
        print("Lifting stage",S.n+1,"grade",o,"coordinates",len(fs),flush=True)
        w=square([M[j] for j in ids],[ref[j] for j in ids]);assert not val(w[-1]).has0()
        g=add(fs,w)
        assert all((t-u).mag()<iv('1e-65').mag() for t,u in zip(g,ref))
        stage(o,x,g)
    from rank16 import rank_at_least
    rank_at_least([f[:11] for o,f,r in S.rows if o>=10]+[f[:11] for f in raw[1:6]],11)
    rho=row(10,raw[0])
    for j,x in enumerate(xs,1):rho=stage(11,x,raw[j][:12],rho)
    H=[row(10,r) for r in basis(11)]
    from rank16 import rank_at_least
    rank_at_least([f[:11] for o,f,r in S.rows if o>=10],11)
    d,a=V[:2];phys=[iv(0),a]+[a*m for m in marks]
    assert all(not z.has0() for z in rho) and all(not (1-d*x-m).has0() for x in S.c for m in phys)
    return [S.A,S.c,S.z,H,rho,phys,[d,a]]
if __name__=='__main__':
    from predictor23 import encode
    L,B,marks=readblocks(sys.argv[1]);V,pol=certify(marks)
    adj=build(V,pol,marks)
    Path(sys.argv[2]).write_text(json.dumps(encode([adj,L,B,marks])))
