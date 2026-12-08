"""Build generalized adjoint rows, checking their polynomial functionals over K."""
from types import SimpleNamespace

def make(m,Q,C,R,mom):
    K=C.constant
    z=list(map(K,R.z))
    A=[list(map(K,r)) for r in R.A]
    c=list(R.c)
    rows=[(grade,f,list(map(K,r))) for grade,f,r in R.rows if grade>=9]
    def combine(coeff, vectors):
        return [sum((K(v)*r[i] for v,r in zip(coeff,vectors) if i<len(r)),C.zero)
                for i in range(len(c))]
    def available(j): return [(f[:j+1],r) for grade,f,r in rows if grade>=j]
    def row(j,target):
        fs,vs=zip(*available(j))
        matrix=list(zip(*fs))
        w,_=m.solve(matrix,target[:j+1])
        assert all(not(sum((v*t for v,t in zip(w,line)),Q(0))-y)
                   for line,y in zip(matrix,target))
        return combine(w,vs)
    def stage(x,j,nu,g=None,previous=None):
        if g is None: g=row(j-1,m.fJ(nu))
        if previous is None: previous=row(j-1,m.ft(nu,x))
        # -previous is the multiplication predecessor in the adding-a-stage formula.
        assert all(cx-x for cx in c)
        ratios=[-v/K(cx-x) for v,cx in zip(previous,c)]
        ratios += [C.zero]*(len(c)-len(ratios))
        new_z=K(nu[0])+sum((u*v for u,v in zip(ratios,z)),C.zero)
        new_a=[(g[i] if i<len(g) else C.zero)+sum((u*r[i] for u,r in zip(ratios,A) if u),C.zero)
               for i in range(len(c))]
        for r in A: r.append(C.zero)
        A.append(new_a+[C.zero])
        c.append(x); z.append(new_z)
        r=[-u for u in ratios]+[C.one]
        rows.append((j,nu,r))
        return r

    for x,y in ((6,21),(7,22)): stage(Q(x),10,m.I_(Q(y),26))
    nodes=list(map(Q,range(15,20)))
    psi=[mom]
    for x in reversed(nodes): psi.insert(0,m.ft(psi[0],x))
    F=[psi[0]]+[m.fJ(f) for f in psi[1:]]
    prep={}
    for i,k in enumerate((5,4,3,2)):
        x=Q(8+i)
        options=F[:k+1]+psi[1:k]
        missing=m.null([f for f,_ in available(10)],11)
        assert len(missing)==4-i
        restrictions=[p for u in missing for p in (m.J(u),m.tx(u,x))]
        basis=m.null([[m.app(f,u) for f in options] for u in restrictions],len(options))
        w=[sum(((j+1)*v[l] for j,v in enumerate(basis)),Q(0)) for l in range(len(options))]
        assert w[k]
        nu=m.lin(*zip(w,options))
        assert all(not m.app(nu,u) for u in restrictions)
        prep[k]=(nu,stage(x,11,nu),w)
    F_rows={1:stage(Q(12),11,F[1])}
    summands=[F[0],F[1]]+[prep[k][0] for k in prep]
    mixed=stage(Q(13),11,m.lin(*[(1,f) for f in summands]))
    parts=[F_rows[1]]+[prep[k][1] for k in prep]
    F_rows[0]=combine([1]+[-1]*len(parts),[mixed]+parts)
    high=[F_rows[0]]
    for k,x in enumerate(nodes,1):
        if k>=2:
            _,g,w=prep[k]
            others=[F_rows[i] for i in range(k)]+high[1:k]
            other_weights=w[:k]+w[k+1:]
            F_rows[k]=combine([1/w[k]]+[-v/w[k] for v in other_weights],[g]+others)
        high.append(stage(x,12,psi[k],g=F_rows[k],previous=high[-1]))
    fs=[m.E_(Q(0),12)]+F+psi[1:]
    vectors=[[C.one]]+[F_rows[i] for i in range(6)]+high[1:]
    matrix=[[f[i] for f in fs]+[Q(int(i==j)) for j in range(12)] for i in range(12)]
    inverse,piv=m.rref(matrix,12)
    assert len(piv)==12
    D=[combine([r[12+i] for r in inverse],vectors) for i in range(12)]
    rho=high[-1]
    for i,l in ((6,12),(7,13)):
        assert not(c[i]-c[l])
        A[l]=[v+w for v,w in zip(A[l],A[i])]
        for r in A: r[i]-=r[l]
        z[l]+=z[i]
        for r in [rho,*D]: r[i]-=r[l]
    assert all(not rho[i] for i in range(1,6))
    assert len(c)==39 and all(not A[i][j] for i in range(len(c)) for j in range(i,len(c)))
    return SimpleNamespace(A=A,c=c,z=z,n=len(c)),rho,D
