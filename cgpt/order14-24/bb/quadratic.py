"""Relative resultant interpolation on the quadratic exceptional opening."""
from exceptional_elim import *
from itertools import combinations
from functools import reduce
from sympy.polys.rings import ring
from fractions import Fraction

def matrix_data(L,exc,omit):
    F=Fibre(L);R,X,D=ring('X,D',F.field);Z=R.zero
    lift=lambda y:R.from_dict({(j,0):coef for (j,),coef in F.get(y).items()})
    n=[Z]+[lift(y) for y in stage('IIb',exc)[3]]
    rows=[]
    for j in range(3,7):
        m=j*D*n[j-1]-(j+1)*n[j]
        rows.append([j*((j-1)*D*n[j-2]-(j+1)*n[j-1]),m,-n[j],(j+1)*(n[j]-m)])
    def dt(M):
        if len(M)==1:return M[0][0]
        return sum(((-1)**i*v*dt([r[:i]+r[i+1:] for r in M[1:]]) for i,v in enumerate(M[0])),Z)
    def primitive(v):
        g=reduce(lambda a,b:a.gcd(b),v)
        return [z.exquo(g) for z in v],g
    selected=[row for i,row in enumerate(rows) if i!=omit]
    (t,s,be,u),ct=primitive([(-1)**j*dt([r[:j]+r[j+1:] for r in selected]) for j in range(4)])
    E=sum((c*v for c,v in zip(rows[omit],[t,s,be,u])),Z)
    n0=2*(3*(D*u+t)-D*s)*n[1]+(be-3*(4*u-s))*n[2]
    nn,cn=primitive([n0]+[2*D*t*z for z in n[1:]])
    I=inverse_pairing()
    # Rational constants multiply through the ring explicitly.
    rc=lambda num,den=1:R(F.field.convert(sp.Rational(num,den)))
    den=lambda z:rc(z.p,z.q)
    f=[[den(I[i,j])*nn[j+1] for j in range(6)] for i in range(6)]
    first=[Z]+f[0]
    J=[Z]+[sum((rc(1,i+2)*f[i][j] for i in range(6)),Z) for j in range(6)]
    P0=[-nn[0]]+[sum((rc(1,(i+2)*(i+3))*f[i][j] for i in range(6)),Z) for j in range(6)]
    Q0=[(D*(s-2*u)-2*t)*nn[0]-(2*(s-3*u)+be)*nn[1]]
    Q0 += [D*(t*J[j-1]+rc(1,56)*((u*first[j] if j<7 else Z)-t*first[j-1])) for j in range(1,8)]
    P,cp=primitive(P0);Q,cq=primitive(Q0)
    guard=D*t*u*ct*(t-D*u)
    def strip_k(y):
        while True:
            g=y.gcd(guard)
            if g.is_ground:return y
            y=y.exquo(g)
    for y in [cp,cq,cn]:assert strip_k(y).is_ground
    return R,n,[t,s,be,u],ct,guard,strip_k(E),P,Q

def parts(v):
    zz=[pol(0),pol(0)]
    for (i,j),c in v.items():
        for s,z in enumerate(reversed(c.to_list())):
            zz[s]+=pol(str(z))*a**i*b**j
    return zz

def combine(q,h):
    return q[0]+h*q[1]

def grid_exact(P,Q):
    from algebra import C,pointer,Poly
    import os
    lib=C.CDLL(os.environ['BB_GRID'])
    lib.start()
    fn=lib.exact_grid
    fn.argtypes=[C.POINTER(pointer),C.c_long,C.POINTER(pointer),C.c_long];fn.restype=pointer
    cv=lambda v:(pointer*len(v))(*(z.p for z in v))
    return Poly(fn(cv(P),len(P),cv(Q),len(Q)))

def interpolate(vals,xs):
    # Fixed quadratic field: k^2 = (23*k-15)/9.
    w=sp.Symbol('k');L=sp.Poly(9*w*w-23*w+15,w,domain=sp.QQ)
    out=[pol(0),pol(0)]
    U=sp.Poly.from_list([1],w,domain=sp.QQ)
    for x in xs:U*=sp.Poly(w-x,w,domain=sp.QQ)
    for x,v in zip(xs,vals):
        lag=(U.exquo(sp.Poly(w-x,w,domain=sp.QQ)).rem(L))*sp.Rational(1,U.diff().eval(x))
        for i in range(2):out[i]+=v*Fraction(lag.nth(i))
    return out

def relative(P,Q):
    P,Q=[[parts(z) for z in v] for v in (P,Q)]
    m,n=len(P)-1,len(Q)-1
    vals=[];xs=[]
    for x in range(2,60):
        ff=[combine(v,x) for v in P];gg=[combine(v,x) for v in Q]
        if not ff[-1] or not gg[-1]:continue
        vals.append(grid_exact(ff,gg));xs.append(x)
        if len(vals)==m+n+1:break
    assert len(vals)==m+n+1
    return interpolate(vals,xs)

def resultant(E,H):
    m=max(v.deg()[1] for v in E);n=max(v.deg()[1] for v in H)
    vals=[];xs=[]
    for x in range(2,2*m+2*n+10):
        aa=combine(E,x);bb=combine(H,x)
        if aa.deg()[1]!=m or bb.deg()[1]!=n:continue
        vals.append(aa.op(b'r',bb));xs.append(x)
        if len(vals)==m+n+1:break
    assert len(vals)==m+n+1
    return interpolate(vals,xs)

def norm(v):
    x,y=v
    return 9*x*x+23*x*y+15*y*y

def setup(L,exc,omit):
    R,n,pars,ct,guard,E,P,Q=matrix_data(L,exc,omit)
    print('[X] quadratic local rows built',omit,flush=True)
    hs=relative(P,Q)
    print('[X] quadratic relative scale norm degrees',[v.deg() for v in hs],flush=True)
    E=parts(E);H=hs
    rr=resultant(E,H)
    assert norm(rr)
    return n,pars,ct,guard,E,H,P,Q,rr

def residue_scale(partsdata,p,K,X,D,degree=None,cut=0):
    n,P,Q,params=partsdata
    get=lambda rows:[combine(v,K) for v in rows]
    return test_scale(p,X,D,get(n),get(P)[cut:],get(Q),get(params),degree)

def check_high(L,Lk,rel,eq,data,gu):
    # One place of L controls all choices of k if its quadratic splits and
    # BOTH roots at the place are treated.
    for pv in sp.primerange(1009,3000):
        p=int(pv);ks=linear_places(Lk,p)
        if len(ks)!=2:continue
        for X in linear_places(L,p):
            cases=[]
            for K in ks:
                if value(combine(rel,K),X,0,p):cases.append('other conjugate');continue
                forms=[combine(v,K) for v in eq]
                ys=[polynomial(at_a(v,X,p),p) for v in forms]
                if not any(g.degree()==max(y.deg()[1] for y in v) for g,v in zip(ys,eq)):break
                h=reduce(lambda y,z:y.gcd(z),ys)
                if not h.degree():cases.append('no node');continue
                if h.degree()!=1:break
                D=-int(h.monic().nth(0))%p
                if not value(combine(gu,K),X,D,p):break
                ans=residue_scale(data,p,K,X,D)
                if not ans:break
                cases.append(ans)
            if len(cases)==2:return p,X,ks,cases
    raise ValueError('large orbit')

def low(L,rel,eq,data,gu):
    F=Fibre(L)
    if rel[1].rem(L):
        from algebra import C,pointer,Poly
        import os
        lib=C.CDLL(os.environ['BB_GRID']);lib.start()
        fn=lib.field_ratio;fn.restype=pointer;fn.argtypes=[pointer,pointer,pointer]
        r,s=[z.rem(L) for z in rel]
        minus_r=-r
        k=Poly(fn(L.p,minus_r.p,s.p))
        assert not (r+k*s).rem(L)
        ks=[k]
    else:
        assert not rel[0].rem(L)
        # Split the pencil polynomial over the SMALL quadratic field first.
        # If it splits, each relative factor is a linear equation for k
        # modulo the original irreducible rational pencil factor.
        K=Fibre(pol('9*a^2-23*a+15'));v=K.get(pol(str(L).replace('a','b')))
        factors=v.factor_list()[1];ks=[]
        for v,m in factors:
            parts0=[pol(0),pol(0)]
            for (j,),coef in v.items():
                for i,c0 in enumerate(reversed(coef.to_list())):parts0[i]+=pol(str(c0))*a**j
            assert parts0[1].rem(L)
            rr0=[F.get(z).LC for z in parts0]
            ks.append(F.unpack(F.ring.ground_new(-rr0[0]/rr0[1])))
        assert len(ks)==2 and ks[0].rem(L)-ks[1].rem(L)
    for k in ks:
        print('[X] opening embedding obtained',L.deg()[0],flush=True)
        assert not (9*k*k-23*k+15).rem(L)
        sub=lambda z:combine(z,k).rem(L)
        from algebra import fibre_gcd
        E=sub(eq[0]);z=E
        guard=sub(gu)
        assert z
        if not guard:continue
        # Univariate arithmetic over the residue number field. The dividend
        # has degree at most three, so strip only its common factors.
        G=F.get(z)
        while G.degree()>0:
            common=fibre_gcd(L,F.unpack(G),guard)
            if common.deg()[1]==0:break
            G=G.exquo(F.get(common).monic())
        print('[X] guarded node polynomial degree',G.degree(),flush=True)
        assert G
        if G.degree()==0:continue
        # Only divide by exact opening-field factors. It suffices to reduce the
        # other equations modulo the at-most-cubic candidates in the node.
        for v in eq[1:]:
            if G.degree()==0:break
            G=G.gcd(F.get(sub(v)))
        for d,mu in G.factor_list()[1]:
            n,P,Q,params=data
            indices=[i for i,y in enumerate(P) if F.get(sub(y))%d]
            assert indices
            for p,X,D in places(F,d,1009,4000):
                K=value(k,X,0,p)
                if not value(sub(gu),X,D,p):continue
                ans=residue_scale(data,p,K,X,D,indices[-1]-indices[0],indices[0])
                if ans:
                    print('[X] quadratic small orbit pencil/node degrees',L.deg()[0],d.degree(),'opening ratio',K,ans,flush=True)
                    break
            else:raise ValueError('small orbit')
def prepare(path):
    from pathlib import Path
    import json
    Lk,exc=next((L,e) for L,e in charts() if L.deg()[0]==2 and not e[1])
    n,pars,ct,guard,E,H,P,Q,rr=setup(Lk,exc,0)
    twin=lambda v:[str(z) for z in v]
    group=lambda row:[twin(parts(z)) for z in row]
    data={'relative_projection':twin(rr),'E':twin(E),'H':twin(H),'guards':twin(parts(guard)),
          'rows':list(map(group,(n,P,Q,pars)))}
    Path(path).write_text(json.dumps(data))
    print('[X] exact quadratic projection and residual polynomials prepared',flush=True)

def run(omit,path=None,index=None):
    from pathlib import Path
    import json
    Lk,exc=next((L,e) for L,e in charts() if L.deg()[0]==2 and not e[1])
    if omit==0:
        saved=json.loads(Path(path).read_text())
        twin=lambda v:list(map(pol,v))
        rr,E,H,gu=map(twin,[saved[v] for v in ('relative_projection','E','H','guards')])
        data=[[twin(v) for v in row] for row in saved['rows']]
        old=[]
    else:
        R,n,pars,ct,guard,E,P,Q=matrix_data(Lk,exc,omit)
        E=parts(E);H=None
        print('[X] quadratic alternate pivot',omit,'local rows constructed',flush=True)
        # Earlier affine minors, formed directly without recomputing the scale norms.
        D=next(iter(n)).ring.gens[1]
        rows=[]
        for j in range(3,7):
            m=j*D*n[j-1]-(j+1)*n[j];rows.append([j*((j-1)*D*n[j-2]-(j+1)*n[j-1]),m,-n[j]])
        def determinant3(rows):
            (a,b,c),(d,e,f),(g,h,i)=rows
            return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
        old=[parts(determinant3(rows[:j]+rows[j+1:])) for j in range(omit)]
    if omit:
        projections=[resultant(E,z) for z in old]
        rr=next(r for r in projections if norm(r))
    projection=norm(rr)
    if omit:
        for rel in projections:
            pr=norm(rel)
            if pr:projection=projection.gcd(pr)
    ff=factor_a(projection)
    if omit==0:
        text=json.dumps({'opening':'9*k^2-23*k+15','variable':'a (nonpure pencil ratio)',
                         'rational_norm_factors':[[str(h),m] for h,m in ff]},indent=2)+'\n'
        path=Path(__file__).with_name('exceptional-quadratic.json')
        if os.environ.get('EXPORT_BB')=='1':path.write_text(text)
        else:assert path.read_text()==text
    print('[X] quadratic pivot',omit,'rational pencil factors',[(v.deg()[0],m) for v,m in ff],flush=True)
    if omit:
        data=[[parts(v) for v in row] for row in (n,P,Q,pars)]
        gu=parts(guard)
    eq=[E,*([H] if H is not None else []),*old]
    for L,m in ff:
        if index is not None and L.deg()[0]!=index:continue
        print('[X] checking pencil degree',L.deg()[0],flush=True)
        if L.deg()[0]>=20:
            print('[X] quadratic high orbit',L.deg()[0],check_high(L,Lk,rr,eq,data,gu),flush=True)
        else:low(L,rr,[E,*old],data,gu)
    print('[X] quadratic row choice',omit,'tested orbits excluded',flush=True)
if __name__=='__main__':
    if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
    if sys.argv[1]=='prepare':prepare(sys.argv[2])
    else:run(int(sys.argv[1]),sys.argv[2] if len(sys.argv)>2 else None,int(sys.argv[3]) if len(sys.argv)>3 else None)
