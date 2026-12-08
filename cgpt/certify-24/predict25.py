"""Local monomial coordinates of the dense order twelve predictor."""
import certificate as chart
from certificate import R,Fr,ker,cut,tr,mix,cols,pad,J,sh,ap,dot,solve1,small,biggest,chk,mid,here,root,jac,newton,krawczyk,ad,rank
import json,sys,pickle
import p23
seed=p23.load_seed(sys.argv[1])
seed_sys=p23.Sys(*seed)
dead=[b.is0() for b in seed[1]]
assert [i for i,v in enumerate(dead) if v]==[1,2,3,5]
src=json.loads((root/'realization/moderate/explicit7/data/k11_C1b.json').read_text())
st=[(o,R(y),list(map(R,f))) for o,y,f in src['stages']]
marks=list(map(R,src['marks']))
def source_rows(S,H): return [f[:H+1] for o,f,r in S.rows if o>=H]
seed_ker={h:ker(source_rows(seed_sys,h)) for h in range(7,12)}
# One profile of degree five and one additional profile in degree six.
c=seed_sys.c
def defect(k):
    return [dot(r,[x**(k-1) for x in c[:len(r)]])-x**k/k for r,x in zip(seed_sys.A,c)]
t=defect(5); t6=defect(6)
live=[i for i in range(19) if not dead[i]]
rank([[v[i] for i in live] for v in [t,[x*a for x,a in zip(c,t)],t6]])
def fit(B,f):
    ix=chart.pivot_columns(B)
    return solve1([[v[i] for v in B] for i in ix],[f[i] for i in ix])
def fixed(x): return R(mid(x).str(135,False))
gauges=[]
init=[]
def evaluate(v,first=False,finish=False):
    chart.cursor=0
    S=p23.Sys(*seed); S.dead=dead
    U={h:b[:] for h,b in seed_ker.items()}; ts=t[:]; ss=t6[:]; eq=[]
    x=marks[:3] if first else v[-6:-3]
    lasty=[s[1] for s in st[-3:]] if first else v[-3:]
    ptr=0
    for k,(h,y0,ref) in enumerate(st):
        y=(y0 if first else v[ptr]) if k<8 else lasty[k-8]
        old=source_rows(S,h); lo=U[h-1]
        cond=[pad(p,h+1) for q in lo for p in (J(q),sh(q,y))]
        if k<8:
            selected=cols(old)
            # Remove previously available rows by fixing coordinates.
            coord=[[R(int(i==j)) for i in range(h+1)] for j in selected]
            B=ker(cond+coord)
            if first:
                a=fit(old+B,ref); scale=max(range(len(B)),key=lambda i:abs(chart.scalar(a[len(old)+i])))
                gauges.append(([fixed(w) for w in a[:len(old)]],scale,fixed(a[len(old)+scale])))
                init.extend([y]+[fixed(w) for i,w in enumerate(a[len(old):]) if i!=scale])
            pre,piv,sc=gauges[k]; chk(sc)
            vals=list((init if first else v)[ptr+1:ptr+len(B)]);vals.insert(piv,sc)
            f=mix(old+B,pre+vals);ptr+=len(B)
        else:
            j=10-k
            I=p23.I_(x[j])[:12]
            B=[row[:12] for m in x[:j] for row in [p23.I_(m),p23.E_(m)]]
            assert len(B)==len(cond)
            if B:
                w=solve1([[ap(row,q) for row in B] for q in cond],[-ap(I,q) for q in cond])
                I=mix([I]+B,[R(1)]+w)
            if first:
                a=fit(old+[I],ref);gauges.append([fixed(w) for w in a])
            chk(gauges[k][-1]); f=mix(old+[I],gauges[k])
        for previous in S.c: chk(y-previous)
        r=S.stage(h,y,f)
        for profile in [ts,ss]: profile.append(-dot(r[:-1],profile)/r[-1])
        if h>=10: eq.append(dot(r,[a*a for a in ts]))
        if h==11: eq.append(dot(r,[a*b for a,b in zip(ts,ss)]))
        for j in U:
            if j<=h and U[j]: U[j]=cut(U[j],[f])
    if first:init.extend(x+lasty)
    assert ptr==13 and len(eq)==13
    if finish:
        for m in x:
            S.stage(12,m,p23.E_(m),mark=True);U[11]=cut(U[11],[p23.E_(m)])
        assert len(U[11])==1
        poly=J(U[11][0]); dv=U[11][0]
        if finish=='poly':
            chart.cursor=None
            return poly
        # The polynomial depends on the chart coordinates alone. Center its
        # enclosure to retain precision through the successive kernel cuts.
        center=[mid(a) for a in v]
        pc=evaluate(center,finish='poly')
        _,der=jac(lambda w:evaluate(w,finish='poly'),v)
        poly=[a+dot(r,[b-c for b,c in zip(v,center)]) for a,r in zip(pc,der)]
        dv=[i*a for i,a in enumerate(poly) if i]
        from ballc import ev,blow
        x4=marks[3]
        for _ in range(5): x4=mid(x4-ev(poly,x4)/ev(dv,x4))
        rad=R('1e-125')
        # uniform scalar interval Newton
        B=blow(x4,rad); m=x4-ev(poly,x4)/ev(dv,B);assert m.inside(B)
        x=list(x)+[m];S.stage(12,m,p23.E_(m),mark=True)
        rows=[S.row(11,[R(int(i==j)) for j in range(12)]) for i in range(12)]
        print('fourth mark',m.str(18),'certified radius',small(m.rad()),'max coefficient radius',small(biggest([q.rad() for r in S.A+rows for q in r])))
        pickle.dump([[[ad.dumpx(z) for z in r] for r in M] for M in (S.A,rows,[x])],open(here/'predictor25.pkl','wb'))
    assert chart.cursor==len(chart.decisions) or finish
    chart.cursor=None
    return eq
f=evaluate([],True); print('initial residuals',[small(abs(a)) for a in f],flush=True)
_,df=jac(evaluate,init);idx=cols(df)
print('active parameters',list(map(int,idx)),flush=True)
def expand(z):
    w=init[:]
    for i,a in zip(idx,z):w[i]=a
    return w
fun=lambda z:evaluate(expand(z))
w=newton(fun,[init[i] for i in idx],5)
box=krawczyk(fun,w,'1e-185')
(here/'coordinates25.json').write_text(json.dumps(dict(active=list(map(int,idx)),coordinates=[ad.dumpx(t) for t in expand(box)]),indent=2))
evaluate(expand(box),finish=True)
