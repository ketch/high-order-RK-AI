"""Local monomial coordinates of the dense order thirteen predictor."""
import linear as chart
from linear import R,Fr,ker,cut,tr,mix,cols,pad,J,sh,ap,dot,solve1,small,biggest,chk,mid,here,root,jac,newton,krawczyk,ad,rank
import json,sys,pickle
import p23
from ballc import dyadic,pows
am,bm,tm=json.loads((here/'seed27.json').read_text())
cv=lambda t: R(0) if t==[0,0] else dyadic(*t,1600)
seed=([[cv(t) for t in r[:i]] for i,r in enumerate(am)],[cv(t) for t in bm[0]])
profiles=[[cv(t) for t in row]+[R(0)] for row in tm]
class Predictor(p23.Sys):
    def __init__(self):
        A,b=seed
        self.A=[list(row) for row in A]+[list(b)]; c=[sum(row,R(0)) for row in A]
        self.c=c+[R(1)]; self.dead=[t.is0() for t in b]
        assert [i for i,t in enumerate(self.dead) if t]==list(range(1,7))
        unit=lambda i:[R(int(i==j)) for j in range(26)]
        self.rows=[(99,p23.E_(R(0)),unit(0)),(14,p23.E_(R(1)),unit(25))]
        self.rows += [(13-k,[R(Fr(1,i+k+1)) for i in range(14)],[x*y**k for x,y in zip(b,c)]+[R(0)]) for k in range(14)]
src=json.loads((root/'realization/moderate/explicit7/data/k12_B1.json').read_text())
st=[(o,R(y),list(map(R,f))) for o,y,f in src['stages']]
marks=list(map(R,src['marks']))
def source_rows(S,H): return [f[:H+1] for o,f,r in S.rows if o>=H]
seed_ker={h:ker(source_rows(Predictor(),h)) for h in range(8,13)}
def fit(B,f):
    ix=chart.pivot_columns(B)
    return solve1([[v[i] for v in B] for i in ix],[f[i] for i in ix])
def fixed(x): return R(mid(x).str(135,False))
gauges=[]
init=[]
def evaluate(v,first=False,finish=False):
    chart.cursor=0
    S=Predictor()
    U={h:b[:] for h,b in seed_ker.items()}; ts,ss=[v[:] for v in profiles]; eq=[]
    x=marks[:4] if first else v[-8:-4]
    lasty=[s[1] for s in st[-4:]] if first else v[-4:]
    ptr=0
    for k,(h,y0,ref) in enumerate(st):
        y=(y0 if first else v[ptr]) if k<7 else lasty[k-7]
        old=source_rows(S,h); lo=U[h-1]
        cond=[pad(p,h+1) for q in lo for p in (J(q),sh(q,y))]
        if k<7:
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
            I=p23.I_(x[j])[:13]
            B=[row[:13] for m in x[:j] for row in [p23.I_(m),p23.E_(m)]]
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
        if h==12: eq.extend(dot(r,[a*b for a,b in zip(v,w)]) for v,w in [(ts,ts),(ts,ss),(ss,ss)])
        for j in U:
            if j<=h and U[j]: U[j]=cut(U[j],[f])
    if first:init.extend(x+lasty)
    assert ptr==14 and len(eq)==12
    if finish:
        for m in x:
            S.stage(13,m,p23.E_(m),mark=True);U[12]=cut(U[12],[p23.E_(m)])
        assert len(U[12])==1
        poly=J(U[12][0]); dv=U[12][0]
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
        x5=marks[4]
        for _ in range(5): x5=mid(x5-ev(poly,x5)/ev(dv,x5))
        rad=R('1e-125')
        # uniform scalar interval Newton
        B=blow(x5,rad); m=x5-ev(poly,x5)/ev(dv,B);assert m.inside(B)
        x=list(x)+[m];S.stage(13,m,p23.E_(m),mark=True)
        rows=[S.row(12,[R(int(i==j)) for j in range(13)]) for i in range(13)]
        print('fifth mark',m.str(18),'certified radius',small(m.rad()),'max coefficient radius',small(biggest([q.rad() for r in S.A+rows for q in r])))
        pickle.dump([[[ad.dumpx(z) for z in r] for r in M] for M in (S.A,rows,[x])],open(here/'predictor27.pkl','wb'))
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
box=krawczyk(fun,w,'1e-200')
(here/'coordinates27.json').write_text(json.dumps(dict(active=list(map(int,idx)),coordinates=[ad.dumpx(t) for t in expand(box)]),indent=2))
evaluate(expand(box),finish=True)
