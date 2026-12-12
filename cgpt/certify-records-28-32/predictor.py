"""Certify the nonlinear dense predictors on a rational slice of the stage equations."""
from pathlib import Path
import sys
import json
import importlib.util
root = Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'cgpt/exact33-34'))
from common import *
work=Path(sys.argv[1]); p=int(sys.argv[2]); mode=sys.argv[3]
spec=importlib.util.spec_from_file_location('dense',root/'cgpt/certify-28-30/predict.py')
dense=importlib.util.module_from_spec(spec); spec.loader.exec_module(dense)
setprec(1440)
if p==28:
    name='k12_W4a4'
    data=root/f'realization/moderate/explicit12/data/{name}.json'
    mat,weight,prof=json.loads((root/'cgpt/certify-26-27/seed27.json').read_text())
    def cv(t):return R(0) if t==[0,0] else dyadic(*t,1600)
    A=[[cv(t) for t in row[:i]] for i,row in enumerate(mat)]
    b=list(map(cv,weight[0])); ts=[list(map(cv,t)) for t in prof]
    dead=set(range(1,7))
elif p==31:
    name='k14_E1'
    data=root/f'realization/moderate/explicit7/data/{name}.json'
    mat=json.loads((root/'realization/certify28/data/pred28_exact.json').read_text())['A']
    A=[list(map(dec,r)) for r in mat[:31]]
    b=list(map(dec,mat[31]))
    dead={1,2,3,4,5,6,7,10}
    c=[sum(r,R(0)) for r in A]
    # Order-seven chain-ending stage defects. The seed proof bounds their
    # joint dimension on the live coordinates by two.
    candidates=[]
    for k in range(2,8):
        u=[dot(row,[x**(k-1) for x in c[:i]])-c[i]**k/k for i,row in enumerate(A)]
        for j in range(7-k):
            u=[dot(row,u[:i]) for i,row in enumerate(A)]
        candidates.append(u)
    live=[i for i in range(31) if i not in dead]
    M=[[u[i] for i in live] for u in candidates]
    chosen=pick(M,2); ts=[candidates[i] for i in chosen]
    cols=pick([list(pair) for pair in zip(*(M[i] for i in chosen))],2)
    i,j=[live[k] for k in cols]; chk(ts[0][i]*ts[1][j]-ts[0][j]*ts[1][i])
else:raise ValueError(p)
for k in dead:
    assert b[k].has0()
    b[k]=R(0)
D=json.loads(data.read_text()); K=D['K'];q=D['q'];n=len(b)
live=[i for i in range(n) if i not in dead]
c=[sum(r,R(0)) for r in A]
profile=[[c[i],b[i],ts[0][i],ts[1][i]] for i in live]
dense.profile=[[mid(t) for t in r] for r in profile]
dense.data=D;dense.q=q;dense.K=K;dense.count=D['w']-1
dense.st=[(o,R(y),list(map(R,f))) for o,y,f in D['stages']]
dense.marks=list(map(R,D['marks']))
F=dense.system
F([],first=True)
chart=work/f'pred{p}-chart.json'
if chart.exists():
    recorded_chart=json.loads(chart.read_text())
    dense.pivots[:]=recorded_chart['pivots']
    dense.gauges[:]=[([R(t) for t in v],j,R(z)) for v,j,z in recorded_chart['free']]+[
        [R(t) for t in row] for row in recorded_chart['top']]
else:
    free=dense.gauges[:-dense.count];top=dense.gauges[-dense.count:]
    def rational_gauge(t):
        # dense.fix creates a 105-significant-digit decimal rational.
        return mid(t).str(105,False)
    chart.write_text(json.dumps(dict(pivots=dense.pivots,
        free=[([rational_gauge(t) for t in v],j,rational_gauge(z)) for v,j,z in free],
        top=[[rational_gauge(t) for t in row] for row in top])))
init=dense.initial
path=work/f'pred{p}-box.json'
def set_inputs():dense.profile=profile
if mode!='output':
    isolate(F,init,mode,path,noise=set_inputs,radius='1e-210',slice_bits=1440)
    sys.exit()
v=isolate(F,init,'read',path);set_inputs()
moments=[];res=F(v,record=moments)
assert all(t.has0() for t in res)
# The moment formulas use only the sliced coordinates. Centered evaluation
# avoids repeated dependency on the same coordinate in successive stages.
def recorded(values):
    result=[]
    F(values,record=result)
    return result
center=[mid(t) for t in v]
nom=recorded(center)
_,der=jac(recorded,v)
moments=[u+dot(row,[x-y for x,y in zip(v,center)]) for u,row in zip(nom,der)]
# The free-stage node occurs literally in the coordinate vector. Identify
# its position from the stored initial value and assert uniqueness.
def position(t):
    hits=[i for i,x in enumerate(init[:-2*dense.count]) if real(x)==real(t)]
    assert len(hits)==1
    return hits[0]
cnt=dense.count
nodes=[v[position(y)] for o,y,f in dense.st[:-cnt]]+v[-cnt:]
marks=list(v[-2*cnt:-cnt]); A.append(b); c.append(R(1))
rows=[(99,pows(R(0),q),dense.unit(0,n+1)),(q,pows(R(1),q),dense.unit(n,n+1))]
for k in range(q):
    rows.append((q-1-k,[R(Fraction(1,j+k+1)) for j in range(q-k)],
                 [w*x**k for w,x in zip(b,c)]+[R(0)]))
def combo(j,t):
    avail=[(f[:j+1],r) for o,f,r in rows if o>=j]
    M=list(zip(*(f for f,r in avail))); ids=pick(M,len(avail))
    a=solve1([M[i] for i in ids],[t[i] for i in ids])
    assert all((dot(row,a)-u).has0() for row,u in zip(M,t))
    return [dot(a,[r[i] if i<len(r) else R(0) for _,r in avail]) for i in range(len(A))]
def add(o,x,f,mark=False):
    g=combo(o-1,nJ(f)); m=[R(0)]*len(A);z=R(1)
    if not mark:
        h=combo(o-1,ns(f,x))
        assert all(h[i].is0() for i in dead)
        m=[v/(x-y) for v,y in zip(h,c)];z=f[0]+sum(m,R(0));chk(z)
    row=[(g[i]+dot(m[i+1:],[r[i] for r in A[i+1:]]))/z for i in range(len(A))]
    assert (sum(row,R(0))-x).has0()
    A.append(row);c.append(x);rows.append((o,f,[-v for v in m]+[z]))
for (o,_,_),x in zip(dense.st,nodes):
    f,moments=moments[:o+1],moments[o+1:];add(o,x,f)
assert not moments
idx=[0,n]
for x in marks:
    idx.append(len(A));add(K+1,x,pows(x,K+1),True)
pool=[f[:K+1] for o,f,_ in rows if o>=K]
dense.pivots=[];dense.cursor=0
u,=dense.ker(pool);Ju=J(u)
center=mid(dense.marks[cnt])
for _ in range(4):center=mid(center-ev(Ju,center)/ev(u,center))
box=blow(center,R('1e-80'));x=center-ev(Ju,center)/ev(u,box);assert x.inside(box)
marks.append(x);idx.append(len(A));add(K+1,x,pows(x,K+1),True)
B=[combo(K,dense.unit(i,K+1)) for i in range(K+1)]
assert len(A)=={28:41,31:54}[p]
(work/f'pred{p}-predictor.json').write_text(json.dumps(dict(K=K,A=[list(map(enc,r)) for r in A], B=[list(map(enc,r)) for r in B],mark_stages=idx,ratios=list(map(enc,marks)))))
print('Predictor',p,'stages',len(A),'mark radius',small(biggest([x.rad() for x in marks])),'tableau radius',small(biggest([x.rad() for row in A for x in row])))
