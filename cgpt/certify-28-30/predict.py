"""Validate the dense-extension equations in monomial coordinates."""
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from scipy.linalg import qr

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "realization/checks/orders20_23_exact"))
from ballc import R, chk, dot, solve1, solve, mid, blow, jac, newton, krawczyk, small, biggest, ev, J

def tracked(path):
    subprocess.run(["git","ls-files","--error-unmatch",path],cwd=root,check=True,stdout=subprocess.DEVNULL)
    return (root/path).read_text()

shared=len(sys.argv)>1 and sys.argv[1]=="29"
data=json.loads(tracked("realization/moderate/explicit5/data/k13_A1.json" if shared else "realization/moderate/explicit12/data/k12_W4a4.json"))
count=data["w"]-1
profile=[list(map(R,line.split())) for line in tracked("realization/moderate/explicit4/data/pr_s31_p16_first.txt" if shared else "realization/moderate/explicit4/data/pr_s25_p14_minerr.txt").splitlines() if line.strip()]
if shared:
    profile=[r[:2] for r in profile]
    # Coefficientwise comparison theorem from the checked order-16 seed.
    seed=tracked("realization/one_more/order16_31/methods/s31_p16_first.txt")
    cc=[R(0) for _ in range(31)]
    bb=cc[:];rr=cc[:]
    for line in seed.splitlines():
        col=line.split()
        if not col or col[0] not in ("a","b"):continue
        i=int(col[1])-1;v=R(col[-1])
        if col[0]=="a":
            cc[i]=cc[i]+v;rr[i]=rr[i]+abs(v)
        else:bb[i]=v
    live=[i for i in range(31) if i+1 not in (2,3,4,5,6,7,8,11)]
    assert len(live)==len(profile)
    for i,(c,b) in zip(live,profile):
        assert abs(cc[i]-c)+(31+rr[i])*R("2.81e-49")<R("1e-32")
        assert abs(bb[i]-b)+(1+abs(bb[i]))*R("2.81e-49")<R("1e-32")
    print("order-16 seed comparison covers all live nodes and weights")

st=[(h,R(y),list(map(R,f))) for h,y,f in data["stages"]]
marks=list(map(R,data["marks"]))
K=data["K"]
q=data["q"]
from ballc import solve as rawsolve
def solve(M,B):
    n=len(M)
    Y=rawsolve([[mid(z) for z in r] for r in M],[unit(i,n) for i in range(n)])
    Y=[[mid(z) for z in r] for r in Y]
    prod=lambda T:[[dot(r,c) for c in zip(*T)] for r in Y]
    return rawsolve(prod(M),prod(B))
def solve1(M,b):return [r[0] for r in solve(M,[[z] for z in b])]
def scalar(x): return float(mid(x).str(16,False))
pivots=[]
cursor=0
def columns(B):
    global cursor
    if cursor==len(pivots):
        M=np.array([[scalar(z) for z in r] for r in B])
        pivots.append(list(map(int,qr(M,pivoting=True,mode="economic")[2][:len(B)])))
    s=pivots[cursor]
    cursor+=1
    return s
def fit(B,t):
    s=columns(B)
    return solve1([[r[i] for r in B] for i in s],[t[i] for i in s])
def mix(B,w):
    return [dot(a,w) for a in zip(*B)]
def ker(B):
    s=columns(B)
    t=[i for i in range(len(B[0])) if i not in s]
    if not t:
        solve1([[r[i] for i in s] for r in B],[R(0)]*len(B))
        return []
    a=solve([[r[i] for i in s] for r in B],[[-r[i] for i in t] for r in B])
    return [[R(int(j==i)) if j in t else a[s.index(j)][k] for j in range(len(B[0]))] for k,i in enumerate(t)]
def E(x,h): return [x**i for i in range(h+1)]
def I(x,h): return [x**(i+1)/(i+1) for i in range(h+1)]
def unit(i,n): return [R(int(i==j)) for j in range(n)]
def fix(x): return R(mid(x).str(105,False))
initial=[]
gauges=[]
def system(v,first=False,uncertain=False,finish=False,lift=None,record=None):
    global cursor
    cursor=0
    prof=[[blow(x,R("1e-32" if shared else "1e-72")) if uncertain and not x.is0() else x for x in line] for line in profile]
    c,b,*ts=map(list,zip(*prof)); n=len(c)
    c.append(R(1))
    ts=[t+[R(0)] for t in ts]
    rows=[(99,E(R(0),q),unit(0,n+1)),(q,E(R(1),q),unit(n,n+1))]
    for k in range(q):
        rows.append((q-1-k,[R(1)/(j+k+1) for j in range(q+1)],[w*x**k for x,w in zip(c,b)]+[R(0)]))
    x=marks[:count] if first else v[-2*count:-count]
    ylast=[s[1] for s in st[-count:]] if first else v[-count:]
    ptr=0;eq=[];links=[];offset=0
    def available(h):return [(f[:h+1],r) for o,f,r in rows if o>=h]
    for k,(h,yref,ref) in enumerate(st):
        old=[f for f,r in available(h)]
        lower=available(h-1); U=ker([f for f,r in lower])
        free=k<len(st)-count
        y=(yref if first else v[ptr]) if free else ylast[k-(len(st)-count)]
        if shared and k==len(st)-1:y=x[0]
        constraints=[p for u in U for p in (J(u),[a-y*b for a,b in zip([R(0)]+u,u+[R(0)])])]
        if free:
            B=ker(constraints+[unit(i,h+1) for i in columns(old)])
            if first:
                a=fit(old+B,ref); t=max(range(len(B)),key=lambda j:abs(scalar(a[len(old)+j])))
                gauges.append(([fix(z) for z in a[:len(old)]],t,fix(a[len(old)+t])))
                initial.extend([y]+[fix(z) for j,z in enumerate(a[len(old):]) if j!=t])
            else:
                # fit at the center uses one pivot decision
                columns(old+B)
            pre,t,s=gauges[k]; chk(s)
            a=list((initial if first else v)[ptr+1:ptr+len(B)]);a.insert(t,s)
            f=mix(old+B,pre+a);ptr+=len(B)
        else:
            j=len(st)-1-k; top=I(x[j],h)
            B=[f for z in x[:j] for f in (I(z,h),E(z,h))]
            if shared and j==0:
                constraints=constraints[::2]
            elif not shared:assert len(B)==len(constraints)
            if B:
                M=[[dot(a,p) for a in B] for p in constraints]
                ids=columns(list(zip(*M))) if shared else range(len(M))
                w=solve1([M[i] for i in ids],[-dot(top,constraints[i]) for i in ids])
                top=mix([top]+B,[R(1)]+w)
            if shared:
                sel=ids if B else []
                eq.extend(dot(top,p) for i,p in enumerate(constraints) if i not in sel)
            if first:gauges.append(list(map(fix,fit(old+[top],ref))))
            else:columns(old+[top])
            chk(gauges[k][-1]);f=mix(old+[top],gauges[k])
        if k < len(st):
            if record is not None:record.extend(f)
            if lift is not None:
                fixed=lift[offset:offset+h+1];offset+=h+1
                links.extend(a-b for a,b in zip(f,fixed))
                f=fixed
        w=fit([a for a,r in lower],[f[i+1]-y*f[i] for i in range(h)])
        m=[dot([r[i] if i<len(r) else R(0) for _,r in lower],w)/(y-ci) for i,ci in enumerate(c)]
        z=f[0]+sum(m,R(0));chk(z)
        for t in ts:t.append(dot(m,t)/z)
        r=[-a for a in m]+[z]
        if h==K and not shared:
            eq += [dot(r,[a*b for a,b in zip(t,u)]) for i,t in enumerate(ts) for u in ts[i:]]
        rows.append((h,f,r));c.append(y)
    if first:initial.extend(x+ylast)
    if finish:
        B=[f for f,r in available(K)]+[E(z,K) for z in x]
        u,=ker(B);poly=J(u)
        results=[]
        for target in marks[count:]:
            rad=R("1e-18"); box=blow(target,rad)
            image=target-ev(poly,target)/ev(u,box)

            assert image.inside(box)
            results.append(image)
            print("simple last mark",image.str(30),"radius",small(image.rad()),flush=True)
        if shared:
            from pathlib import Path
            import os
            selector=os.environ.get("RK_TAIL")
            if selector:
                correction=json.loads(tracked("realization/moderate/explicit12/data/"+selector+"_1.json"))
                dst=list(map(R,correction["marks"]))
                candidates=[x+ [g] for g in results]
                assert any(all((a*dst[0]).inside(blow(b,R("1e-100"))) for a,b in zip(m,dst[1:])) for m in candidates)
                print("scaled marks enclosed at radius 1e-100 for",selector)

        print("residual equations",len(eq),"parameters",ptr+2*count,flush=True)
    return eq+links

if __name__=="__main__":
    f=system([],first=True)
    print("starting residual",small(biggest(f)),flush=True)
    _,D=jac(system,initial)
    a=qr(np.array([[scalar(z) for z in r] for r in D]),pivoting=True,mode="economic")[2][:len(f)]
    a=list(map(int,a))
    def expand(w):
        full=initial[:]
        for i,z in zip(a,w):full[i]=z
        return full
    print("active columns (zero based)",a,flush=True)
    center=newton(lambda w:system(expand(w)),[initial[i] for i in a],4)
    aux=[]
    system(expand(center),record=aux)
    n=len(center)
    def lifted(v): return system(expand(v[:n]),uncertain=True,lift=v[n:])
    start=center+[mid(z) for z in aux]
    box=krawczyk(lifted,start,"1e-85" if shared else "1e-54")
    system(expand(box[:n]),uncertain=True,finish=True,lift=box[n:])
