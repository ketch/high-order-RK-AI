"""Moment equations for the archived tight dense predictors."""
from common import *

work=Path(sys.argv[1]); name=sys.argv[2]; mode=sys.argv[3]
p=34 if name=='k17T1' else 33
data_path=work/(name+'.json') if name=='k15_recovered' else root/f'realization/explicit{p}/data/{name}.json'
D=json.loads(data_path.read_text())
K,q=D['K'],D['q']
st=D['stages']; count=D['w']-1; setprec(1440)
def evrow(x,k):return pows(x,k)
def irow(x,k):return nJ(evrow(x,k+1))
def mix(rows,w):return [dot(w,list(col)) for col in zip(*rows)]
def add(u,v):return [a+b for a,b in zip(u,v)]
def full(rows,t):
    M=list(map(list,zip(*rows))); piv=pick(M,len(rows))
    return solve1([M[i] for i in piv],[t[i] for i in piv])
def base(j):
    return [evrow(R(0),j),evrow(R(1),j)]+[[R(Fraction(1,i+b+1)) for i in range(j+1)] for b in range(q-j)]
plan_file=work/(name+'-chart.json')
plan=json.loads(plan_file.read_text()) if plan_file.exists() else {}
cache={(tuple(key) if isinstance(key,list) else key):v for key,v in plan.get('minors',[])}
def fit(rows,targets,key):
    n=len(rows); M=list(map(list,zip(*rows)))
    if key not in cache:cache[key]=pick(M,n)
    piv=cache[key]; rest=[i for i in range(len(M)) if i not in piv]
    w=solve([M[i] for i in piv],[[t[i] for t in targets] for i in piv])
    weights=list(map(list,zip(*w)))
    return [[dot(M[i],a)-t[i] for i in rest] for a,t in zip(weights,targets)],rest
def annihilator(rows):
    M=list(zip(*rows)); piv=pick(M,len(rows))
    free=[i for i in range(len(M)) if i not in piv]
    w=solve([[r[i] for i in piv] for r in rows],[[-r[i] for i in free] for r in rows])
    out=[]
    for j,k in enumerate(free):
        u=[R(int(i==k)) for i in range(len(M))]
        for a,row in zip(piv,w):u[a]=row[j]
        out.append(u)
    return out
def available(prev,j):
    return base(j)+[f[:j+1] for o,y,f in prev if o>=j]
initial=[R(v) for v in D['marks'][:count+1]]
refs=[]; gauges={}; gauge_decimals={}
for k,(o,y,f) in enumerate(st):
    r=list(map(R,f)); y=R(y)
    if k<len(st)-count:initial += [y]+r
    else:
        m=len(st)-k
        opts=[g for x in initial[:m-1] for g in (irow(x,o),evrow(x,o))]
        old=available(refs,o)
        coeff=full(old+[irow(initial[m-1],o)]+opts,r)
        strings=plan.get('gauges',{}).get(str(k),[mid(z).str(145,False) for z in coeff[:len(old)+1]])
        gauges[k]=list(map(R,strings)); gauge_decimals[str(k)]=strings
        chk(gauges[k][-1])
        if m>1:initial.append(y)
        initial.extend(coeff[len(old)+1:])
    refs.append((o,y,r))
def system(v,stages=False,verify=False):
    marks=v[:count+1]; prev=[]; eq=[]; pos=count+1
    for k,(o,_,_) in enumerate(st):
        lower=available(prev,o-1); m=len(st)-k
        if m>count:
            y=v[pos]; f=v[pos+1:pos+o+2];pos+=o+2
            (rj,rt),rest=fit(lower,[nJ(f),ns(f,y)],('free',k))
            smaller=available(prev,o-2); deficit=o-1-len(smaller)
            drop=('drop',k)
            if deficit>0:
                if drop not in cache or verify:
                    u=annihilator(smaller)
                    mat=[[J(a)[i] for a in u] for i in rest]
                    if drop not in cache:cache[drop]=pick(mat,deficit)
                    sq=[mat[i] for i in cache[drop]]
                    solve1(sq,[R(1)]*len(sq))
                rt=[x for i,x in enumerate(rt) if i not in cache[drop]]
            eq+=rj+rt
        else:
            if m==1:y=marks[0]
            else:y=v[pos];pos+=1
            opts=[g for x in marks[:m-1] for g in (irow(x,o),evrow(x,o))]
            weights=v[pos:pos+len(opts)];pos+=len(opts)
            g=gauges[k]
            f0=[a*g[-1] for a in irow(marks[m-1],o)]
            if opts:f0=add(f0,mix(opts,weights))
            (rj,rt),rest=fit(lower,[nJ(f0),ns(f0,y)],('top',k))
            eq+=rj+(rt if m>1 else [])
            f=add(mix(available(prev,o),g[:-1]),f0)
        prev.append((o,y,f))
    assert pos==len(v)
    # The first count integral predecessors follow by triangular substitution.
    pool=available(prev,K)+[evrow(x,K) for x in marks[:count]]
    (last,),rest=fit(pool,[irow(marks[count],K)],'last')
    assert len(last)==1
    if stages:
        assert verify
        full(pool+[evrow(marks[count],K)],[R(1)]*(K+1))
        return dict(stages=[[o,enc(y),[enc(t) for t in f]] for o,y,f in prev],
                    marks4=[enc(x) for x in marks[:count]],last=enc(marks[count]))
    return eq+last
path=work/(name+'-box.json')
print(name,'initial residual',small(biggest(system(initial))),flush=True)
if not plan:
    plan_file.write_text(json.dumps(dict(gauges=gauge_decimals,minors=list(cache.items()))))
if mode=='output':
    v=isolate(system,initial,'read',path)
    out=system(v,stages=True,verify=True)
    (work/(name+'-moments.json')).write_text(json.dumps(out))
else:isolate(system,initial,mode,path,wide_qr=(name=="k15_recovered"))
