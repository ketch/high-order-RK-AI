"""Exact degree proof in K24(h) for r3 and tail, by polynomial identities at rational points."""
from time import monotonic
import json
from circuit_spec import HERE, C, OPS, part, profile
from fields12 import Base, Extension as E, setup, fmpq, fmpq_poly

def ev(co,x):
    v=co[-1]
    for a in reversed(co[:-1]):v=v*x+a
    return v

def fit_candidates(d,z,rho):
    from quartic_candidate import rational_fit
    evaluate=C.evaluator(['r3','tail'],E.coerce)
    data=[]
    for h in range(2,11):
        w=h*(d-h)/(1+rho*h)
        r,t=evaluate({'d':E(d),'z':z,'h':E(h)})
        assert r.b==0 and t.b==0
        data.append((w,r.a,t.a))
    return [rational_fit([(row[0],row[col]) for row in data[:2*degree+1]],degree)
            for col,degree in [(1,1),(2,4)]]

def degree_proof(ids,constants):
    # A register is a nonzero constant times a Laurent monomial in
    # polynomial atoms, or zero (None). Only degrees of atoms are needed.
    # Common positive AND negative powers factor out before each addition.
    mod=profile(ids); atoms={}; rows={}; zeros={}; r3=C.outputs['r3']
    def bounds(m):
        return [sum(atoms[k]*max(0,s*e) for k,e in m.items()) for s in (1,-1)]
    for i in ids:
        op,*args=C.nodes[i]
        if i in constants: row={} if constants[i]!=0 else None
        elif op=='input':row={i:1};atoms[i]=1
        else:
            a,b=[rows[k] for k in args]
            if op=='/':assert b is not None
            if op in ('*','/'):
                row=None if a is None or b is None else {k:a.get(k,0)+(1 if op=='*' else -1)*b.get(k,0) for k in a.keys()|b.keys()}
            elif a is None or b is None:row=b if a is None else a
            else:
                ks=a.keys()|b.keys()
                row={k:min(a.get(k,0),b.get(k,0)) for k in ks}
                deg=max(sum((m.get(k,0)-row[k])*atoms[k] for k in ks) for m in (a,b))
                if not mod[i][0]:
                    zeros[i]=deg;row=None  # separate exact identity test below
                elif deg:row[i]=1;atoms[i]=deg
        if row is not None:row={k:e for k,e in row.items() if e}
        assert (row is None)==(not mod[i][0]),i
        if i==r3:
            n,m=bounds(row)
            rbound=max(n+2,m+2)
            row={-1:1,-2:-1};atoms[-1]=atoms[-2]=2
        rows[i]=row
    n,m=bounds(rows[C.outputs['tail']])
    fbound=max(n+8,m+8)
    return zeros,rbound,fbound,(n,m),{i for i,row in rows.items() if row is not None}

def certify():
    start=monotonic()
    d,z=setup(C);rho=C.evaluator(['rho'],Base.coerce)({'d':d})[0]
    raw=json.loads((HERE/"rational_fits.json").read_text())
    assert len(raw)==2 and all(len(pair)==2 and all(len(poly)==length for poly in pair) for length,pair in zip((2,5),raw))
    rfit,tfit=[[[Base(fmpq_poly([fmpq(q) for q in v])) for v in poly] for poly in pair] for pair in raw]
    ids=part(['r3','tail'])
    constants={};vars=[];hreg=None
    for i in ids:
        op,*args=C.nodes[i]
        if op=='const':constants[i]=E(args[0])
        elif op=='input':
            if args[0]=='h':hreg=i
            else:constants[i]={'d':E(d),'z':z}[args[0]]
        elif all(k in constants for k in args):constants[i]=OPS[op](*(constants[k] for k in args))
        else:vars.append((i,op,*args))
    zeros,rb,fb,raw,nonzero=degree_proof(ids,constants)
    print('Polynomial identity degree limits: r3',rb,'tail',fb,'raw tail bounds',raw,'additional zero identities',zeros,flush=True)
    end=max([rb,fb,*zeros.values()])
    rreg,treg=C.outputs['r3'],C.outputs['tail']
    cv=constants.copy()
    layers={}
    for j in range(end+1):
        tests=tuple(i for i,v in zeros.items() if j<=v)
        key=(j<=rb,j<=fb,tests)
        if key in layers:continue
        need=set(tests)
        if j<=rb:need.add(rreg)
        if j<=fb:need.add(treg)
        ops=[]
        for i,op,a,b in reversed(vars):
            if i not in need:continue
            if i==rreg and j>rb:continue
            if i in zeros and i not in tests:continue
            need.update((a,b))
            # Constant denominators can be inverted once.
            if op=='/' and b in constants:
                if ~b not in cv:cv[~b]=constants[b].inverse()
                b=~b;op='*'
            ops.append((i,OPS[op] if op!="/" else None,a,b))
        layers[key]=ops[::-1]
    zero=E(0);cv.update({i:zero for i in zeros})
    for j in range(end+1):
        if j%20==0:print("samples through",j-1,"time",round(monotonic()-start,2),flush=True)
        tests=tuple(i for i,v in zeros.items() if j<=v)
        h=2+j;w=h*(d-h)/(1+rho*h)
        r=ev(rfit[0],w)/ev(rfit[1],w)
        assert r!=0
        v=cv.copy();v[hreg]=E(h);v[rreg]=E(r)
        inverses={}
        for i,operation,a,b in layers[j<=rb,j<=fb,tests]:
            if operation is None:
                if b not in inverses:inverses[b]=v[b].inverse()
                v[i]=v[a]*inverses[b]
            else:v[i]=operation(v[a],v[b])
            if i in nonzero:assert v[i].a.v or v[i].b.v,(h,i,'a cancelled factor may vanish here')
        for i in tests:assert v[i]==0,(h,i)
        if j<=rb:assert v[rreg]==E(r)
        if j<=fb:assert ev(tfit[1],w)!=0 and v[treg]*E(ev(tfit[1],w))==E(ev(tfit[0],w)),h
    print('All identities passed at the requisite distinct rational points in K24.',end+1,'points at most.')
    print('tail = N(w)/D(w), w=h(d-h)/(1+rho*h), certifiably of degrees at most 8/8 in h.')
    n=tfit[0]
    out=[[str(q) for q in (v/n[-1]).v.coeffs()] for v in n]
    assert json.loads((HERE/'quartic.json').read_text())==out
    print('Saved monic quartic verified.')
if __name__=='__main__':certify()
