"""Fit the first four fibre traces. Verify the resulting residue points separately."""
from pathlib import Path
import argparse
import interpolation as ip
from eigenlines import ar,read,deg,coefficients
import numpy as np
import json
from lift import verify

def gcd(f,g):return ar.E(ar.op(b'g',f.p,g.p))
def exact(f,g):return ar.E(ar.op(b'/',f.p,g.p))

def fit(rows,p,save,margin=48):
    ip.prime=p;ar.init(p)
    x=rows[0]
    assert len(set(x))==len(x) and max(x)<p and rows.shape[0]==9 and len(x)>margin+8
    n=(len(x)-margin)//2*2
    pairs=[]
    for tag,y in zip(['1','X','D','c'],rows[1:5]):
        ans=ip.fit(x,y,n)
        if not ans:raise ValueError('insufficient samples for '+tag+' at '+str(n))
        f,g=map(read,ans)
        assert deg(gcd(f,g))==0
        print(tag,'degree numerator',deg(f),'denominator',deg(g),'matched',len(x),flush=True)
        pairs.append((f,g))
    h=pairs[0][1]
    simple=ar.E(ar.layer(h.p,1))
    print('simple part',deg(simple),flush=True)
    common=simple
    for _,g in pairs[1:]:common=gcd(common,ar.E(ar.layer(g.p,1)))
    print('shared simple part',deg(common),flush=True)
    assert deg(common)>0
    ar.set_ring(common)
    def residue(pair):
        f,g=pair
        return ar.reduced(f)/ar.reduced(exact(g,common))
    coord=[residue(pair)/residue(pairs[0]) for pair in pairs[1:]]
    out=dict(p=p,modulus=coefficients(common),base=[coefficients(z) for z in coord],
             other=coefficients(exact(h,common)),numerator=coefficients(pairs[0][0]))
    save.write_text(json.dumps(out)+'\n')
    return out

def replay(out):
    ar.init(out['p'])
    h=read(out['modulus'])
    print('checking proposed layer',deg(h),flush=True)
    results=verify(h,[read(v) for v in out['base']])
    assert sum(r[0] for r in results)==deg(h)
    print(results,flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('out',type=Path)
    ap.add_argument('samples',nargs='*',type=Path)
    ap.add_argument('--prime',type=int,default=1000003)
    ap.add_argument('--fit-only',action='store_true')
    args=ap.parse_args()
    if args.samples:out=fit(ip.read(args.samples),args.prime,args.out)
    else:out=json.loads(args.out.read_text())
    if not args.fit_only:replay(out)
