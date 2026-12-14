"""Optional search for prime-field controls on the exported one-end charts."""
from shapes import *
from exceptional import charts
from algebra import horner,at_a
from fiber import rank,cols,compact,K
from itertools import product
import json
from pathlib import Path

def seeds():
    return [(s,None,None) for s in ('Ia','Ib','IIa','IIb')]+[('IIb',e,L) for L,e in charts()]

def scan(state,exc,L,flag,p,needed):
    h,q,rc,eq,_=regular(state,flag,exc)
    first=[rc]+([] if exc else in_state(state))
    eqs=[z for v in eq for z in v]
    for A in range(p):
        if L and horner(at_a(L,A,p),0,p): continue
        vs=lambda arr:[at_a(pol(z),A,p) for z in arr]
        opens,H,Q,lines=map(vs,(first,h,q,eqs))
        for B in range(p):
            ev=lambda arr:[horner(s,B,p) for s in arr]
            if not all(ev(opens)):continue
            hv,qv,coeff=map(ev,(H,Q,lines))
            if not any(qv):continue
            u,v=coeff[::2],coeff[1::2]
            if any(v):
                i=next(i for i,t in enumerate(v) if t)
                roots=[-u[i]*pow(v[i],-1,p)%p]
            else:roots=range(p)
            for l in roots:
                if any((x+l*y)%p for x,y in zip(u,v)):continue
                f=[(x+l*y)%p for x,y in zip(hv,qv)]
                if not f[0] or not f[-1]:continue
                rows=cols(f,p); ck=compact(rows,p)
                if not ck:continue
                normal,pi=ck
                if sum(x*y for x,y in zip(normal,cols(qv,p)[-1]))%p:continue
                F=[x*y%p for x,y in zip(K,normal)]
                for c in range(1,p):
                    if horner(F,c,p):continue
                    d=horner([j*F[j] for j in range(1,7)],c,p)
                    if 2 in needed:
                        yield 2,A,B,l,c,0,d==0
                    if 3 not in needed:continue
                    M=[[r[i] for r in rows]+[K[i]*pow(c,i,p)%p] for i in pi]
                    E=[row[-1] for row in rank(M,p)[1]]
                    for w in range(2,p):
                        z=w*pow(c,-1,p)%p
                        if (E[0]+E[1]*z+E[2]*z*z)%p:continue
                        # All four are independent when w!=0 and rank(Q)=6.
                        yield 3,A,B,l,c,w,(E[3]+E[4]*z)%p==0

def search():
    witness={}
    for idx,(st,exc,L) in enumerate(seeds()):
        for flag in ('F2','F4'):
            found={}
            for p in (17,19,23,29,31,37,41,43,47):
                needed={n for n in (2,3) if n not in found or not found[n][-1]}
                if not needed:break
                for n,A,B,l,c,w,full in scan(st,exc,L,flag,p,needed):
                    if n not in found or (full and not found[n][-1]):
                        found[n]=(p,A,B,l,c,w,full)
                    if all(n in found and found[n][-1] for n in (2,3)):break
            print(idx,flag,found,flush=True)
            for n,v in found.items():witness[f'{n}/{idx}/{flag}']=v
    Path('sample_points.json').write_text(json.dumps(witness,sort_keys=True,indent=1)+'\n')
if __name__=='__main__':search()
