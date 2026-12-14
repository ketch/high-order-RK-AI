from shapes import *
from algebra import value,at_a,horner
from fiber import scale_test
from functools import reduce

def samples(curve, p, max_examples=80):
    # For a vertical curve factor we look at more than just the small a values.
    fixed=curve.deg()[1]==0
    count=0
    for A in range(p):
        v=at_a(curve,A,p)
        for B in range(p):
            if horner(v,B,p):continue
            yield A,B
            count+=1
            if count>=max_examples:return
        if not fixed and A>=80:return

def generic_chart(curve,h,q,rc,pairs,state,flag,tag,exception=None):
    on=lambda f:not pol(f).rem(curve)
    if any(on(f) for f in [rc,*([] if exception else in_state(state))]):return 'inadmissible'
    Bs=[(m,n) for m,n in pairs if not on(n)]
    if not Bs:
        if any(not on(u) for u,n in pairs):return 'inconsistent-linear'
        if on(h[0]) and on(q[0]):return 'all-linear-terms-zero'
        if flag=='F4':return 'Euler'
        return 'free'
    m,n=Bs[0]
    if any(not on(m2*n-n2*m) for m2,n2 in pairs):return 'isolated-linear'
    f,_=prim(combine(h,q,n,-m))
    if on(f[0]) or on(f[-1]):return 'inadmissible-shape'
    if not on(tail_test(f,q)):return 'isolated-tail'
    for p in (1009,1013,1019,1021):
        for A,B in samples(curve,p):
            if not value(n,A,B,p) or not value(rc,A,B,p):continue
            if not exception and any(not value(v,A,B,p) for v in in_state(state)):continue
            res=scale_test([value(v,A,B,p) for v in f],p)
            if res==(True,True):
                scale_test([value(v,A,B,p) for v in f],p,report=True)
                return f'scale witness {p} {A} {B}' 
    raise AssertionError(('scale witness missing',state,flag,tag))

def ordinary(state,flag):
    h,q,rc,pairs,data=regular(state,flag)
    m,n,f,rels=data
    curves=prim(rels)[1].factors()+n.factors()
    by_text={str(v):v for v in curves}
    for j,curve in enumerate(by_text.values()):
        ans=generic_chart(curve,h,q,rc,pairs,state,flag,j)
        if ans=='free':
            from free_curve import verify
            assert (state,flag,curve.deg())==('IIb','F2',(3,3))
            verify(curve,h,q)
        print('[X]',state,flag,j,curve.deg(),ans,flush=True)
if __name__=='__main__':
    for state in ('Ia','Ib','IIa','IIb'):
        for flag in ('F4','F2'):ordinary(state,flag)
