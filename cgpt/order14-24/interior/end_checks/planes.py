"""Separate dominant opening curves from exceptional vertical slices over Q."""
from slices import *
from shapes import prim
from algebra import at_a
from fixed import projection

def partition(state,flag):
    h,q,rc,pairs,data=regular(state,flag)
    m,n,default,rels=data
    residual,gcd=prim(rels)
    assert gcd
    curves={str(v):v for v in gcd.factors()+n.factors()}
    vertical={};families=[]
    def put(D):
        assert D and D.deg()[1]==0
        for factor in D.factors():
            if not any(not op.rem(factor) for op in in_state(state)+[rc]):
                vertical[str(factor)]=factor
    put(projection(residual))
    for C in curves.values():
        if C.deg()[1]==0:
            put(C);continue
        on=lambda z:not z.rem(C)
        if any(on(z) for z in in_state(state)+[rc]):continue
        possible=[(m,n) for m,n in pairs if not on(n)]
        if not possible:
            failed=[u for u,v in pairs if not on(u)]
            if failed:put(C.op(b'r',min(failed,key=lambda z:sum(z.deg()))))
            elif on(h[0]) and on(q[0]):pass
            elif flag=='F4':pass
            else:families.append(('free',C,h,q))
            continue
        m,n=min(possible,key=lambda z:sum(z[1].deg()))
        put(C.op(b'r',n))
        f,_=prim(combine(h,q,n,-m))
        if on(f[0]) or on(f[-1]):continue
        failed=[r for u,v in pairs if not on(r:=u*n-v*m)]
        if not failed:
            D=tail_test(f,q)
            if not on(D):failed=[D]
        if failed:put(C.op(b'r',min(failed,key=lambda z:sum(z.deg()))));continue
        families.append(('regular',C,f,[]))
    return list(vertical.values()),families

if __name__=='__main__':
    import sys
    for state in sys.argv[1:] or ['Ia','Ib','IIa','IIb']:
        for flag in ['F4','F2']:
            vs,fs=partition(state,flag)
            print(state,flag,'vertical',[(v.deg()[0],str(v)[:44]) for v in vs],
                  'curves',[(typ,c.deg()) for typ,c,_,_ in fs],flush=True)
