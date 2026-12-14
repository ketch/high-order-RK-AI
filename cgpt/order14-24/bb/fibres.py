"""Exact projections and fibres for B ends having a normalized bridge node zero."""
from zero import equations
from shape import *
from algebraic import Fibre
from exceptional import charts
from algebra import value, fibre_gcd
from orbits import places

def candidates(st,w):
    mat,eq,rc=equations(st,w)
    n=stage(st)[3];g=prim(eq)[1]
    assert g
    guard=rc*(a*(a-1) if st.startswith('II') else (a if st=='Ia' else b))
    if st.endswith('b'):
        guard=guard*stage(st)[4][0]
    pieces=[v for v in g.factors() if guard.rem(v)]
    assert not pieces,(st,w,'unresolved curve',list(map(str,pieces)))
    vs=[v/g for v in eq if v]
    rr=None
    for h in vs[1:]:
        r=vs[0].op(b'r',h)
        if r:rr=r if rr is None else r.gcd(rr)
    assert rr
    for L in rr.factors():
        if guard.rem(L):yield L,eq,guard,None
    if st=='IIb':
        for L,exc in charts():
            mat,eq,rc=equations(st,w,exc)
            # N=A+vP has v=0 on the pure evaluation boundary.
            # N=uA+P has nonzero recurrence coefficient everywhere.
            yield L,eq,rc*(b if exc[1] else 1),exc

def orbits(st,w,include=lambda L: True):
    for L,eq,guard,exc in candidates(st,w):
        if not include(L):continue
        F=Fibre(L)
        pieces=[v.rem(L) for v in eq if v.rem(L)]
        common=pol(0)
        for v in sorted(pieces,key=lambda z:z.deg()[1]):
            common=fibre_gcd(L,common,v) if common else v
            if common.deg()[1]==0:break
        g=F.get(common)
        if not g:
            print('[X]',st,w,'whole normalized b line over',str(L), 'exception',exc is not None,flush=True)
            yield F,None,exc
            continue
        g=F.strip(g,[guard])
        for fac,_ in g.factor_list()[1]:
            if not any(F.get(v)%fac for v in stage(st,exc)[1]):
                print('[X]',st,w,'rank-deficient opening removed, base degree',L.deg()[0],flush=True)
                continue
            yield F,fac,exc

def run(st):
    for w in ['D','T']:
        for F,g,exc in orbits(st,w):
            if g is None:continue
            print('[X]',st,w,'base and fibre degrees',F.L.deg()[0],g.degree(), 'exception',exc is not None,flush=True)
if __name__=='__main__':run(sys.argv[1])
