"""Fixed-node subcases of the last ordinary chart, in both branches."""
from exceptional_f2 import *
from vertical_end import switch
from rational import certify_factor
from records import record
from pathlib import Path
def substitute(v,node,vertical=False):
    if vertical:v=switch(v)
    if not (node-a):return switch(v.rem(a-b))
    return v.rem(b-node)
def face(st,node,vertical,f,curve,forbid):
    sub=lambda v:substitute(v,node,vertical)
    shape=list(map(sub,f));G=sub(curve)
    assert G
    if any(not sub(h) for h in forbid):return
    for L in G.factors():
        if any(not sub(z).rem(L) for z in forbid):continue
        # Reduce the shape over the irreducible first-coordinate field before
        # taking determinants. This preserves its precise rank and endpoints.
        shape0=[t.rem(L) for t in shape]
        M=[t.rem(L) for t in cof(qcols(shape0))]
        if not any(M):continue
        places=[certify_factor(br,L,shape0,M) for br in (2,3)]
        assert all(v is not None for v in places)
        print('[X] regular node slice',st,'factor degree',L.deg()[0],'places',places,flush=True)
        record('node-slices',st,factor=str(L))
def run():
    h,q,rc,pairs,old=regular('IIb','F2')
    m,n,_=old[:3];(m,n),_=prim([m,n])
    f,ct=prim([n*u-m*v for u,v in zip(h,q)])
    forbidden=[rc,a,a-1,f[0],f[-1],n]
    guard=product(forbidden)
    C,=[z for z in tail_test(f,q).factors() if guard.rem(z)]
    for name,root,vertical in [('x=k',a,False),('x=1',pol(1),False),
                  ('x=1/2',pol('1/2'),False),('k=1/2',pol('1/2'),True),
                  ('x=0',pol(0),False)]:
        face(name,root,vertical,f,C,forbidden)
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]))
    run()
