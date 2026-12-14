from coupled_projection import *
from algebra import grid_norm
import time
def project(st,pars):
    f,cs,R,D,pa,v,z,den,tests=pars
    _,pivot=prim(next((m,n) for m,n in pa if n))
    allowed=a*(a-1)*b if st=="Ib" else a*(a-1)
    assert all(not allowed.rem(g) for g in pivot.factors())
    F,H,content=coupled(f)
    t=time.monotonic();res=grid_norm(F,H)
    print('exact scale projection',res.deg(),'seconds',time.monotonic()-t,flush=True)
    for boundary in [F[-1],f[0],f[-1],content,D,*den,a,a-1]:
        for L in boundary.factors():
            while not res.rem(L):res=res/L
    print('primitive after listed boundaries',res.deg(),flush=True)
    return res
