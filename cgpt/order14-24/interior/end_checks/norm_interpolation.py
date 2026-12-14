from coupled_projection import *
from algebra import deflate_norm,factor_a
from records import record
import time
def apply(st,C,R,f,pars):
    _,_,A,B,pa,v,z,den,tests=pars
    F,H,hc=coupled(f)
    candidates={}
    for h in [a,a-1,*den,f[0],f[-1],F[-1],F[0],hc,A,B,pol('18*a^3-39*a^2+25*a-3')]:
        for u in h.factors():
            if u.deg()[1]==0:norm=u
            else:norm=C.op(b'r',u)
            if norm:
                for p in norm.factors():candidates[str(p)]=p
    candidates=list(candidates.values())
    t=time.monotonic()
    S,exps=deflate_norm(C,R,candidates)
    print('[X] exact division and residual interpolation',S.deg(),time.monotonic()-t,flush=True)
    facs=[(p,m) for p,m in zip(candidates,exps) if m]+factor_a(S)
    print('[X] outer factors',[(p.deg()[0],m) for p,m in facs],flush=True)
    for p,m in facs:record("A2-"+st,"k",factor=str(p),multiplicity=m)
    return facs
