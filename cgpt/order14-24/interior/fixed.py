from shapes import *
import sympy as S

def fixed_inputs(state,exception=None):
    h,q,rc,ls,data=regular(state,'F2',exception)
    vals=[y for pair in ls for y in pair if y]
    D=[tail_test(combine(h,q,1,j),q) for j in range(6)]
    return h,q,rc,ls,vals+D
def residuals(v,exclude):
    """Remove only nonzero factors or factors common to the equations."""
    kept=[]
    for p in v:
        if not p:continue
        while True:
            d=p.gcd(exclude)
            if sum(d.deg())<=0:break
            p=p/d
        kept.append(p)
    return prim(kept)
def projection(v):
    ordered=sorted((p for p in v if p),key=lambda p:sum(p.deg()))
    if not ordered:return pol(0)
    if sum(ordered[0].deg())==0:return pol(1)
    res=pol(0)
    for u in ordered:
        if not u.deg()[1]:res=res.gcd(u);continue
        for v in ordered:
            if u is v:continue
            r=u.op(b'r',v)
            if r:res=res.gcd(r)
            if res and res.deg()[0]==0:return pol(1)
        if res:break
    return res
