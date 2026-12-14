from fixed import *
from algebraic import Fibre
from algebra import value,at_a,horner
from fiber import scale_test

def check_points(state,exception=None,base=None):
    h,q,rc,ls,vals=fixed_inputs(state,exception)
    exc=rc
    if not exception:
        for u in in_state(state):exc*=u
    c=pol(h[0]).gcd(q[0]);exc=exc*c if c else exc
    eqs,g=residuals(vals,exc)
    assert g, ('identically zero fixed-point equations',state)
    if base is None:
        assert not g.factors(),str(g)
        factors=projection(eqs).factors()
    else:
        # Working on a specified vertical curve: retain the undivided equations.
        factors=[base];eqs=[v for v in vals if v]
    for L in factors:
        F=Fibre(L);g=F.gcd(eqs)
        if not F.get(exc):continue
        assert g, ('whole exceptional vertical line',state,str(L))
        g=F.strip(g,[exc])
        # q=0 or h_1=q_1=0 at an isolated point is inadmissible.
        for bad in (q,[h[0],q[0]]):
            d=F.gcd(bad)
            if not d:g=F.ring.one
            else:
                while (v:=g.gcd(d)).degree()>0:g=g.exquo(v)
        if g.degree()==0:continue
        U=F.unpack(g)
        print('[X] fixed pencil',state,'L degree',L.deg()[0],'b degree',g.degree(),'L',str(L),'eq',str(U),flush=True)
        ok=False
        for p in (1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069,1087,1091,1093,1097,1103,1109,1117,1123,1129,1151):
            for av in range(p):
                if value(L,av,0,p):continue
                if not int(F.mod.diff().eval(av).as_numer_denom()[0])%p:continue
                coeff=at_a(U,av,p)
                if not coeff[-1]:continue
                roots=[bv for bv in range(p) if not horner(coeff,bv,p)]
                G=S.Poly.from_list(coeff[::-1],S.Symbol('x'),modulus=p)
                if not roots or len(roots)!=G.sqf_part().degree():continue
                checks=[]
                for bv in roots:
                    hp=[value(z,av,bv,p) for z in h];qp=[value(z,av,bv,p) for z in q]
                    for l in range(1,12):
                        if scale_test([(u+l*v)%p for u,v in zip(hp,qp)],p)==(True,True):
                            checks.append((bv,l));break
                if len(checks)==len(roots):
                    for bv,l in checks:
                        shape=[(value(u,av,bv,p)+l*value(v,av,bv,p))%p for u,v in zip(h,q)]
                        scale_test(shape,p,report=True)
                    print('[X] fixed-fibre witnesses',p,av,checks,flush=True);ok=True;break
            if ok:break
        assert ok, ('unresolved fixed pencil',state,str(L))
if __name__=='__main__':
    from algebra import at_a,horner
    for st in ['Ia','Ib','IIa','IIb']:check_points(st)
