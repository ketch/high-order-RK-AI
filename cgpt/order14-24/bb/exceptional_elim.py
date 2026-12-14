"""Finite elimination on rational exceptional B opening pencils (bA+P chart)."""
from iib_shape import charts
from backward import *
from regular_b import sp
from singular_b import scale_raw
from rational import polynomial
from algebra import value, factor_a,at_a,fibre_gcd,linear_places
from algebraic import Fibre
from orbits import places
from scales import ar,rat
from paired import quantities
import sys,os,json
from pathlib import Path

def constant_base(L,exc):
    # Rebind the projective pencil ratio to a, the normalized double node to b.
    rr=[v.rem(L) for v in stage('IIb',exc)[3]]
    assert all(v.deg()[0]<=0 for v in rr)
    return [pol(0)]+[pol(str(z).replace('b','a')) for z in rr]

def builders(n,omit):
    allrows=[]
    for j in range(3,7):
        h=j*b*n[j-1]-(j+1)*n[j]
        allrows.append([j*((j-1)*b*n[j-2]-(j+1)*n[j-1]),h,-n[j],(j+1)*(n[j]-h)])
    t,s,be,u=cof([row for i,row in enumerate(allrows) if i!=omit])
    (t,s,be,u),ct=prim([t,s,be,u])
    E=dot([t,s,be,u],allrows[omit])
    den=2*b*t
    n0=2*(3*(b*u+t)-b*s)*n[1]+(be-3*(4*u-s))*n[2]
    nn,cn=prim([n0]+[den*z for z in n[1:]])
    P,Q,cs=scales(b,t,s,be,u,nn)
    # Original affine system on this particular nonzero minor.
    guard=u*t*b*(t-b*u)*ct
    for z in [cn,*cs]:
        assert z and all(not guard.rem(v) for v in z.factors())
    return E,P,Q,guard,(t,s,be,u),ct

def strip(P,guard):
    for z in guard.factors():
        while not P.rem(z):P=P/z
    return P

def test_scale(p,a0,d,n,P,Q,params,degree_check=None,node_value=None):
    at=lambda v:value(v,a0,d,p)
    t,s,be,u=map(at,params)
    if not u or not t or not (d if node_value is None else node_value):return None
    PP=polynomial(list(map(at,P)),p);QQ=polynomial(list(map(at,Q)),p)
    # Even if Q vanishes identically, P after local normalization must retain
    # its true leading degree for every characteristic-zero scale to reduce.
    if PP.degree()!=(degree_check if degree_check is not None else len(P)-1):return None
    if PP.degree()<0 or not PP.nth(0):return None
    roots=PP.gcd(QQ)
    if not roots.degree():
        if PP.degree()<1 or QQ.degree()<1:return None
        return ('scale gcd one; deletion degrees',PP.degree(),QQ.degree(),p,a0,d)
    ar.init(p);I=inverse_pairing()
    for factor,mu in roots.factor_list()[1]:
        ar.set_ring(ar.read(' '.join(str(int(z)%p) for z in reversed(factor.monic().all_coeffs()))))
        c=ar.reduced(ar.read('0 1'))
        f=[ar.elt(0)]+[sum(rat(I[i,j],p)*at(n[j+1])*c**(j+1) for j in range(6)) for i in range(6)]
        try:mem,tr=quantities(f,1-c*(t*pow(u,-1,p)%p),s*pow(u,-1,p)%p)
        except (ZeroDivisionError,ar.Split):return None
        if any(mem) or not tr:return None
    return ('trace nonzero, deleting trace retains local scale',p,a0,d,roots.degree())

def large(L,eq,n,P,Q,params,guard):
    for pv in sp.primerange(1009,2400):
        p=int(pv)
        for a0 in linear_places(L,p):
            subs=[polynomial(at_a(e,a0,p),p) for e in eq]
            if not any(y.degree()==e.deg()[1] for y,e in zip(subs,eq)):continue
            g=subs[0]
            for v in subs[1:]:g=g.gcd(v)
            if not g.degree():return ('empty node fibre',p,a0)
            if g.degree()!=1:continue
            d=-int(g.monic().nth(0))%p
            if not value(guard,a0,d,p):continue
            ans=test_scale(p,a0,d,n,P,Q,params)
            if ans:return ans

def run_chart(n,omit,old,record):
    E,P,Q,guard,params,ct=builders(n,omit)
    can=params[-1]*ct
    if not guard:return can
    E=strip(E,guard)
    if E.deg()==(0,0):return can
    H=strip(grid_norm(P,Q),guard)
    eq=[E,H,*old]
    R=pol(0)
    for z in eq[1:]:
        r=E.op(b'r',z)
        if r:R=R.gcd(r)
    assert R
    ff=factor_a(R)
    record.append(dict(omitted_row=omit+3, guard=str(guard), curve=str(E), pencil_factors=[[str(z),m] for z,m in ff]))
    print('[X] pivot',omit,'curve/scale resultant bidegrees',E.deg(),H.deg(),'base factors',[(z.deg()[0],m) for z,m in ff],flush=True)
    for L,mu in ff:
        if not guard.rem(L):continue
        if L.deg()[0]>=20:
            ans=large(L,eq,n,P,Q,params,guard)
            print('[X]' if ans else '[open]','base degree',L.deg()[0],ans,flush=True)
            assert ans
            continue
        F=Fibre(L);g=F.strip(F.gcd(eq),[guard])
        assert g
        for fac,m in g.factor_list()[1]:
            degree=next(i for i in reversed(range(len(P))) if F.get(P[i])%fac)
            ok=None
            for p,A,B in places(F,fac,1009,2400):
                if not value(guard,A,B,p):continue
                ok=test_scale(p,A,B,n,P,Q,params,degree)
                if ok:break
            print('[X]' if ok else '[open]','base',str(L),'node degree',fac.degree(),ok,flush=True)
            assert ok
    return can

def run(L,exc):
    n=constant_base(L,exc);old=[];record=[]
    for omit in range(4):
        prev=run_chart(n,omit,old,record);old.append(prev)
    txt=json.dumps({'base':str(L),'variables':{'a':'pencil ratio in bA+P','b':'normalized double node'},'pivots':record},indent=2)+'\n'
    dest=Path(__file__).with_name('exceptional-'+('5-6' if str(L)=='6*a - 5' else '3-2')+'.json')
    if os.environ.get('EXPORT_BB')=='1':dest.write_text(txt)
    else:assert dest.read_text()==txt
    print('[X] all four affine pivots over exceptional base',L,'excluded; pure direction treated separately')
if __name__=='__main__':
    for L,exc in charts():
        if exc[1] or str(L)!=sys.argv[1]:continue
        run(L,exc)
