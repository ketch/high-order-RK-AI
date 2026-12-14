"""Test all finite b above a simple place, including all conjugates."""
from plane_a1 import projection_data
from rational import *
from orbits import places
from planes import partition
from algebra import project_remainder,fibre_gcd
from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[2]))

def lift_b(C,D,L,f,M,branch=2):
    C0=C.rem(L)
    for p0 in S.primerange(1009,3000):
        p=int(p0)
        for x in linear_places(L,p):
            c=polynomial(at_a(C0,x,p),p)
            if c.degree()!=C0.deg()[1]:continue
            d=polynomial(at_a(D,x,p),p)
            g=c.gcd(d)
            if g.degree()==0:return p,x,[]
            roots=g.factor_list()[1]
            if any(z.degree()>1 for z,e in roots):continue
            out=[]
            for z,e in roots:
                y=-int(z.nth(0))*pow(int(z.nth(1)),-1,p)%p
                v=[value(h,x,y,p) for h in f]
                co=[value(h,x,y,p)*k%p for h,k in zip(M,K)]
                if not (v[0] and v[-1] and co[0] and co[-1]):break
                result=check_place(branch,p,v,co,[])
                if result is None:break
                out.append((y,result))
            else:return p,x,out
    return None

def singles(st,flag,L):
    from orbits import shape_orbits
    for F,z,f in shape_orbits(st,flag,L,None):
        normal=cof(qcols(f))
        if all(not F.get(v)%z for v in normal):continue
        co=[F.get(v)%z for v in normal]; ix=[j for j,v in enumerate(co) if v]
        for p,x,y in places(F,z,1009,5003):
            v=[value(t,x,y,p) for t in f];k=[value(t,x,y,p)*u%p for t,u in zip(normal,K)]
            if not (v[0] and v[-1] and k[ix[0]] and k[ix[-1]]):continue
            result=check_place(2,p,v,k[ix[0]:ix[-1]+1],[])
            if result is not None:
                print('[X] isolated fibre degree',z.degree(),'place',p,x,y,'outcomes',result,flush=True);break
        else:raise ValueError('no residue exclusion')

def run(st,flag):
    vs,_=partition(st,flag)
    C,D,f,M,vals=projection_data(st,flag)
    factors={str(z):z for z in vs+[h for h,e in vals]}
    for L in sorted(factors.values(),key=lambda z:z.deg()[0],reverse=True):
        n=L.deg()[0]
        print('testing opening factor',str(L) if n<=3 else n,flush=True)
        if st=='Ib' and (not ((a-1)*(2*a-1)*a).rem(L)):
            print('[P] direct beta boundary identities');continue
        if n>=50:
            assert str(L) not in {str(v) for v in vs}
            result=lift_b(C,D,L,f,M)
            assert result is not None
            print('[X] whole projected fibre',result,flush=True);continue
        if n>=8 and str(L) not in {str(v) for v in vs}:
            # All solutions on this slice are on C. Remove every point where
            # rank drops before any finite-field rejection.
            from good_fibre import scale_fibre
            scale_fibre(st,2,L,C,D,f)
            continue
        singles(st,flag,L)
if __name__=='__main__':run(*sys.argv[1:])
