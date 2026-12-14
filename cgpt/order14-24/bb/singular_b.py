"""All nonzero-node singular affine pencils of the two backward charts."""
from regular_b import *
from algebraic import Fibre
from orbits import places
from itertools import combinations
from paired import rref
def run(st):
    hi=high(st);mat=matrix([0,0]+hi,b)
    v,ct=prim(cof(mat));guard=a*(a-1) if st=='IIa' else a
    assert all(not guard.rem(L) for L in ct.factors())
    R=None
    for x in v[1:]:
        H=v[0].op(b'r',x)
        if H:R=H if R is None else H.gcd(R)
    assert R
    count=0
    for L in R.factors():
        if not guard.rem(L):continue
        if st=='Ib' and not ((a-1)*(2*a*a-6*a+5)).rem(L):continue
        if st=='IIa' and not (6*a*a-15*a+10).rem(L):continue
        F=Fibre(L);G=F.strip(F.gcd(v),[b])
        for W,e in G.factor_list()[1]:
            count+=1;ok=False
            for p,k,d in places(F,W):
                ar.init(p);ar.set_ring(ar.read('0 1'))
                ev=lambda z:value(pol(z),k,d,p)
                rr,piv=rref([[ar.elt(ev(z)) for z in row] for row in mat])
                if len(piv)!=2 or 3 in piv:continue
                j,=set(range(3))-set(piv)
                for par in range(1,8):
                    row=[0]*3;row[j]=par
                    for i,pivot in enumerate(piv):
                        val=-rr[i][3]-par*rr[i][j]
                        row[pivot]=int(ar.coef(val.p,0))
                    T,s,be=row
                    if T in (0,d):continue
                    nn=[0,0]+list(map(ev,hi))
                    for idx in (3,2):
                        nn[idx-2]=((idx*((idx+1)*(d+T)-d*s)*nn[idx-1]+
                          (be-(idx+1)*(idx+2-s))*nn[idx])*pow(idx*(idx-1)*d*T,-1,p))%p
                    # Evaluate raw scale coefficients with rational denominators only.
                    PP,QQ,_=scale_raw(d,T,s,be,nn,p)
                    if PP.degree()!=6 or QQ.degree()!=7 or PP.gcd(QQ).degree()!=0:continue
                    print('[X]',st,'singular pencil base/relative degrees',L.deg()[0],W.degree(),
                          'rank two, parameter witness',p,k,d,j,par,'homogeneous scale gcd one')
                    ok=True;break
                if ok:break
                if p>1600:break
            assert ok
    assert count==1
    print('[X]',st,'singular pencils requiring a scale test',count)
def scale_raw(d,T,s,be,n,p):
    I=inverse_pairing()
    f=[[0]+[rat(I[i,j],p)*n[j+1]%p for j in range(6)] for i in range(6)]
    jf=[sum(f[i][j]*pow(i+2,-1,p) for i in range(6))%p for j in range(7)]
    p0=[-n[0]]+[sum(f[i][j]*pow((i+2)*(i+3),-1,p) for i in range(6))%p for j in range(1,7)]
    Q=[((d*(s-2)-2*T)*n[0]-(2*(s-3)+be)*n[1])%p]
    Q += [d*(T*jf[j-1]+((f[0][j] if j<7 else 0)-T*f[0][j-1])*pow(56,-1,p))%p
          for j in range(1,8)]
    return polynomial(p0,p),polynomial(Q,p),f
if __name__=='__main__':run(sys.argv[1])
