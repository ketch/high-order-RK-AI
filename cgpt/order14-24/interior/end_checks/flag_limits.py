"""F2 at the projective parameter infinity and at a zero coefficient."""
from compact_open import *
from fixed import projection
from euler import factors

def flag_limits(st):
    h,_,_,N,extra=stage(st)
    F=[a**j-a**3*(6*a*a-15*a+10) for j in range(1,6)]
    Ft=[j*z for j,z in enumerate(F,1)]
    op=a*(a-1)
    if st=='Ib':
        e=extra[0];raw=[z.rem(b) for z in N]
        F=[z-j*(e/a) for j,z in enumerate(raw[:5],1)]
        Ft=[z*Fraction(1,j+1) for j,z in enumerate(raw[1:],1)]
    extra=[]
    for r in [None,1,2,3,4]:
        if r is None:
            v=[(j+1)*z for j,z in enumerate(h,1)]
            u=[(j+1)*z for j,z in enumerate(h[1:]+[pol(0)],1)]
            R,D=next((dot(row,v),dot(row,u)) for row in (F,Ft) if dot(row,u))
            for z in factors(R.gcd(D),op):extra.append(z)
            f,_=prim([D*y-R*z for y,z in zip(v,u)])
        else:
            R,D=h[r-1],h[r]
            assert not factors(R.gcd(D),op)
            d=[D*y-R*z for y,z in zip(h,h[1:]+[pol(0)])]
            v=[pol(0) if j==r else z*Fraction(j+1,j-r) for j,z in enumerate(d,1)]
            row=next(row for row in (F,Ft) if row[r-1])
            R,D=-dot(row,v),row[r-1]
            G=R.gcd(D).gcd(dot(F,v)*row[r-1]-dot(row,v)*F[r-1])
            G=G.gcd(dot(Ft,v)*row[r-1]-dot(row,v)*Ft[r-1])
            for z in factors(G,op):extra.append(z)
            f,_=prim([R if j==r else D*z for j,z in enumerate(v,1)])
        G=dot(F,f).gcd(dot(Ft,f)).gcd(tail_test(f,h))
        nonzero=op*D*f[0]*f[-1]
        if not nonzero:continue
        assert G,('univariate family',r)
        M=cof(qcols(f))
        for L in factors(G,nonzero):
            if all(not z.rem(L) for z in M):continue
            for br in (2,3):
                place=certify_factor(br,L,f,M)
                print('[X]',st,'F2 singular parameter',r,'factor',L,'branch',br,'place',place,flush=True)
    return extra
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]))
    print('extra verticals',[str(z) for z in flag_limits('IIa')])
