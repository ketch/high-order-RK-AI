"""Linear solution for the repeated flag node (F2) or the beta node (F4)."""
from rational import *
from shapes import stage,tail_test
from algebra import dot,jj,pad
from euler import inputs
from functools import reduce
from operator import mul

def product(v):return reduce(mul,v,pol(1))

def data(st):
    k=a
    F=[a**j-a**3*(6*a*a-15*a+10) for j in range(1,6)]
    if st=='IIb':
        q=[-k,1+3*k,-3-2*k,pol(2)]
        h0=[pol(0)]+q
        h1=q+[pol(0)]
        forms=[F]
        offsets=list(range(1,6))
    else:
        h,_,_,N,extra=stage(st)
        h0=[(j+1)*z for j,z in enumerate(h,1)]
        h1=[(j+1)*z for j,z in enumerate(h[1:]+[pol(0)],1)]
        offsets=list(range(2,7))
        if st=='IIa':forms=[F,[j*z for j,z in enumerate(F,1)]]
        else:
            raw=[z.rem(b) for z in N];e=extra[0]
            assert not (N[0]-raw[0]-b*(e/a))
            assert all(not (v-z) for v,z in zip(N[1:],raw[1:]))
            forms=[[z-j*(e/a) for j,z in enumerate(raw[:5],1)],
                   [z*Fraction(1,j+1) for j,z in enumerate(raw[1:],1)]]
    den=[b+j for j in offsets]
    v=[h*product(den[:i]+den[i+1:]) for i,h in enumerate(h0)]
    z=[h*product(den[:i]+den[i+1:]) for i,h in enumerate(h1)]
    pairs=[(dot(row,v),dot(row,z)) for row in forms]
    R,D=next((m,n) for m,n in pairs if n)
    (R,D),pivot=prim([R,D])
    f,content=prim([h*D-g*R for h,g in zip(v,z)])
    tests=[m*D-n*R for m,n in pairs]
    if st=='IIb':
        h,_,N,op=inputs(R,D)
        tests.extend([dot(f,N),dot(jj(f),N)])
    else:tests.append(tail_test(f,h))
    tests=[z for z in tests if z]
    _,common=prim(tests)
    assert common
    guard=D*f[0]*f[4]*product(den)
    if st.startswith('II'):guard*=a*(a-1)
    curves=[q for q in common.factors() if guard.rem(q)]
    return f,curves,R,D,pairs,v,z,den,tests

if __name__=='__main__':
    for st in sys.argv[1:] or ['Ib','IIa','IIb']:
        f,cs,R,D,pairs,v,z,den,tests=data(st)
        print(st,'f',max(x.deg() for x in f),'curves',[(x.deg(),str(x)[:40]) for x in cs],
              'pivot base resultant',[(x.deg(),str(x)[:50]) for x in R.op(b'r',D).factors()],flush=True)
