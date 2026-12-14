"""Evaluate the inverse trace on the 612 moving sheets, one parallel line at a time."""
import ctypes as ct
from sections import base,pol,a,b,sp,factor_a
from eigenlines import ar,p,read,coefficients,ev,rat,inverse_pairing
from paired import quantities
import sys
get=ar.signature('node_coefficients',ct.POINTER(ar.ptr),ar.ptr,ct.POINTER(ct.c_long))
release=ar.signature('release_vector',None,ar.ptr)
def by_node(v):
    n=ct.c_long();ptr=get(v.p,ct.byref(n));r=[ar.E(ptr[i]) for i in range(n.value)];release(ptr)
    return ar.trim(r)
def run(w,prime):
    base.line=lambda v:pol(str(v.rem(a-2*b-w)).replace('b','a'))
    e,projection,opening,pivots=base.setup()
    elim=e.op(b'r',projection)
    moving=[h for h,mu in factor_a(elim) if h.deg()==(612,0) and mu==1]
    if len(moving)!=1:raise ValueError('degree-612 rational specialization split or lost degree')
    from algebra import at_a
    words=at_a(pol(str(moving[0]).replace('a','b')),0,prime)
    m=sp.Poly.from_list(words[::-1],sp.Symbol('a'),modulus=prime)
    if m.degree()!=612 or m.gcd(m.diff()).degree():raise ValueError('inseparable projection')
    m=m.monic();H=[int(v)%prime for v in m.all_coeffs()[::-1]];ar.set_ring(read(H))
    G=ar.gcd(by_node(e),by_node(projection));assert len(G)==2
    D=-G[0];pars,n,P,Q,_,guard=pivots[0]
    ev(guard,D).inv()
    src=ar.gcd([ev(v,D) for v in P],[ev(v,D) for v in Q]);assert len(src)==2
    c=-src[0];ev(opening,D).inv()
    T=ev(pars[0],D)/ev(pars[-1],D)
    I=inverse_pairing();mom=[ev(v,D)*c**j for j,v in enumerate(n[1:])]
    f=[ar.elt(0)]+[sum(rat(I[i,j],prime)*mom[j] for j in range(6)) for i in range(6)]
    mem,tau=quantities(f,1-c*T,0);assert not any(mem)
    derivative=read([j*v%prime for j,v in enumerate(H) if j])
    row=coefficients(derivative/tau)
    print(w,*(row+[0]*(612-len(row))),flush=True)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('lo',type=int);parser.add_argument('hi',type=int)
    parser.add_argument('--prime',type=int,default=1000003);args=parser.parse_args()
    from algebra import constant
    ar.init(args.prime)
    for w in range(args.lo,args.hi):
        try:run(w,args.prime)
        except (ar.Split,ZeroDivisionError,ValueError) as err:
            print('skipped',w,type(err).__name__,file=sys.stderr)
        finally:
            constant.cache_clear()
            ar.elt_num.cache_clear()
