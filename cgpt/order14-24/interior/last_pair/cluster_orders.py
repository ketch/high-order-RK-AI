"""Exact orders on finite clusters of the regular shape curve on a weighted face."""
from newton_weights import *
from algebraic_jets import centre_factors

def coefficients(V,R,L,d,s,degree,count):
    """Coefficients in k=alpha+u^d, b=R(k)+u^s Y, in the fixed field Q(alpha)."""
    out=[pol(0) for i in range(count)]
    der=V
    for j in range(min(V.deg()[1],(degree+count-1)//s)+1):
        # Only derivatives below the requested u-precision enter this Taylor coefficient.
        high=(degree+count-1-s*j)//d
        W=ev(der,R,L**(high+1))*Fraction(1,factorial(j))
        for h in range(high+1):
            n=d*h+s*j-degree
            if n>=0:out[n]+=W.rem(L)*b**j*Fraction(1,factorial(h))
            if h<high:W=Poly(partial(W.p,0))
        der=Poly(partial(der.p,1))
    return out


def lifted_modulus(F, coeff, factor):
    """Lift a monic factor coprime to its complementary factor, one jet at a time."""
    complement = [coeff[0].exquo(factor)]
    q = [factor]
    inverse, _, gcd = complement[0].gcdex(factor)
    assert gcd == F.ring.one
    for j in range(1,len(coeff)):
        rhs = coeff[j] - sum((q[i]*complement[j-i] for i in range(1,j)), F.ring.zero)
        q.append((rhs*inverse)%factor)
        complement.append((rhs-q[-1]*complement[0]).exquo(factor))
    return q

def local_remainder(F, values, q):
    quot=[]
    rem=[]
    for j, v in enumerate(values):
        val=v-sum((q[i]*quot[j-i] for i in range(1,j+1)), F.ring.zero)
        den, val = divmod(val,q[0])
        quot.append(den)
        rem.append(val)
    return rem

def run(index, path, depth):
    C, fs=initial()
    L=bases(C,fs)[index]
    F=Fibre(L)
    normal=list(map(pol,Path(path).read_text().splitlines()[1:]))
    roots=centre_factors(C,L,F,[fs[0]*fs[-1]])
    total=Fraction(0)
    for root in roots:
        if root.degree()!=1:continue
        R=b-F.unpack(root.monic())
        # Only the indicated centres are used in the disjoint degree accounting.
        if index==8 and R-a:continue
        if index==11 and R*17-(36*a**2-63*a+45):continue
        curve_weights=taylor(C,R,L,20)
        for slope in slopes(curve_weights,0):
            d,s=slope.denominator,slope.numerator
            wc,cc=face(curve_weights,slope)
            pieces=[face(taylor(z,R,L,20),slope) for z in fs]
            if cc is None or any(v is None for h,v in pieces):continue
            mu=min(h for h,v in pieces)
            def jet(z,base):
                shift=base*d
                assert shift.denominator==1
                return [F.get(v) for v in coefficients(z,R,L,d,s,int(shift),depth)]
            Cjet=jet(C,wc); shapes=[jet(z,mu) for z in fs]
            normals=[jet(v,6*mu) for v in normal]
            for G,m in Cjet[0].factor_list()[1]:
                if G==F.b:continue
                q=lifted_modulus(F,Cjet,G.monic()**m)
                sf=[local_remainder(F,v,q) for v in shapes]
                raw=[local_remainder(F,v,q) for v in normals]
                orders=[next((i for i,w in enumerate(v) if w),depth) for v in sf]
                if any(z==depth or not(v[z]%G) for z,v in zip(orders,sf)):continue
                w=[z-min(orders) for z in orders]
                h=min(next((i for i,w in enumerate(v) if w),depth) for v in raw)-6*min(orders)
                if h<0:continue
                # w and h are measured in u. The flag is homogeneous in these orders.
                excess=10*h-10*w[0]-5*w[-1]-flags(w)
                if excess<=0:continue
                charge=Fraction(excess*L.deg()[0]*m*G.degree(),d)
                total+=charge
                print('[X] slope',slope,'relative degree',G.degree(),'multiplicity',m,
                      'normalized orders',w,'common cofactor order',h,'additional degree',charge,flush=True)
    print('[X] cluster charge at fixed factor',index,total,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
