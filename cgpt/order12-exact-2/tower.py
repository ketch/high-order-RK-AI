"""Generate monic tower relations, finite-place certificates, and exact real-root selections."""
import json
import sys
import flint
from circuit_spec import HERE, C
from fields12 import Base, Extension, setup, fmpq_poly, fmpq
sys.set_int_max_str_digits(0)
def K(q):return Base.coerce(q)
def read_quartic():
    data=json.loads((HERE/'quartic.json').read_text())
    return [Base(fmpq_poly([fmpq(q) for q in row])) for row in data]
def mul(a,b):
    r=[K(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):r[i+j]+=x*y
    return r
def power(a,n):
    r=[K(1)]
    for _ in range(n):r=mul(r,a)
    return r
def relations():
    d,_=setup(C)
    n=read_quartic()
    rho=C.evaluator(['rho'],K)({'d':d})[0]
    H=[K(0)]*9
    for i,v in enumerate(n):
        term=mul(power([K(0),d,K(-1)],i),power([K(1),rho],4-i))
        for j,b in enumerate(term):H[j]+=v*b
    assert H[-1]==1
    return Base.modulus,[Extension.k,Extension.l,K(1)],H
def polytxt(co,var,convert):
    return '('+'+'.join('('+convert(x)+')'+(('*'+var+(('^'+str(j)) if j>1 else '')) if j else '') for j,x in enumerate(co) if x!=0)+')'
def baseexpr(v):
    if v==0:return '0'
    return polytxt(v.v.coeffs(),'d',str)
def write():
    P,Z,H=relations()
    lines=['var d '+polytxt(P.coeffs(),'d',str),'var z '+polytxt(Z,'z',baseexpr),'var h '+polytxt(H,'h',baseexpr)]
    out=HERE/'relations.txt';out.write_text('\n'.join(lines)+'\n')
    coeff=list(P.coeffs())+[q for v in Z+H for q in v.v.coeffs()]
    ht=max(max(abs(q.p),q.q) for q in coeff)
    print('Relation bytes',out.stat().st_size,'maximum coefficient height digits',len(str(ht)),'bits',int(ht).bit_length())
def signs(seq,x):
    vs=[(v>0)-(v<0) for f in seq if (v:=f(x))]
    return sum(a!=b for a,b in zip(vs,vs[1:]))
def chain(p,q):
    f=[p]
    while q:
        # Positive rescaling keeps signs and limits intermediate coefficient heights.
        q=q/abs(q.leading_coefficient());p,q=q,-(p%q)
        f.append(p)
    return f
def rational(q):return fmpq(q.numerator,q.denominator)
def real():
    p,Z,H=relations();lo,hi=map(rational,C.roots['d'])
    def variation(s):return signs(s,lo)-signs(s,hi)
    assert variation(chain(p,p.derivative()))==1 and p(lo)*p(hi)<0
    def sgn(v):
        if v==0:return 0
        return variation(chain(p,(p.derivative()*v.v)%p))
    for name,co in [('z',Z),('h',H)]:
        u,v=map(K,C.roots[name]);n=len(co)-1
        # (1+x)^n F((u+vx)/(1+x)), signs and Descartes over the selected real embedding.
        f=[K(0)]*(n+1)
        for j,c in enumerate(co):
            for i,val in enumerate(mul(power([u,v],j),power([K(1),K(1)],n-j))):f[i]+=c*val
        seq=[sgn(x) for x in f]
        assert all(s in (-1,1) for s in seq) and sum(a!=b for a,b in zip(seq,seq[1:]))==1
        print(name,'Descartes signs from lower to upper endpoint',seq)
    print('d Sturm count 1. All three intervals isolate exactly one real root at each step.')
def reduction(q,p):return (int(q.p)%p)*pow(int(q.q),-1,p)%p
def specialize(poly,d,p):
    return flint.nmod_poly([reduction(q,p) for q in poly.coeffs()],p)(d)
def candidates(primes):
    P,Z,H=relations()
    for p in primes:
        try:
            Pp=flint.nmod_poly([reduction(q,p) for q in P.coeffs()],p)
            for d,m in Pp.roots():
                if m!=1:continue
                zp=flint.nmod_poly([specialize(a.v,d,p) for a in Z],p)
                zs=[z for z,mul in zp.roots() if mul==1]
                if zs:
                    hp=flint.nmod_poly([specialize(a.v,d,p) for a in H],p)
                    yield p,d,zs,hp
        except (ZeroDivisionError,ValueError):continue
def certify_places(primes):
    for p,d,zs,hp in candidates(primes):
        if hp.factor()[1]==[(hp,1)]:
            print('Irreducible octic specialization',p,int(d),int(zs[0]),list(map(int,hp.coeffs())))
            return p,int(d),int(zs[0])
    raise ValueError('no irreducible octic specialization')
if __name__=='__main__':
    write();real()
    assert certify_places([1009])==(1009,852,636)
