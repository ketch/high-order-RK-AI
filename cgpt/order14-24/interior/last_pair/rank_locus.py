"""The two arithmetic-progression equations for the rank-five quintics."""
from normal import *
from algebra import deflate_norm,factor_a,pol,fibre_gcd,fibre_eval
from functools import reduce
def run():
    r=json.loads((base/'end_checks/remaining.json').read_text())['regular']
    C=pol(r['curve']);f=list(map(pol,r['shape']));m,n,o,h,v=f
    E=n*n*o-8*m*o*o+12*m*n*h
    F=o*o*h-6*n*h*h+10*n*o*v
    E,F=prim([E,F])[0]
    # Drop factors of either generator only when a named outer coefficient
    # is zero; the omitted fibres are not used in any exclusion below.
    guard=f[0]*f[-1]
    for g in guard.factors():
        while not E.rem(g):E=E/g
        while not F.rem(g):F=F/g
    print('[X] rank-progression input bidegrees',E.deg(),F.deg(),flush=True)
    known=[]
    for z in [f[0],f[-1]]:
        R=C.op(b'r',z)
        for g,_ in factor_a(R):
            if all(g-w for w in known):known.append(g)
    H,exps=deflate_norm(E,F,known)
    fs=factor_a(H)
    print('[X] exact rank-progression residual degrees',[(z.deg()[0],e) for z,e in fs],flush=True)
    from rational import linear_places, polynomial, at_a, value, S
    found=False
    for g,mu in fs:
        if g.deg()[0]!=48:continue
        # A good reduction where the linear common root is unique is only
        # a diagnostic unless existence and the curve relation are checked exactly.
        # Resultant vanishing forces a projective root. Both leading units
        # preclude the root at infinity. Upper semicontinuity of the gcd
        # and residue units then identify an admissible rank-drop location.
        for p0 in S.primerange(1009,1800):
            p=int(p0)
            for k in linear_places(g,p):
                aa=polynomial(at_a(E,k,p),p);bb=polynomial(at_a(F,k,p),p)
                if aa.degree()!=E.deg()[1] or bb.degree()!=F.deg()[1]:continue
                gg=aa.gcd(bb)
                if gg.degree()!=1:continue
                x=-int(gg.nth(0))%p
                on=not value(C,k,x,p)
                nz=all(value(y,k,x,p) for y in f+[pol(z) for z in r['nonzero']])
                print('[X]' if nz else '[M]', 'rank-progression orbit',g.deg()[0],mu,
                      'place',p,k,x,'all rank-chart units',nz,'curve congruence',on,flush=True)
                if not nz:continue
                assert on and mu==1
                found=True
                break
            else:continue
            break
    assert found
    return fs,E,F,C,f
if __name__=='__main__':run()
