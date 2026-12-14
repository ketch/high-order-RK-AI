"""Local lifting and exclusion at simple IIb trace zeros over a finite reduced algebra.
Works independently of how the proposed points were found."""
from input import E as cubic, co, n, opening, inverse_pairing
from eigenlines import ar, read, ev, deg, pair, J, plus, scale, dop, assignments, quantities
from fractions import Fraction
from pathlib import Path
from shape import pol
import json,sys
I=inverse_pairing()
table=next(o for o in json.loads(Path(__file__).resolve().parents[2].joinpath('systems.json').read_text())['opening'] if o['state']=='IIb' and o['chart']=='ordinary')

def unit(v):
    v.inv()
    return v

def evaluate(X,D,c,check=False):
    def horner(A):
        v=ev(A[-1],X)
        for a in A[-2::-1]:v=v*D+ev(a,X)
        return v
    t,s,beta,u=map(horner,co)
    T=t/u;s=s/u;beta=beta/u
    a=[0]+[ev(v,X) for v in n]
    theta=(2*(3*(D+T)-D*s)*a[1]+(beta-3*(4-s))*a[2])/(2*D*T)
    moments=[a[j]*c**j for j in range(1,7)]
    f=[ar.elt(0)]+[sum(moments[j]*int(I[i,j]) for j in range(6)) for i in range(6)]
    z=1-c*T;y=1-c*D
    P=sum(f[i]*Fraction(1,(i+1)*(i+2)) for i in range(1,7))-theta
    Q=D*(c*T*sum(J(f))+(s-2)*theta+z*f[1]*Fraction(1,56))-2*T*theta-(2*(s-3)+beta)*a[1]
    if not check:return [horner(cubic),P,Q]
    for residual in [P,Q,horner(cubic)]:
        if residual:
            unit(residual)
            raise ValueError("source equation fails")
    v=plus(dop(f,z),scale(f,s))
    assert not any(plus(plus(dop(v,y),v),scale(f,-beta)))
    if check=='trace':
        mem,tau=quantities(f,z,0)
        assert not any(mem)
        return tau
    unit(ev(opening,X))
    for q in table['nonzero']:unit(ev(pol(q),X))
    # A nonunit exposes a needed split. A single unit is sufficient.
    unit(next(ev(pol(q),X) for q in table['nonzero_vector'] if ev(pol(q),X)))
    for q in [c,D,T,D-T,D-X,T-X,f[1],v[1]]:unit(q)
    for j in range(1,7):assert not pair(J(f),[0]*j+[1])-moments[j-1]
    ops=list(assignments(f,v,z,y))
    assert len(ops)==2 and [q['scalar'] for q in ops]==[True,False]
    for op in ops:
        unit(op['rec'][-1])
        unit(op['w']-op['Y'])
        for w in (op['w'],op['Y']):
            for l in (z,y):unit(1-w-l)

def quotient(t,h):
    assert not ar.E(ar.op(b'%',t.p,h.p))
    return ar.E(ar.op(b'/',t.p,h.p))

def jet(h,base):
    # The thickening by h^2 realizes the direction transverse to the simple
    # k-layer. Recover the corrections of X,D,c from the three local rows.
    ar.set_ring(h)
    base=list(map(ar.reduced,base))
    evaluate(*base,'opposite')
    h2=read([1])
    # Ordinary square using a temporary modulus above degree 2*deg(h).
    ar.set_ring(read([0]*(2*deg(h)+1)+[1]))
    h2=h*h
    ar.set_ring(h2)
    rhs=evaluate(*base)
    ci=[]
    for j in range(3):
        v=base.copy();v[j]=v[j]+h
        ci.append([quotient(b-a,h) for a,b in zip(rhs,evaluate(*v))])
    mat=list(map(list,zip(*ci,[-quotient(a,h) for a in rhs])))
    ar.set_ring(h)
    for j in range(3):
        i=next(i for i in range(j,3) if mat[i][j])
        mat[i],mat[j]=mat[j],mat[i]
        mat[j]=scale(mat[j],mat[j][j].inv())
        for i in range(3):
            if i!=j:mat[i]=plus(mat[i],scale(mat[j],-mat[i][j]))
    ar.set_ring(h2)
    lifted=[a+h*r[3] for a,r in zip(base,mat)]
    tau=evaluate(*lifted,'trace')
    v=quotient(tau,h)
    ar.set_ring(h)
    unit(v)

def verify(h,base):
    def run():
        # check invertibility of dh/dk before using the infinitesimal direction
        f=ar.current
        dh=read([j*ar.coef(f.p,j)%ar.prime for j in range(1,deg(f)+1)])
        unit(dh)
        jet(f,base)
        return 'simple, both assignments fail the IIb opening'
    ar.set_ring(h)
    try:
        return [(deg(h),run())]
    except ar.Split as exc:
        bad,=exc.args
        # A split may have been encountered modulo h^2.
        q=ar.E(ar.op(b'g',bad.p,h.p))
        assert 0<deg(q)<deg(h)
        return verify(q,base)+verify(quotient(h,q),base)

if __name__=='__main__':
    for file in sys.argv[1:]:
        for line in open(file):
            p,k,X,D,c=map(int,line.split())
            ar.init(p)
            print(p,k,X,D,c,verify(read([p-k,1]),[read([a]) for a in (X,D,c)]),flush=True)
