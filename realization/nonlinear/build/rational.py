"""Exact rational methods. NLBITS=9689 python3 rational.py p SEED OUT DEN [--test]   builds the method of order p with small rational parameters modulo a large Mersenne prime,
recovers the rational numbers, and tests ALL order conditions (rooted trees of order <= p) over Q. Writes OUT (lines 'a i j value', 'b i value', 1-based)."""
from plans import *
import nl,game,plans,math,time
from fractions import Fraction as Fr
DEN=9
class SmallRnd:
    """random rationals in (0,1) with small denominators, as residues"""
    def __init__(s,seed): s.r=random.Random(seed)
    def randrange(s,*a): d=s.r.randint(3,DEN); return s.r.randint(1,d-1)*pow(d,-1,P)%P
def rat(x):
    """rational reconstruction; asserts that the result is far below the bound"""
    x=int(x)%P; a,b,u,v=P,x,0,1; B=math.isqrt(P//2)
    while b>B: q=a//b; a,b,u,v=b,a-q*b,v,u-q*v
    assert v and abs(v)<=B; f=Fr(b,v); assert f.numerator.bit_length()+f.denominator.bit_length()<BITS*9//10,"prime too small"; return f
def exact_failures(A,b,p):
    """number of failing trees of each order over Q, with common denominators"""
    n=len(A); U={};G={};out=[]
    for m in range(1,p+1):
        U[m]=[];G[m]=[];bad=0
        for t in trees(m):
            u=[Fr(1)]*n; g=m
            for k,i in t: u=[x*y for x,y in zip(u,U[k][i])]; g*=G[k][i]
            bad+=sum(x*y for x,y in zip(b,u) if x)*g!=1; G[m].append(g)
            if m<p: U[m].append([sum((A[i][j]*u[j] for j in range(i) if A[i][j]),Fr(0)) for i in range(n)])
        out.append(bad)
    return out
if __name__=="__main__":
    p,seed,out=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]; DEN=int(sys.argv[4])
    t=time.time(); T=load(); D=json.load(open(os.path.join(HERE,'dense_plans.json')))
    import types; fake=types.SimpleNamespace(Random=SmallRnd)
    nl.random=fake; game.random=fake; plans.ALSO=(ValueError,AssertionError,ZeroDivisionError)
    A,b,info=method(p,T,D,seeds=range(seed,seed+100)); print(info,"%.1f s"%(time.time()-t),flush=True)
    A=[[rat(x) for x in r] for r in A]; b=[rat(x) for x in b]; print("largest |a| %.3g, |b| %.3g, bits of the largest entry %d"%(max(abs(float(x)) for r in A for x in r),max(abs(float(x)) for x in b),max(x.numerator.bit_length()+x.denominator.bit_length() for r in A+[b] for x in r)),flush=True)
    print("nodes",[str(sum(r)) if sum(r).denominator<10**6 else "%.6f"%float(sum(r)) for r in A])
    with open(out,'w') as f:
        f.write(f"# explicit method of order {p}, {len(A)} stages, exact rational coefficients; NOTES.md in realization/nonlinear/build; command: NLBITS={BITS} python3 rational.py {' '.join(sys.argv[1:])}\n")
        for i,r in enumerate(A):
            for j,x in enumerate(r):
                if x: f.write(f"a {i+1} {j+1} {x}\n")
        for i,x in enumerate(b):
            if x: f.write(f"b {i+1} {x}\n")
    if '--test' in sys.argv: t=time.time(); print("failing trees over Q:",exact_failures(A,b,p),"%.1f s"%(time.time()-t))
