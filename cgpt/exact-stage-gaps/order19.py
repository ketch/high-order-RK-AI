"""Matched algebraic predictor marks and adjoint chain for order nineteen."""
from order18 import Adjoint,exact,ball,Q,F,sqrt,solve,enclose,right,rigorous_join,write,out,nonzero,dot,ev,power,J,tx,unitrow
from construct import kernel,ft
import json

def evaluation(x,k):
    powers=[1]
    for _ in range(k):powers.append(powers[-1]*x)
    return powers
def integral(x,k):return [z/F(i+1) for i,z in enumerate(evaluation(x,k+1)[1:])]
def seeds(j):return [ev(0,j),ev(1,j)]+[[F(1,k+l+1) for k in range(j+1)] for l in range(10-j)]

def predictor():
    raw=list(map(F,json.loads(next((out.parents[1]/'realization/moderate/explicit17to21/data').glob('s19_44_*.json')).read_text())['marks']))
    x,y,z=[Q(t/raw[0]) for t in raw[1:]]
    q,=kernel(seeds(6),7)
    s=dot(evaluation(x,12),J(J(tx(q,0))))/dot(evaluation(x,12),J(J(q)))
    def forms(s):
        g=tx(q,s)
        return [J(J(q)),tx(J(q),s),tx(g,s),g]
    fs=forms(s)
    h1,h2=solve([[dot(l,t) for l in (integral(x,9),evaluation(x,9))] for t in fs[:2]],[dot(integral(y,9),t) for t in fs[:2]])
    def null8(x,y):
        rows=seeds(8)+[integral(y,8),integral(x,8),evaluation(x,8),evaluation(y,8)]
        rows=[[t if isinstance(t,ball.D) else Q(t) for t in r] for r in rows]
        return solve([r[:-1] for r in rows],[-r[-1] for r in rows])+[Q(1)]
    def eq(v):
        x,y,z,s,h1,h2=v
        T=[a-h1*b-h2*c for a,b,c in zip(integral(y,9),integral(x,9),evaluation(x,9))]
        return [dot(T,t) for t in forms(s)]+[dot(evaluation(x,9),J(J(tx(q,s)))),dot(evaluation(z,9),J(null8(x,y)))]
    x,y,z,s,h1,h2=ball.krawczyk(eq,[x,y,z,s,h1,h2],Q('1e-125').mag())
    S=Adjoint.__new__(Adjoint)
    s3,s7=sqrt(Q(3)),sqrt(Q(7))
    alpha=sqrt((7+2*s7)/21);beta=s3*s7/(21*alpha)
    basis=[Q(1),s3,s7,s3*s7,alpha,beta,s7*alpha,s7*beta]
    nums=[list(map(int,line.split())) for line in (out.parents[1]/'data/stepanov15_order10.txt').read_text().splitlines() if line.strip()]
    v=[Q(dot(r[:8],basis))/r[-1] for r in nums]
    b=v[15:30]; A=[v[30+i*(i-1)//2:30+i*(i+1)//2] for i in range(15)]
    S.A=[r+[Q(0)]*(16-len(r)) for r in A+[b]]
    S.c=v[:15]+[Q(1)];S.z=[Q(1)]*16
    S.rows=[(99,ev(0,20),[Q(1)]),(10,ev(1,20),[Q(0)]*15+[Q(1)])]
    for j in range(10):
        S.rows.append((9-j,[F(1,k+j+1) for k in range(10-j)],[t*power(a,j) for t,a in zip(b,S.c)]))
    polys=[J(q),tx(q,s),q]
    M=[[Q(t[i] if i<len(t) else 0) for i in range(8)] for t in polys]
    ids=exact.pivots(M)
    f=[Q(0)]*8
    for k,vv in zip(ids,solve([[r[i] for i in ids] for r in M],list(map(Q,[0,0,1])))):f[k]=vv
    # A free constant leaves these three constraints unchanged (q(0)=0).
    f[0]=Q(1)
    S.stage(s,7,f)
    T=[a-h1*b-h2*c for a,b,c in zip(integral(y,8),integral(x,8),evaluation(x,8))]
    hidden=S.rows.pop(); prev=S.row(7,ft(T,s));S.rows.append(hidden)
    S.stage(s,8,T,prev=prev)
    S.stage(x,8,integral(x,8))
    for m in (x,y,z):S.stage(m,9,evaluation(m,9),prev=[Q(0)]*S.n)
    assert len(exact.pivots(list(map(list,zip(*[list(map(Q,f)) for f,_ in S.avail(8)])))))==9
    assert S.n==22 and all(map(nonzero,S.z))
    A=[[v*t/S.z[i] for v,t in zip(r,S.z)] for i,r in enumerate(S.A)]
    B=[[v*t for v,t in zip(unitrow(S,8,k),S.z)] for k in range(9)]
    return A,B,[x,y,z]

def run():
    A,B,ys=predictor()
    marks,d,detail=enclose(19,[Q(1)]+ys)
    phys=[Q(0)]+marks
    S,rho,H=right(detail,d,phys)
    A,b=rigorous_join(A,[(1,15)]+list(zip(ys,[19,20,21])),B,S,rho,H,phys,marks[0],d,8,8)
    defect=20*sum((v*power(sum(r,Q(0)),19) for v,r in zip(b,A)),Q(0))-1
    assert len(b)==44 and nonzero(defect)
    print('Order 19, 22 predictor + 22 adjoint = 44 stages; order-20 bush defect',ball.show(defect))
    write(out/'s44-p19.txt',A,b,19)
if __name__=='__main__':run()
