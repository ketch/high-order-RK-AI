"""Certified 18-stage predictor and 22-stage adjoint for order eighteen."""
from chain_root import enclose,solve
from certify import ball,System,unitrow,rigorous_join,write,out,F,tx,J,ev,power,dot,nonzero
import importlib.util
from math import factorial,isqrt
import sys

Q=ball.Q
def module(name,file):
    spec=importlib.util.spec_from_file_location(name,file)
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod
cert15=out.parents[1]/'realization/moderate/cert15'
old=module('cert15_build',cert15/'build.py')
arith=module('cert15_arith',cert15/'arith.py')
exact=module('order31_exact',out.parent/'order31/exact.py')

class Adjoint(System):
    def __init__(self):
        A,b=old.rk4(F(2,9),F(7,10))
        self.A=[list(map(Q,r))+[Q(0)]*(5-len(r)) for r in A+[b]]
        self.c=[sum(r,Q(0)) for r in self.A]
        self.z=[Q(1)]*5
        self.rows=[(99,ev(0,20),[Q(1)]),(4,ev(1,20),[Q(0)]*4+[Q(1)])]
        for j in range(4):
            self.rows.append((3-j,[F(1,i+j+1) for i in range(4-j)],
                              [v*power(x,j) for v,x in zip(b,self.c)]))
    def row(self,j,f):
        fs,rs=zip(*self.avail(j))
        fs=[list(map(Q,r)) for r in fs]
        rank=len(exact.pivots(list(map(list,zip(*fs)))))
        assert rank==min(len(fs),j+1),(self.n,j,rank,len(fs))
        w=exact.coordinates(fs,list(map(Q,f[:j+1])),rank)
        assert all((dot(t,w)-y).has0() for t,y in zip(zip(*fs),f))
        return [sum((v*r[i] for v,r in zip(w,rs) if i<len(r)),Q(0)) for i in range(self.n)]

def opening(S,D):
    G=12*D*(D+1)
    for j,x in enumerate(map(Q,[F(3,10),F(13,20),F(4,5)]),1):
        y=(1-x)/(1-(1+D)*x)
        at1=[F(factorial(k),factorial(k-j)) if k>=j else 0 for k in range(10)]
        at0=[factorial(j) if k==j else 0 for k in range(10)]
        v=[D*t+(G if j==3 and k==1 else 0) for k,t in enumerate(at0)]
        f=[a+(1-x)/x*b for a,b in zip(at1,at0)] if j==1 else [(1-y)*a-y*b for a,b in zip(at1,v)]
        S.stage(x,3+j,f)
        S.stage(y,4+j,[a+b for a,b in zip(at1,v)])

def sqrt(x):
    x=Q(x)
    lo=isqrt((x.m-x.r)*ball.ONE); hi=isqrt((x.m+x.r)*ball.ONE)+1
    return ball.B(lo,hi-lo)

def right(detail,d,physical):
    D,nodes,psi,ve,om,u,X,c,bs=detail
    S=Adjoint();opening(S,D)
    so=tx(om,0);tv=tx(ve,0)
    def dual(pol,values):
        n=len(pol)
        return [Q(0)]+solve([[Q(t[i] if i<len(t) else 0) for i in range(1,n+1)] for t in pol],list(map(Q,values)))
    w1,w2=Q(F(2,5)),Q(F(4,5)+F(1,100))
    for w in (w1,w2):
        f=dual([om,u,so,ve,tv,tx(tv,0),[0]*7+[1]],[0,0,0,1,w,w*w,0])
        S.stage(w,7,f)
    y=tx(tx(ve,w1),w2)
    pol=bs+[om,so,u,y]
    f=dual(pol,[0]*7+[1])
    S.stage(dot(f,tx(y,0)),8,f)
    discr=sqrt(c[0]*c[0]/4+c[1])
    for a in (c[0]/2-discr,c[0]/2+discr):
        S.stage(a,8,dual(pol,[0]*4+[1,a,0,1]))
    S.stage(X,8,dual(pol,[0]*4+[0,0,1,1]))
    # Four chain evaluations remove the four-dimensional degree-eight kernel.
    solve([[dot(f,t) for t in bs] for f in psi[1:5]],list(map(Q,[1,0,0,0])))
    rho=S.row(8,psi[0])
    for k,x in enumerate(nodes,1):rho=S.stage(x,9,psi[k],prev=rho)
    assert len(exact.pivots(list(map(list,zip(*[list(map(Q,f)) for f,_ in S.avail(8)])))))==9
    assert all(map(nonzero,rho)) and all(nonzero(1-d*x-m) for x in S.c for m in physical)
    return S,rho,[unitrow(S,8,i) for i in range(9)]

def run():
    marks,d,detail=enclose(18)
    import json
    data=json.loads((out.parents[1]/'realization/moderate/explicit17to21/data/s18_40_a.json').read_text())
    raw=list(map(F,data['marks']))
    ys=[m/raw[0] for m in raw[1:]]
    I=arith.I
    root=isqrt(21<<(2*arith.P));rec=old.Rec(str)
    L,B,_=old.first_part(I,rec,I(root,root+1),*map(I.of,ys),I.of(F(7,20)),I.of(F(2,7)),list(map(I.of,[1,2,3,4])))
    def convert(x):
        x=I.of(x); shift=ball.P-arith.P
        return ball.B(x.lo<<shift,(x.hi-x.lo)<<shift)
    A=[[convert(v) for v in r] for r in L.A]
    B=[[convert(v) for v in r] for r in B]
    phys=[Q(0)]+marks
    S,rho,H=right(detail,d,phys)
    A,b=rigorous_join(A,[(1,11),(ys[0],16),(ys[1],17)],B,S,rho,H,phys,marks[0],d,7,8)
    defect=19*sum((v*power(sum(r,Q(0)),18) for v,r in zip(b,A)),Q(0))-1
    assert len(b)==40 and nonzero(defect)
    print('Order 18, 18 predictor + 22 adjoint = 40 stages; order-19 bush defect',ball.show(defect))
    write(out/'s40-p18.txt',A,b,18)
if __name__=='__main__':run()
