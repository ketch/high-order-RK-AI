"""Generate certified real algebraic explicit RK tableaux using rational moment problems."""
from fractions import Fraction as F
from pathlib import Path
import sys
if __name__=="__main__":sys.modules["certify"]=sys.modules[__name__]
out=Path(__file__).resolve().parent
sys.path.insert(0,str(out.parent/'order27'))
from construct import (System,generic,ev,integ,J,tx,fJ,ft,lin,dot,choose,unitrow,
                       nonzero,power,ball)
from export import rigorous_join,write

# (seed order, highest signed degree): generic degrees, prepared evaluations
predictors={
    (14,10):([9,10],3),
    (14,11):([9,10,10,11],3),
    (15,12):([9,10,10,11,11,11],4),
    (15,13):([9,10,10,11,11,11,12,12,12,12],5),
}
# order: predictor key, adjoint seed, chain length, adjoint generic degrees
specs={
    24:((14,10),12,3,[8,9,9,10,10,10,11,11]),
    25:((14,11),12,3,[8,9,9,10,10,10,11,11]),
    26:((14,11),12,4,[8,9,9,10,10,10,11,11,11,11,12,12]),
    28:((15,12),14,4,[9,10,10,11,11,11,12,12,12,12,13,13]),
    29:((15,13),14,4,[9,10,10,11,11,11,12,12,12,12,13,13]),
    30:((15,13),14,5,[9]+[10]*2+[11]*3+[12]*4+[13]*5+[14]*2),
}
def prefix(S,orders):
    generic(S,orders,node=lambda i:F(3+(37*i)%89,97))

def prepare(S,j,x,fs,index):
    equations=[[dot(f,v) for f in fs] for u in S.U(j-1) for v in (J(u),tx(u,x))]
    w=choose(equations,len(fs))
    assert w[index]
    f=lin(w,fs); S.stage(x,j,f)
    return f

def left(q,K,I):
    S=System(q,False)
    st=[(F(1),S.n-1)]
    seq,h=predictors[q,K]
    assert K<2*{14:6,15:7}[q]
    prefix(S,seq)
    ys=[F(v,17) for v in (2,5,9,13,3,7,11,15,1,4,8,12)][:K-I]
    assert len(ys)>=h
    fast=K==13
    if fast:
        from prepared import enable
        add,full=enable(S,K)
    H=[integ(y,K) for y in ys[:h]]
    E=[ev(y,K) for y in ys[:h]]
    for k in range(h,0,-1):
        x=F(5+(29*k)%83,101)
        if fast:add(x,H[:k]+E[:k-1],k-1)
        else:prepare(S,K,x,H[:k]+E[:k-1],k-1)
    for y in ys:
        S.stage(y,K+1,ev(y,K+1));st.append((y,S.n-1))
    if fast:full()
    else:assert not S.U(K)
    assert all(map(nonzero,S.z))
    A=[[v*z/S.z[i] for v,z in zip(r,S.z)] for i,r in enumerate(S.A)]
    B=[[v*z for v,z in zip(unitrow(S,K,i),S.z)] for i in range(K+1)]
    return A,st,B

def right(q,e,I,seq,marks,d,fast=False):
    S=System(q,True)
    prefix(S,seq)
    w=[F(1)]
    for m in marks:w=tx(w,1-m)
    w=[(-1)**len(marks)*v for v in w]
    psi=[[sum(t/F(j+k+1) for j,t in enumerate(w))/d**(k+1) for k in range(e+I+3)]]
    xs=[F(j,23) for j in (3,5,8,12,15,18,21)[:I]]
    for x in reversed(xs):psi.insert(0,ft(psi[0],x))
    fun=[psi[0]]+[fJ(f) for f in psi[1:]]
    if fast:
        from prepared import enable
        add,full=enable(S,e)
    prepared=[]
    for k in range(I,0,-1):
        fs=[f[:e+1] for f in fun[:k+1]+psi[1:k]]
        x=F(7+(31*k)%83,101)
        prepared.append(add(x,fs,k) if fast else prepare(S,e,x,fs,k))
    fs=[fun[0][:e+1]]+prepared
    S.stage(F(61,103),e,lin([1]*len(fs),fs))
    rho=S.row(e,fun[0][:e+1])
    for k,x in enumerate(xs,1):rho=S.stage(x,e+1,psi[k],prev=rho)
    if fast:full()
    else:assert not S.U(e)
    assert all(map(nonzero,rho))
    assert all(nonzero(1-ball.Q(d)*x-ball.Q(m)) for x in S.c for m in marks)
    return S,rho,[unitrow(S,e,i) for i in range(e+1)]

def run(p):
    (q,K),r,I,seq=specs[p]
    e=p-3-K
    assert e<=K+1
    a,d=F(17,19),F(23,25)
    L,st,B=left(q,K,I)
    marks=[F(0)]+[a*y for y,_ in st]
    assert len(set(marks))==K+2-I
    S,rho,H=right(r,e,I,seq,marks,d,fast=(K==13))
    A,b=rigorous_join(L,st,B,S,rho,H,marks,a,d,K,e)
    defect=(p+1)*sum((v*power(sum(row,ball.Q(0)),p) for v,row in zip(b,A)),ball.Q(0))-1
    assert nonzero(defect)
    print(f'Order {p}, {len(L)} predictor + {S.n} adjoint = {len(b)} stages')
    print('Next-order bush defect sign:',1 if defect.m>0 else -1)
    write(out/f's{len(b)}-p{p}.txt',A,b,p)

if __name__=='__main__':run(int(sys.argv[1]))
