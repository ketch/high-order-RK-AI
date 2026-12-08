"""Certified real order-31 construction with simultaneous quadrature on three intervals."""
import sys
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'order27'))
import construct as base
from construct import (System, ball, generic, ev, tx, J, fJ, ft, dot, lin, choose,
                       unitrow, nonzero, power)
from export import rigorous_join, write
Q=ball.Q

def adjoint(marks,d):
    S=System(14,True)
    I,e=7,14
    generic(S,[9]+[10]*2+[11]*3+[12]*4+[13]*5,node=lambda i:F(3+(37*i)%89,97))
    w=[F(1)]
    for m in marks:w=tx(w,1-m)
    w=[(-1)**len(marks)*v for v in w]
    moments=[sum(t/F(k+j+1) for j,t in enumerate(w))/d**(k+1) for k in range(30)]
    nodes=[F(j,23) for j in (3,5,8,12,15,18,21)]
    psi=[moments]
    for x in reversed(nodes):psi.insert(0,ft(psi[0],x))
    fun=[psi[0]]+[fJ(f) for f in psi[1:]]
    prep=[]
    for k in range(I,0,-1):
        x=F(7+(31*k)%83,101)
        fs=[g[:e+1] for g in fun[:k+1]+psi[1:k]]
        M=[[dot(f,v) for f in fs] for u in S.U(e-1) for v in (J(u),tx(u,x))]
        a=choose(M,len(fs));assert a[k]
        v=lin(a,fs);S.stage(x,e,v);prep.append(v)
    fs=[fun[0][:e+1]]+prep
    S.stage(F(61,103),e,lin([1]*len(fs),fs))
    rho=S.row(e,fun[0][:e+1])
    for i,x in enumerate(nodes,1):rho=S.stage(x,e+1,psi[i],prev=rho)
    assert not S.U(e) and all(nonzero(v) for v in rho)
    assert all(nonzero(1-Q(d)*x-Q(m)) for x in S.c for m in marks)
    return S,rho,[unitrow(S,e,i) for i in range(e+1)]

def quad_nodes(ends):
    import sympy as sp
    x=sp.Symbol('x')
    w=sp.Poly(x*(x-1),x)
    M=[]
    for a,b,n in zip([0]+ends,ends,[4,3,2]):
        for k in range(n):
            M.append([(w*sp.Poly(x**(k+j),x)).integrate().eval(b)-
                      (w*sp.Poly(x**(k+j),x)).integrate().eval(a) for j in range(10)])
        w*=sp.Poly(x-b,x)
    M=sp.Matrix(M)
    v=M[:,:9].inv()*(-M[:,9])
    poly=sp.Poly(x**9+sum(t*x**j for j,t in enumerate(v)),x)
    roots=poly.intervals(eps=sp.Rational(1,10**400))
    assert len(roots)==9 and all(m==1 for _,m in roots)
    out=[]
    for (lo,hi),_ in roots:
        lo,hi=Q(F(lo)),Q(F(hi))
        out.append(ball.B(lo.m,hi.m-lo.m+lo.r+hi.r))
    assert [sum(nonzero(t-Q(a)) and (t-Q(a)).m>0 and (Q(b)-t).m>(Q(b)-t).r for t in out)
            for a,b in zip([0]+ends,ends)]==[4,3,2]
    return out

def poly_eval(x,j):return [power(Q(x),i) for i in range(j+1)]
def inner(v,w):return sum((a*b for a,b in zip(v,w)),Q(0))

def pivots(M):
    """Choose certified independent columns by midpoint-guided elimination."""
    M=[list(r) for r in M]; found=[]
    for j in range(len(M[0])):
        i=len(found)
        if i==len(M): break
        k=max(range(i,len(M)),key=lambda k:abs(M[k][j].m))
        if not nonzero(M[k][j]): continue
        M[k],M[i]=M[i],M[k]; a=M[i][j]
        for k in range(i+1,len(M)):
            b=M[k][j]/a
            for h in range(j+1,len(M[0])):M[k][h]-=b*M[i][h]
        found.append(j)
    return found

def coordinates(columns,target,rank):
    # Callers establish target membership algebraically. Invert only a minor
    # of the known exact rank. Every selected pivot excludes zero.
    M=list(map(list,zip(*columns)))
    cols=pivots(M)[:rank];assert len(cols)==rank
    rows=pivots([columns[i] for i in cols])[:rank];assert len(rows)==rank
    weights=ball.solve([[M[i][j] for j in cols] for i in rows],[[target[i]] for i in rows])
    out=[Q(0)]*len(columns)
    for j,(v,) in zip(cols,weights):out[j]=v
    return out

def predictor(nodes,ends):
    S=System(15,False)
    generic(S,[9,10,10,11,11,11,12,12,12,12],node=lambda i:F(3+(37*i)%89,97))
    U=[list(map(Q,u)) for u in S.U(12)]
    assert len(U)==4
    S.rows=[(j,list(map(Q,f)),r) for j,f,r in S.rows]
    def avail(j):return [(f[:j+1],r) for k,f,r in S.rows if k>=j]
    ranks={12:9,13:4,14:3}
    # rank at 13 is 2 endpoint evaluations and 2 weighted seed moments
    def row(j,f):
        pairs=avail(j);ws=coordinates([v for v,_ in pairs],f,ranks[j])
        return [sum((a*r[i] for a,(_,r) in zip(ws,pairs) if i<len(r)),Q(0)) for i in range(S.n)]
    def add(x,j,f,evaluation=False):
        x=Q(x)
        g=row(j-1,fJ(f)[:j])
        m=[Q(0)]*S.n
        if not evaluation:
            h=row(j-1,ft(f,x)[:j])
            m=[-v/(c-x) if base.nz(v) else Q(0) for c,v in zip(S.c,h)]
        matrixrow=[g[i]+sum((v*r[i] for v,r in zip(m,S.A)),Q(0)) for i in range(S.n)]
        z=f[0]+inner(m,S.z);assert nonzero(z)
        for r in S.A:r.append(Q(0))
        S.A.append(matrixrow+[Q(0)]);S.c.append(x);S.z.append(z)
        S.rows.append((j,f,[-v for v in m]+[Q(1)]))
    E=[poly_eval(x,14) for x in nodes[:5]]
    H=[fJ(f) for f in E]
    for k in range(5,0,-1):
        x=Q(F(5+(29*k)%83,97))
        fs=H[:k]+[f[:14] for f in E[:k-1]]
        M=[[inner(f,v) for f in fs] for u in U for v in (J(u),tx(u,x))]
        if M:
            # Solve the 2 dim(U) scalar conditions with the kth coefficient fixed.
            idx=k-1; others=[i for i in range(len(fs)) if i!=idx]
            w=coordinates([[m[i] for m in M] for i in others],[-m[idx] for m in M],len(M))
            w.insert(idx,Q(1))
        else:w=[Q(1)]*len(fs)
        f=[inner(w,v) for v in zip(*fs)];add(x,13,f)
        if U:
            a=[inner(f,u) for u in U]; i=max(range(len(U)),key=lambda j:abs(a[j].m))
            assert nonzero(a[i])
            U=[[x-y*(a[j]/a[i]) for x,y in zip(u,U[i])] for j,u in enumerate(U) if j!=i]
            ranks[12]+=1
        ranks[13]+=1
    for i,x in enumerate(nodes):
        add(x,14,poly_eval(x,14),True)
        ranks[13]=min(14,ranks[13]+1);ranks[14]+=1
    assert ranks[14]==12
    marks=[(F(1),28)]
    for i,y in enumerate(ends+[F(j,13) for j in (2,5,8,11)]):
        add(y,15,poly_eval(y,15),True)
        ranks[14]=min(15,ranks[14]+1)
        marks.append((y,S.n-1))
    B=[[v*z for v,z in zip(row(14,[Q(int(i==k)) for k in range(15)]),S.z)] for i in range(15)]
    A=[[v*z/S.z[i] for v,z in zip(r,S.z)] for i,r in enumerate(S.A)]
    return A,marks,B

def main():
    a,d=F(17,19),F(23,25)
    ends=[F(1,4),F(1,2),F(3,4)]
    nodes=quad_nodes(ends)
    print('Nine simple algebraic nodes isolated, in groups 4, 3, 2.',flush=True)
    A1,st,B=predictor(nodes,ends)
    print('Verified predictor:',len(A1),'stages.',flush=True)
    marks=[F(0)]+[a*x for x,_ in st]
    S,r,H=adjoint(marks,d)
    print('Verified adjoint:',S.n,'stages.',flush=True)
    A,b=rigorous_join(A1,st,B,S,r,H,marks,a,d,K=14,e=14)
    defect=32*sum((bi*power(sum(row,Q(0)),31) for bi,row in zip(b,A)),Q(0))-1
    assert nonzero(defect)
    assert (defect-Q('-8.5e-11')).m>(defect-Q('-8.5e-11')).r
    assert (Q('-8.3e-11')-defect).m>(Q('-8.3e-11')-defect).r
    print('Order-32 bush defect strictly between -8.5e-11 and -8.3e-11.')
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else here
    write(folder/f's{len(b)}-p31-exact.txt',A,b,31)

if __name__=='__main__':main()
