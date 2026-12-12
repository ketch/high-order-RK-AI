"""Interval certificate for the eleven rational equations of the 29-stage construction."""
import sys
from pathlib import Path
from fractions import Fraction
from math import factorial

root = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(root/'realization/one_more/order15'), str(root/'realization/checks/order14_nonlinear')]
import ball
from ball import Q, B, D, val
import core, tab29, nl29

def size(x):
    return Fraction(abs(val(x).m),ball.ONE)

# All overdetermined systems and polynomial quotient bases use the same
# choices at the point and on the box.
saved_choices = []
position = 0

def choice(proposed):
    global position
    if position == len(saved_choices):
        saved_choices.append(proposed)
    result = saved_choices[position]
    position += 1
    return result

def independent_rows(M):
    # All stage and polynomial dimensions are at most eight. Pick a single
    # nonvanishing minor. Invert that minor with enclosing arithmetic below.
    A=[[Fraction(val(x).m,ball.ONE) for x in r] for r in M]
    rows=list(range(len(A))); n=len(A[0])
    for j in range(n):
        i=max(range(j,len(A)),key=lambda k: abs(A[k][j]))
        rows[i],rows[j]=rows[j],rows[i]; A[i],A[j]=A[j],A[i]
        assert A[j][j]
        for k in range(j+1,len(A)):
            t=A[k][j]/A[j][j]
            A[k]=[0 if l<=j else A[k][l]-t*A[j][l] for l in range(n)]
    return choice(rows[:n])

def consistent(M,v):
    p=independent_rows(M)
    return [r[0] for r in ball.solve([M[i] for i in p],[[v[i]] for i in p])]

def kernel(rows,n):
    M=[r[1:n+1] for r in rows]; p=independent_rows(list(zip(*M))); free=[j for j in range(n) if j not in p]
    V=ball.solve([[r[j] for j in p] for r in M],[[-r[j] for j in free] for r in M]); out=[]
    for i,j in enumerate(free):
        v=[Q(0)]*(n+1); v[j+1]=Q(1)
        for h,k in enumerate(p):v[k+1]=V[h][i]
        out.append(v)
    return out

def weight(nu):
    return [Q(0)]+[r[0] for r in ball.solve([[core.BE[i][j] for j in range(1,8)] for i in range(1,8)],[[nu[i]] for i in range(1,8)])]

def join_matrices(L,R):
    g=weight(R['nu12']); G=L['U7']; X=R['U6']
    # Kernel() sets a different free coefficient to 1 in each basis polynomial.
    free=[next(k for k in range(1,8) if size(x[k])==1 and
               all(size(y[k])==0 for y in G if y is not x)) for x in G]
    drop=choice(max(range(3),key=lambda i:size(g[free[i]])))
    assert not val(g[free[drop]]).has0()
    H=[v for i,v in enumerate(G) if i!=drop]
    def matrix(op):return [[core.pair(op(x),v) for x in X] for v in H]
    P=matrix(lambda x:x)
    return g,H,P,ball.solve(P,matrix(core.J)),ball.solve(P,matrix(lambda x:[Q(0)]+x))

def configure():
    for mod in (core,tab29,nl29):
        mod.solve=ball.solve; mod.consistent=consistent; mod.size=size; mod.kernel=kernel
    core.weight=weight;core.joinmats=tab29.joinmats=join_matrices;core.ONE=Q(1)
    core.BE=[[Q(Fraction(factorial(i)*factorial(j),factorial(i+j+1))) for j in range(18)] for i in range(18)]

def residual(v,h):
    E,terms,_=nl29.full(v)
    L=tab29.Half(); F=core.left_fun(v[:8]); x=F['x']; g=F['g']
    tab29.opening(L,x,h);c9=x/(1-g)
    L.add(5,c9,core.lin((core.ONE,core.der(x,1)),(g,core.der0(1))));L.add(6,c9,F['ze'])
    n=[r[1] if i>1 else Q(0) for i,r in enumerate(L.A)]
    return list(E)+[sum(t,Q(0)) for t in terms]+[sum((a*b*b for a,b in zip(L.ann[-1][1],n)),Q(0))]

def run():
    path=Path(sys.argv[1]) if len(sys.argv)>1 else root/'cgpt/s29-p15-rational-opening.txt'  # cgpt/s29-p15-rational-opening.txt removed 2026-12-12; see realization/cleanup/METHODS.md
    lines=path.read_text().splitlines()
    v=[Q(t) for t in lines[1].split(' = ')[1].split()]
    h=[Q(t) for t in lines[2].split(' = ')[1].split()]
    configure()
    # These ten coordinates moved in the Newton solve; all others are
    # rational choices. The last coordinate is the free opening node.
    indices=[0,1,2,3,5,8,11,12,16,18]
    def F(X):
        global position
        position=0
        y=v.copy()
        for i,q in zip(indices,X): y[i]=q
        return residual(y,h[:3]+[X[-1]])
    x=[v[j] for j in indices]+[h[-1]]
    x=ball.newton(F,x,2)
    X=ball.krawczyk(F,x,1<<(ball.P-550))
    global position
    position=len(saved_choices)
    y=v.copy()
    for i,q in zip(indices,X): y[i]=q
    _,_,_,T=tab29.build(y,h[:3]+[X[-1]],y[14:19],y[19])
    A,b,c=tab29.scaled(T)
    expected_A=[[Q(0) for j in range(29)] for i in range(29)];expected_b=[Q(0)]*29
    for line in lines:
        w=line.split()
        if w[0]=='a': expected_A[int(w[1])-1][int(w[2])-1]=Q(w[3])
        if w[0]=='b': expected_b[int(w[1])-1]=Q(w[2])
    err=max((a-t).mag() for a,t in zip(sum(A,[])+b,sum(expected_A,[])+expected_b))
    print('Maximum coefficient discrepancy, including enclosure radii:',ball.lg(err))
    assert err*10**96<ball.ONE
    moments=[]
    for i in range(29):
        node=sum(A[i],Q(0)); power=Q(1)
        for _ in range(15): power*=node
        moments.append(b[i]*power)
    bush=16*sum(moments,Q(0))-1
    assert not bush.has0()
    print('Order-16 bush, 16 b c^15 - 1:',ball.show(bush))
    return X
if __name__=='__main__': run()
