"""Shape projections for singular affine fibres in the ordinary II-beta opening."""
from shape import *
from algebra import grid_norm,factor_a
from itertools import combinations
from math import comb,factorial
from fractions import Fraction
from functools import reduce

def interpolate(f,degree):
    y=[f(i) for i in range(degree+1)]
    out=[pol(0)]*(degree+1);basis=[Fraction(1)]
    for i in range(degree+1):
        for j,c in enumerate(basis):out[j]+=y[0]*c
        y=[b-a for a,b in zip(y,y[1:])]
        a0=[c*Fraction(-i,i+1) for c in basis]+[0]
        a1=[0]+[c*Fraction(1,i+1) for c in basis]
        basis=[u+v for u,v in zip(a0,a1)]
    while out and not out[-1]:out.pop()
    return out

def matrix(x):
    n=[pol(0)]+stage('IIb')[3]
    rows=[]
    for j in range(3,7):
        m=j*x*n[j-1]-(j+1)*n[j]
        rows.append([j*((j-1)*x*n[j-2]-(j+1)*n[j-1]),m,-n[j],(j+1)*(n[j]-m)])
    return rows

def strip(y,guard):
    while True:
        d=y.gcd(guard)
        if d.deg()==(0,0):return y
        y=y/d

def exact_range(eqs,guard,project=True):
    z=reduce(lambda x,y:x.gcd(y),eqs)
    moving=[L for L in z.factors() if guard.rem(L)]
    if moving:print('unguarded components',[(L.deg(),str(L)[:85]) for L in moving],flush=True)
    if not project:return [(L.deg(),str(L)[:85]) for L in moving]
    rem=[v/z for v in eqs if v];u=min(rem,key=lambda f:sum(f.deg()))
    if u.deg()==(0,0):return []
    if u.deg()[1]==0:
        rr=u
    else:rr=pol(0)
    for v in rem:
        if u.deg()[1]==0:break
        q=u.op(b'r',v)
        if q:rr=rr.gcd(q)
        if rr and rr.deg()==(0,0):break
    assert rr and not moving
    from algebraic import Fibre
    for L,mu in factor_a(rr):
        if not guard.rem(L):continue
        F=Fibre(L);G=F.strip(F.gcd(rem),[guard]);assert G
        for W,m in G.factor_list()[1]:
            if not any(F.get(v)%W for v in stage('IIb')[1]):continue
            print('unresolved zero-cubic base',L,'relative degree',W.degree(),flush=True)
            return False
    return True

def run():
    h,q,rc,n,ep=stage('IIb');guard=a*(a-1)*rc*ep[0]
    E=interpolate(lambda d:det(matrix(d)),3)
    assert exact_range(E,guard)
    print('[X] cubic nonzero at every admissible ordinary II-beta shape',flush=True)
    M=[matrix(j) for j in range(4)]
    polys=[]
    for cols in combinations(range(4),3):
        for rows in combinations(range(4),3):
            v=interpolate(lambda j:det([[M[j][i][l] for l in cols] for i in rows]),3)
            if v:polys.append(v)
    polys.sort(key=lambda v:(len(v),sum(max(z.deg()[i] for z in v) for i in (0,1))))
    eqs=[];anchor=polys[0];assert len(anchor)>=2
    for u in polys[1:]:
        r=grid_norm(anchor,u)
        if r:eqs.append(r)
    assert not exact_range(eqs,guard,False)
    print('[X] singular affine rank at most two only at finitely many ordinary shapes',flush=True)
    # For a nonpure rank-one opening the high rows necessarily give
    # D=2*n2/n1 and j*D*n_(j-1)=(j+2)*n_j throughout.
    ee=[2*j*n[1]*n[j-2]-(j+2)*n[0]*n[j-1] for j in range(3,7)]
    assert exact_range(ee,guard*n[0]*n[1])
    print('[X] a nonpure ordinary B end with nonzero normalized nodes cannot have affine rank one',flush=True)
if __name__=='__main__':run()
