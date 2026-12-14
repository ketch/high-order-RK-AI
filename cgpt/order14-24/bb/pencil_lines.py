"""The scale intersection and opposite trace on the singular backward lines."""
from exceptional_elim import *
from itertools import combinations
from functools import reduce

def build(st):
    L=pol('7*a^4-36*a^3+67*a^2-52*a+13' if st=='Ib' else
          '378*a^4-1593*a^3+2292*a^2-1189*a+88')
    F=Fibre(L)
    cf=lambda v:F.get(v).LC
    red=lambda v:v.rem(L)
    highrows=high(st)
    mat=matrix([0,0]+highrows,b)
    mins=cof(mat)
    G=F.strip(F.gcd(mins),[b])
    assert G and G.degree()==1
    D=b-F.unpack(G.monic())
    assert D.deg()[1]==0
    A=[[cf(red(v)) for v in r] for r in matrix([0,0]+highrows,D)]
    # Solve two pivot equations exactly in the quartic field with one free parameter.
    for rows in combinations(range(3),2):
        for cols in combinations(range(3),2):
            i,j=cols;r,w=[A[i] for i in rows]
            d=r[i]*w[j]-r[j]*w[i]
            if d:break
        else:continue
        break
    else:raise AssertionError('rank below two')
    fre,=set(range(3))-set(cols)
    affine=[]
    for free in (0,1):
        rr=-r[3]-free*r[fre];ww=-w[3]-free*w[fre]
        v=[0]*3;v[fre]=F.field.convert(free)
        v[i]=(rr*w[j]-ww*r[j])/d;v[j]=(r[i]*ww-w[i]*rr)/d
        assert all(not (sum(x*y for x,y in zip(row,v))+row[-1]) for row in A)
        affine.append([F.unpack(F.ring.ground_new(z)) for z in v])
    pars=[v+b*(w-v) for v,w in zip(*affine)]+[pol(1)]
    T,s,be,u=pars
    n=[pol(0),pol(0)]+highrows
    for j in (3,2):
        term=j*((j+1)*(D+T)-D*s)*n[j-1]+(be-(j+1)*(j+2-s))*n[j]
        n=[red(v*j*(j-1)*D*T) for v in n];n[j-2]=red(term)
    P,Q,contents=scales(D,T,s,be,u,n)
    P=[red(z*contents[0]) for z in P];Q=[red(z*contents[1]) for z in Q]
    guard=red(D*T*(T-D))
    if st=='Ib':guard=red(guard*(D-a)*(T-a))
    assert guard
    for row in (P,Q):
        content=F.gcd(row)
        assert F.strip(content,[guard]).degree()==0
        co=[F.get(v).exquo(content) for v in row]
        row[:]=[F.unpack(v) for v in co]
        while row and not row[-1]:row.pop()
    H=red(grid_norm(P,Q))
    assert H
    projected=F.strip(F.get(H),[guard])
    assert projected
    return L,F,D,n,pars,P,Q,guard,F.unpack(projected)

def swap(z):return pol(str(z).translate(str.maketrans('ab','ba')))

def run(st):
    L,F,D,n,params,P,Q,guard,H=build(st)
    W=swap(L).op(b'r',swap(H))
    assert W
    ff=factor_a(W)
    print('[X]',st,'singular line relative scale-resultant degree',H.deg()[1],
          'rational free-parameter factors',[(v.deg()[0],e) for v,e in ff],flush=True)
    for K,m in ff:
        # Monic quartic k-polynomial keeps k integral at a place of the free parameter.
        for prime in sp.primerange(1009,4000):
            p=int(prime)
            for r in linear_places(K,p):
                kpoly=polynomial(at_a(swap(L),r,p),p)
                hpoly=polynomial(at_a(swap(H),r,p),p)
                if kpoly.degree()!=4:continue
                joint=kpoly.gcd(hpoly)
                if joint.degree()!=1:continue
                k=-int(joint.monic().nth(0))%p
                if not value(guard,k,r,p):continue
                result=test_scale(p,k,r,n,P,Q,params)
                if result:break
            else:continue
            break
        else:raise AssertionError(('unresolved free parameter',K.deg()[0]))
        print('[X]',st,'singular line orbit degree',K.deg()[0],'place',p,'k',k,
              'D',value(D,k,r,p),'free parameter',r,result,flush=True)
if __name__=='__main__':run(sys.argv[1])
