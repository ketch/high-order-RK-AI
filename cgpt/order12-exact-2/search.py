"""Finite-place screen for degree-one and degree-two completions of K24."""
from fractions import Fraction as F
from collections import Counter
from itertools import product
import flint
from circuit_spec import C,OPS
import method as M
import exact_halves as H
import build_circuit as G

def tape():
    H.set_field(G.expr);H.iszero=lambda a:G.expr(a).constant==0;H.solve=G.solve
    inp=lambda n,x:G.Expr(('input',n),x)
    M.PROBES=(F(5,8),F(7,9)) # disjoint from all r2 values in the scan
    M.C11=inp('c',float(M.C11));M.R2=inp('r',float(M.R2))
    d,z,h=inp('d',0.65503),inp('z',0.859428),inp('h',0.877691)
    L,X=M.make_left(H,M.middle(H,d),z)
    top=M.tail(H,L,X,h)[0].id;need={top}
    for i in range(top,-1,-1):
        op,*args=G.nodes[i].key
        if i in need and op in OPS:need.update(args)
    return [(i,*G.nodes[i].key) for i in sorted(need)],top

def symbolic(pr,p,d,z,c,r,variable='h',h=None):
    one=flint.nmod_poly([1],p); x=flint.nmod_poly([0,1],p)
    scale=lambda q:flint.nmod(q.numerator%p,p)/flint.nmod(q.denominator%p,p)
    vv={}; conv=lambda v: v if isinstance(v,flint.nmod) else scale(v)
    inp={'d':d,'z':z,'c':conv(c),'r':conv(r),'h':conv(h) if h is not None else None}
    for i,op,*args in pr:
        if op=='input':n,b=(x,one) if args[0]==variable else (inp[args[0]],None)
        elif op=='const':n,b=scale(F(args[0])),None
        else:
            (u,v),(w,t)=[vv[k] for k in args]
            if v is None and t is None:n,b=OPS[op](u,w),None
            else:
                if v is None:u,v=one*u,one
                if t is None:w,t=one*w,one
                if op=='+':n,b=u*t+w*v,v*t
                elif op=='-':n,b=u*t-w*v,v*t
                elif op=='*':n,b=u*w,v*t
                else:n,b=u*t,v*w
                if not b:raise ZeroDivisionError
                g=n.gcd(b);n,b=n//g,b//g
                if n.degree()<1 and b.degree()<1:n,b=n[0]/b[0],None
        vv[i]=n,b
    return vv[pr[-1][0]]

def places():
    import sympy
    for p in [100019,100043,1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,*sympy.primerange(2000,2700)]:
        red=lambda q:flint.nmod(q.numerator%p,p)/flint.nmod(q.denominator%p,p)
        for d,m in flint.nmod_poly([int(x)%p for x in C.p[::-1]],p).roots():
            if m!=1:continue
            try:l,k=C.evaluator(['l','k'],red)({'d':d})
            except ZeroDivisionError:continue
            zs=flint.nmod_poly([k,l,1],p).roots()
            if zs and zs[0][1]==1:yield p,d,zs[0][0]

if __name__=='__main__':
    pr,top=tape()
    grid=list(product([F(1,10),F(1,5),F(1,3),F(3,8),F(2,5),F(2,3),F(3,4),F(93,250)],
                      [F(1,4),F(1,3),F(2,5),F(3,7),F(3,5),F(2,3),F(3,4),F(427,1000)]))
    active={x:{1,2} for x in grid};distribution=Counter();count=0
    exceptional=Counter()
    for p,d,z in places():
        tested=0
        for pair in grid:
            if not active[pair]:continue
            try:n,m=symbolic(pr,p,d,z,*pair)
            except ZeroDivisionError:
                exceptional["pole"]+=1;continue
            if m is None or n.degree()!=8 or n.gcd(n.derivative()).degree()!=0:
                exceptional["degree change or multiple root"]+=1;continue
            factors=tuple(sorted(f.degree() for f,e in n.factor()[1]))
            sums={0}
            for k in factors:sums|={v+k for v in sums}
            active[pair]&=sums;distribution[factors]+=1;tested+=1
        count+=tested
        print('p,d,z',p,int(d),int(z),'tested',tested,'with degrees 1 / <=2 still possible',sum(1 in s for s in active.values()),sum(bool(s) for s in active.values()),flush=True)
        if not any(active.values()):break
    print('Skipped bad specializations',dict(exceptional))
    print('Total octic factorizations',count,'pairs',len(grid),'survivors',[(tuple(map(str,p)),sorted(s)) for p,s in active.items() if s])
