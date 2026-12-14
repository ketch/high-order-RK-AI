"""Common-quartic section G=w or G=1-w in the eight central forms and the extra tail."""
from a2_sections import base
from central_matrix import global_forms
from central_slice import save
from algebra import pol
from fractions import Fraction
from itertools import combinations,combinations_with_replacement
from functools import lru_cache
from math import factorial,lcm
from pathlib import Path
import os,subprocess,sys,tempfile
def gram(i,j):
    return Fraction(factorial(i)*factorial(j),factorial(i+j+1))
def inputs(w,G):
    # Entries are indexed by the g coordinate, then the q coordinate.
    central=[[[r[i+1]-G*r[i] for i in range(4)] for r in form] for form in global_forms(w)]
    def tail(w):
        return [[(gram(i+2,j+1)-(1-w)*gram(i+2,j))/((i+1)*(i+2)) for i in range(1,5)]
                for j in range(1,6)]
    d=lcm(*(x.denominator for t in (0,1) for row in tail(t) for x in row))
    central.append([[int(d*x) for x in row] for row in tail(w)])
    return central
def matrix(w,node,seed):
    z=inputs(w,node(w))
    # Linear combinations keep all nine original equations necessary.
    forms=[[[x+(seed**(l+1) if seed else 0)*y for x,y in zip(r,s)]
              for r,s in zip(form,z[-1])] for l,form in enumerate(z[:8])]
    units=[5**j for j in range(5)]
    mons=[sum(v) for v in combinations_with_replacement(units,4)]
    @lru_cache(None)
    def minor(rows,cols):
        if not rows:return {0:1}
        out={}
        for j,col in enumerate(cols):
            for m,q in minor(rows[:-1],cols[:j]+cols[j+1:]).items():
                for k,unit in enumerate(units):
                    key=m+unit
                    out[key]=out.get(key,0)+(-1)**(len(cols)-1+j)*q*forms[rows[-1]][k][col]
        return out
    return [[v.get(m,0) for m in mons] for I in combinations(range(8),4) for v in [minor(I,(0,1,2,3))]]
def determinant(node,seed):
    # Each entry has degree <= 8. Each of the 8 forms occurs in 35 row minors.
    degrees=[2,2,2,2,2,1,1,1]
    d=sum(degrees)*35
    mats=[matrix(w,node,seed) for w in range(9)]
    diffs=[]
    while mats:
        diffs.append(mats[0])
        mats=[[[y-x for x,y in zip(r,s)] for r,s in zip(m,n)] for m,n in zip(mats,mats[1:])]
    with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR','.')) as tmp:
        path=Path(tmp)/'differences';save([r for m in diffs for r in m],path)
        return pol(subprocess.check_output([os.environ['SECTION_DET'],str(path),'70',str(d),'8'],text=True).strip())

def deletion(p0,node):
    from algebra import linear_places,factor_a
    from central_slice import residue
    from rational import A2full,B,cols,rank
    from sympy import primerange
    units=[5**j for j in range(5)]
    exps=[sum(v) for v in combinations_with_replacement(units,4)]
    # The higher-degree factors give genuine central pairs off the monomial sections.
    for h,e in sorted(factor_a(p0),key=lambda r:-r[0].deg()[0]):
        if e!=1:continue
        for p in primerange(1009,1300):
            for w in linear_places(h,p):
                G=node(w)%p
                if w in (0,1) or not G:continue
                M=matrix(w,node,0);k=residue(M,[[0]*70]*70,0,p)
                if k is None:continue
                pick=next((u for u in units if k[exps.index(4*u)]),None)
                if pick is None:continue
                g=[k[exps.index(3*pick+u)] for u in units]
                if not g[0]*g[-1]:continue
                eqs=inputs(w,G)
                rows=[[sum(r[i]*v for v,r in zip(g,form))%p for i in range(4)] for form in eqs]
                for choice in combinations(rows[:8],3):
                    from sympy.polys.matrices import DomainMatrix
                    from sympy import GF
                    F=GF(p)
                    mod=DomainMatrix([[F(x) for x in row] for row in choice],(3,4),F)
                    kk=mod.nullspace().to_list()
                    if len(kk)!=1:continue
                    q=list(map(int,kk[0]))
                    test=[sum(u*v for u,v in zip(q,row))%p for row in rows]
                    f=[(x-G*y)%p for x,y in zip([0]+q,q+[0])]
                    if any(test[:-1]) or not test[-1] or not f[0]*f[-1]:continue
                    jf=[0]+[v*pow(i+2,-1,p)%p for i,v in enumerate(f)]
                    if not A2full(f,g,w,p) or not B(jf,g,p):continue
                    if min(len(rank(cols(z,p),p)[0]) for z in (f,g))!=6:continue
                    print('[M] deleting only the common-quartic tail preserves all eight central forms, both outer pairs, both ranks six and the central coupling; prime, w, G, q, g, deleted residual',p,w,G,q,g,test[-1],flush=True)
                    return
    raise ArithmeticError('no guarded central deletion witness')
def run(which):
    node={'same':lambda w:w,'reflected':lambda w:1-w,'endpoint':lambda w:1}[which]
    p0=determinant(node,0)
    print('[X] common-quartic node section',which,'unmodified central projection degree',p0.deg()[0],flush=True)
    p1=determinant(node,2)
    common=p0.gcd(p1)
    print('[X] after the quartic tail, degree',common.deg()[0],flush=True)
    from algebra import factor_a
    assert all(not (pol('a')*(pol('a')-1)).rem(h) for h,m in factor_a(common))
    print('[X] projected factors',[(str(h) if h.deg()[0]<=10 else h.deg()[0],m) for h,m in factor_a(common)],flush=True)
    deletion(p0,node)
if __name__=='__main__':run(sys.argv[1])
