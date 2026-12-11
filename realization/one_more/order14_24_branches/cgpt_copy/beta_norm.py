"""Right II-beta F4. Exact integer norms, then a primitive-polynomial gcd bound."""
import os,subprocess
import sympy as S
from endpoint_opening import b,k,curve,coefficients,middle_row
from mixed_beta import mixed_equations
from math import factorial
from functools import lru_cache
from fractions import Fraction as F

def equations(m,fixed=None):
    R,B,K,Z=S.polys.rings.ring('b,k,z',S.QQ)
    f=coefficients(m) if fixed is None else fixed
    n=[R.from_expr(sum(v*F(factorial(i)*factorial(j),factorial(i+j+3))
                       for i,v in enumerate(f) if v)) for j in range(7)]
    @lru_cache(maxsize=None)
    def ev(q):
        if q[0]=='s':return q[1]*ev(q[2])
        if q[0]=='h':return n[q[1]+1]-Z*n[q[1]]
        if q[0]=='n':return n[q[1]]
        if q[0]=='+':return sum(map(ev,q[1]),R.zero)
        if q[0]=='*':
            a=R.one
            for u in q[1]:a*=ev(u)
            return a
        raise ValueError(q[0])
    return [ev(q).clear_denoms()[1].primitive()[1] for q,_,_ in mixed_equations()]
def call(P,F,G,extra=(),small=False):
    data='\n'.join(str(v).replace('**','^') for v in (P,F,G,*extra))+'\n'
    txt=subprocess.run([os.environ['ELIM_EXE']],input=data,text=True,check=True,
                       capture_output=True,timeout=110,env=dict(os.environ,**({'RK_PRINT_SMALL':'1'} if small else {}))).stdout.splitlines()
    deg,*counts=map(int,txt[0].split())
    d,*v=map(int,txt[1].split())
    if deg==-1:return counts,None,-1
    assert d+sum(a*n for a,n in zip(counts,[1]*19+[S.degree(a,b) for a in extra]))==deg and len(v)==d+1
    if small:
        length,*coeff=map(int,txt[2].split())
        assert length==len(coeff)==d+1
        return counts,S.Poly.from_list(coeff[::-1],b,domain=S.ZZ),d
    return counts,S.Poly.from_list(v[::-1],b,modulus=1009),d
def exclusion(m,G,common,first):
    assert G.degree()==0
    from endpoint_pair import shape
    for i,n in enumerate(common[:19]):
        j=i-5
        assert not n or j in range(-5,3) or not S.sympify(shape(m,5,j)[5])
    assert first.degree()>0
    # A root of any irreducible factor of the first residual norm remains
    # when the second residual norm is removed. Search first in the base field.
    witness=next((i for i in range(1009) if not first.eval(i)),None)
    print('[M] delete second residual norm, root of first',witness if witness is not None else
          'in its finite splitting field (positive degree)',flush=True)

def check(m,fixed=None,extra=()):
    eq=equations(m,fixed);P=curve(m);G=None
    for i,j in ((0,1),(0,2),(1,2),(0,3),(1,3)):
        counts,v,d=call(P,eq[i],eq[j],extra)
        if v is None:continue
        print('  II-beta F4',m,'pair',i,j,'degree',d+sum(a*n for a,n in zip(counts,[1]*19+[S.degree(a,b) for a in extra])),'stripped degree',d,flush=True)
        if G is None:
            assert v.degree()==d; first=G=v
            common=counts
        else:
            G=G.gcd(v);common=list(map(min,common,counts))
        print('  modular gcd degree',G.degree(),flush=True)
        if G.degree()==0:break
    print('  possible integer boundary parameters',[(i-5,n) for i,n in enumerate(common) if n],flush=True)
    if fixed is None:exclusion(m,G,common,first)
    return G,common
if __name__=='__main__':
    import sys
    check(int(sys.argv[1]))
