"""Use simple specializations of each finite rational orbit and test the opposite end."""
import os, subprocess
import sympy as S
from endpoint_opening import b,k,curve,shapes,coefficients,middle_row,derivative_double,beta_f4
from endpoint_pair import shape
from prefix import diagnostics
from double_controls import null
from drop import red

def roots_mod(poly,var,p):
    a=S.Poly(poly,var,modulus=p)
    if a.degree()<=0:return []
    return [
        -int(v.nth(0))*pow(int(v.nth(1)),-1,p)%p
        for v,n in a.factor_list()[1] if n==1 and v.degree()==1]

def place(a,h,P):
    for p in S.primerange(1009,5000):
        if int(S.Poly(a,b).LC())%p==0:continue
        for B in roots_mod(a,b,p):
            eq=S.Poly(P.subs(b,B),k,modulus=p)
            for K in roots_mod(h,k,p):
                if not eq.eval(K) and K%p and K%p!=1:
                    A=S.Poly(a,b,modulus=p); R=S.Poly(P.subs(k,K),b,modulus=p)
                    if A.gcd(R).degree()==1:return p,B,K
    raise ValueError('simple place not found')

def check(controls=True):
    from left_beta import candidates
    from f2_shapes import alpha_I,alpha_II,beta_I
    from split_shape import candidates as root_component
    from endpoint_opening import valuation_two_restriction
    valuation_two_restriction()
    count=0; degrees={1:[],2:[]}
    for m in (1,2):
        P=curve(m)
        forms=shapes(m,False)
        if m==1:forms+=shapes(m,True)+alpha_I()+alpha_II()+beta_I()+root_component()
        forms+=derivative_double(m)+beta_f4(m)
        forms.extend(b-i for i in range(-5,3))
        if m==2: forms+=beta_f4(2,1)+candidates()
        forms=[a for a in forms if S.rem(shape(m,5,b)[5],a,b)!=0]
        for a in dict.fromkeys(forms):
            data='\n'.join(str(z).replace('**','^') for z in (a,P))+'\n'
            result=subprocess.run([os.environ['FACTOR_EXE']],input=data,text=True,capture_output=True,
                                  check=True,timeout=100)
            assert result.stdout.strip()
            for line in result.stdout.splitlines():
                e,length,*co=map(int,line.split())
                assert len(co)==length
                h=S.Poly.from_list(co[::-1],k,domain=S.ZZ).as_expr()
                if h in (k,k-1):continue
                assert e==1 or S.degree(a,b)==1
                p,B,K=place(a,h,P)
                count+=1;degrees[m].append(int(S.degree(h,k)))
                f=[red(z,p)*pow(K,5-j,p)%p for j,z in enumerate(shape(m,5,B))]
                M=[[red(z,p) for z in middle_row(f,j,l)] for l in range(1,4) for j in range(4-l)]
                g=null(M,p)
                assert g is not None
                # Four independent rows and a nonzero kernel line.
                rank=S.polys.matrices.DomainMatrix.from_list(M,S.GF(p)).rank()
                assert rank==4,(m,a,h,p,B,K,rank)
                g=[0]+g
                bad=diagnostics(g,f,K,p,controls=controls,zero_edge=True)
                assert not bad,(m,a,h,p,B,K,bad)
                print('  candidate',m,'parameter',a,'node factor degree',S.degree(h,k),'place',p,B,K,'unexcluded',bad,flush=True)
    assert [(len(v),sum(v),max(v)) for v in degrees.values()]==[(23,1129,420),(20,242,56)]
    print('[X] finite orbit degrees by valuation',degrees,flush=True)
    print('[X] total finite endpoint orbits excluded',count,flush=True)
if __name__=='__main__':check()
