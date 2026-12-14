"""Good-place tests for the last scalar equation and the reflected plane."""
from fibres import *
from paired import quantities
import sympy as sp
from fractions import Fraction
from math import factorial
from functools import cache
sys.path.insert(0,str(base/'interior/last_pair'))
import algebra_mod as ar

@cache
def inverse_pairing():
    return sp.Matrix([[sp.Rational(factorial(i)*factorial(j),factorial(i+j+2))
                       for i in range(1,7)] for j in range(1,7)]).inv()

def rat(z,p):return int(z.p)*pow(int(z.q),-1,p)%p

def test(st,w,F,fac,exc,selected=None):
    mat,_,_=equations(st,w,exc)
    n=stage(st,exc)[3]
    for p,A,B in (places(F,fac,1009,1600) if selected is None else selected):
        at=lambda v:value(pol(v),A,B,p)
        nr=list(map(at,n))
        # Displayed system uses columns (T,s,beta,1) or (D,Ds,s,beta,1).
        from sympy.polys.matrices import DomainMatrix
        M=DomainMatrix.from_Matrix(sp.Matrix([[at(v) for v in row] for row in mat])).convert_to(sp.GF(p))
        R,idx=M.rref();R=R.to_Matrix();l=M.shape[1]-1
        if l in idx:
            # Necessity of rank <= l for [A|c] does not alone exclude when
            # A has bad reduction. Only full augmented column rank is a unit test.
            if len(idx)==l+1:return ('inconsistent',p,A,B)
            continue
        if len(idx)!=l:continue
        sol=[-int(R[i,l])%p for i in range(l)]
        if w=='D':T,s,beta=sol;D=0
        else:
            D,Ds,s,beta=sol;T=0
            if (Ds-D*s)%p:return ('quadratic',p,A,B)
        if D==T:continue
        inv=inverse_pairing()
        # f_i(c) = sum_j inv_ij n_j c^j. n0(c)=B(Jf,1).
        fc=[[0]+[rat(inv[i,j],p)*nr[j]%p for j in range(6)] for i in range(6)]
        n0=[sum(fc[i][j]*pow((i+2)*(i+3),-1,p) for i in range(6))%p for j in range(7)]
        # D*T=0 removes the c*T*Jf(1) and c*T*f_1 terms.
        coeff=[((D*(s-2)-2*T)*n0[i]+D*fc[0][i]*pow(56,-1,p))%p for i in range(7)]
        coeff[0]=(-(2*(s-3)+beta)*nr[0])%p
        if not coeff[0] or not coeff[-1]:continue
        cvar=sp.Symbol('c')
        cp=sp.Poly.from_list(coeff[::-1],cvar,modulus=p)
        ar.init(p)
        ok=True;deletion=False
        for factor,m in cp.factor_list()[1]:
            field=ar.read(' '.join(str(int(z)%p) for z in reversed(factor.monic().all_coeffs())))
            ar.set_ring(field)
            c=ar.reduced(ar.read('0 1'))
            f=[ar.elt(0)]+[sum(ar.elt(v)*c**j for j,v in enumerate(row)) for row in fc]
            try:membership,trace=quantities(f,1-c*T,s)
            except (ZeroDivisionError, ar.Split):ok=False;break
            if not (any(membership) or trace):ok=False;break
            deletion |= (not any(membership) and bool(trace))
        if ok and deletion:return ('opposite scalar',p,A,B,sorted((q.degree(),e) for q,e in cp.factor_list()[1]),'root retained on deleting trace')
    return None

def run(st):
    for w in ['D','T']:
        for F,fac,exc in orbits(st,w):
            assert fac is not None
            v=test(st,w,F,fac,exc)
            assert v is not None
            print('[X]',st,w,'orbit',F.L.deg()[0],fac.degree(),'exception',exc is not None,v,flush=True)
if __name__=='__main__':run(sys.argv[1])
