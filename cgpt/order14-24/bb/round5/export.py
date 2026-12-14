"""Export integer or rational coefficient lists for the normalized source fibres."""
import re
import sys
from fractions import Fraction
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from round4_degrees import normalize, inverse_pairing, setup, build, prim, pol, a, b, grid_norm
from round3_singular_ia import det
from ia_curve import curves


def emit(row):
    terms=str(row).replace(' - ',' + -').split(' + ')
    print(len(terms))
    for term in terms:
        coefficient=Fraction(-1 if term.startswith('-') else 1)
        powers={'a':0,'b':0}
        for factor in term.lstrip('-').split('*'):
            if factor[0] in powers:
                powers[factor[0]]=int(factor.split('^')[1]) if '^' in factor else 1
            else:
                coefficient*=Fraction(factor)
        print(powers['a'],powers['b'],coefficient.numerator,coefficient.denominator)


def export(state):
    if state=='Ia':
        P,Q,(C,)=curves()
        n,*_=build()
        moments=[]
        for i in range(1,7):
            num,den=normalize(n[i])
            moments.append(num*((a*a*b*b)/den))
        tn,td=b,pol(1)
    else:
        _,pars,n,P,Q,_=setup(state)
        C,=[v for v in grid_norm(P,Q).factors() if v.deg()==(90,54)]
        moments,_=prim(n[1:])
        tn,td=pars[0],pars[-1]
    rows=[[pol(0)]*i+row+[pol(0)]*(count-1-i) for row,count in [(P,6),(Q,5)] for i in range(count)]
    V,U=[(-1)**k*det([r[:k]+r[k+1:] for r in rows]) for k in (0,1)]
    common=V.gcd(U)
    for A in [C,U/common,V/common,tn,td,*moments]:
        emit(A)
    for v in inverse_pairing():
        print(int(v.p),int(v.q))

if __name__=='__main__':
    export(sys.argv[1])
