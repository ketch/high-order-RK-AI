"""Check the archived decimals independently of the algebraic RK constructor."""
from decimal import Decimal, getcontext
from fractions import Fraction
import random
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'certify-records-28-32'))
from check_bush import check

def rhs(series, factors, k):
    # Quadratic, autonomous vector field in two unknowns, using all six monomials.
    x,y = series
    square_x = sum(x[i]*x[k-i] for i in range(k+1))
    cross = sum(x[i]*y[k-i] for i in range(k+1))
    square_y = sum(y[i]*y[k-i] for i in range(k+1))
    monomials = [int(k==0),x[k],y[k],square_x,cross,square_y]
    return [sum(a*b for a,b in zip(row,monomials)) for row in factors]

def series_test(A,b,p,seed):
    rng = random.Random(seed)
    factors = [[rng.choice((-5,-4,-3,-2,-1,1,2,3,4,5)) for _ in range(6)] for _ in range(2)]
    exact = [[Fraction(0)],[Fraction(0)]]
    for k in range(p+1):
        for series,value in zip(exact,rhs(exact,factors,k)):
            series.append(value/(k+1))
    states = [[[Decimal(0)],[Decimal(0)]] for _ in A]
    output_err = []
    for k in range(p+1):
        K = [rhs(state,factors,k) for state in states]
        err = []
        for a in range(2):
            expected = exact[a][k+1]
            val = Decimal(expected.numerator)/Decimal(expected.denominator)
            out = sum(weight*K[j][a] for j,weight in enumerate(b))
            err.append(abs(out-val)/max(1,abs(val)))
            if k<p:
                for u,row in zip(states,A):
                    u[a].append(sum((v*K[j][a] for j,v in row),Decimal(0)))
        output_err.append(max(err))
    print(f'Nonlinear system {seed}, max scaled defect through {p}: {max(output_err[:p]):.3E}; at {p+1}: {output_err[p]:.3E}')
    assert max(output_err[:p])<Decimal('1e-60') and output_err[p]>Decimal('1e-60')

if __name__=='__main__':
    p=int(sys.argv[1]); path=Path(sys.argv[2]); n={39:172,40:180}[p]
    check(p,n,path,Fraction(1,10**200),{39:-1,40:1}[p])
    getcontext().prec=275
    A=[[] for _ in range(n)]; b=[None]*n
    for line in path.read_text().splitlines():
        w=line.split()
        if not w or w[0].startswith('#'):continue
        val=Decimal(w[-1]); i=int(w[1])-1
        if w[0]=='a':
            if val: A[i].append((int(w[2])-1,val))
        else: b[i]=val
    print('Largest |a| and |b|: %.3E, %.3E'%(max(abs(v) for row in A for _,v in row),max(map(abs,b))))
    for seed in (17,43,101):
        series_test(A,b,p,seed)
