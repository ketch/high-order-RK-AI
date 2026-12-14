"""Independently test the exported equations on solutions of the scalar identity."""
from export import system
from paired import J, K, pair
from fractions import Fraction
import sympy as sp

def run():
    sys=system();p=17;y=13
    # Synthetic division of K by t-y in F_p; u[0]=0.
    u=[0]*7;u[-1]=K[-1]%p
    for i in reversed(range(6)):u[i]=(K[i+1]+y*u[i+1])%p
    assert u[0]==0 and u[-1]
    red=lambda x:int(Fraction(x).numerator)*pow(Fraction(x).denominator,-1,p)%p
    f=list(map(red,J(u[1:])))
    for c in (1,3):
        env={'c':c,'D':(1-y)*pow(c,-1,p)%p,'T':pow(c,-1,p),'s':0,'beta':0}
        for j in range(1,7):
            env['n%d'%j]=red(pair(J(f),[0]*j+[1]))*pow(c,-j,p)%p
        def evaluate(expr):
            return red(sp.sympify(expr.replace('^','**'),locals=env))
        for key,expr in sys['single']['definitions'].items():env[key]=evaluate(expr)
        assert [env['f%d'%i] for i in range(1,7)]==f[1:]
        assert [env['u%d'%i] for i in range(1,7)]==u[1:]
        assert env['z']==0 and env['y']==y
        assert all(not evaluate(v) for v in sys['single']['zero'])
        assert all(evaluate(v) for v in sys['single']['nonzero'])
        assert any(evaluate(v) for v in sys['single']['nonzero_vector'])
    print('[M] two scales recover the planted scalar solution, six zero moments, nonzero leading derivatives and independence; physical simple node zero')
if __name__=='__main__':run()
