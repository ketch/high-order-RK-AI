"""The reduced homogeneous degree-69 prefix invariant in seven physical moments."""
from one_variable_prefix import equations
from rational import a,b,pol,det
from algebra import factor_a
from records import record
def hankel4(s):return det([s[j:j+4] for j in range(4)])
def line_polynomial(s):
    _,eqs,(D,E,U,V)=equations(s,b)
    denominator=D.op(b'r',E)**3*hankel4(s)**15
    assert denominator
    return eqs[0].op(b'r',eqs[1])/denominator
def evaluate_at(s):
    # The fixed generic direction gives a nonzero leading coefficient of
    # both divisors even when their specializations at s vanish.
    direction=[3,7,41,19,31,22,58]
    f=line_polynomial([pol(y)+a*z for y,z in zip(s,direction)])
    return f.rem(a)
def order0(f):
    n=0
    while f and not f.rem(a):f=f/a;n+=1
    assert f
    return n
def run():
    # A transversal to the prime Hankel divisor. At a=0 the three roots
    # are 1,2,3, each of multiplicity exactly two for the first equation.
    data=[pol(sum(x**j for x in (1,2,3))) for j in range(7)]
    data[-1]+=a
    _,eq,(D,E,U,V)=equations(data,b)
    Q=(b-1)*(b-2)*(b-3)
    F0=eq[0].rem(a);B0=eq[1].rem(a)
    assert F0.deg()[1]==7 and B0.deg()[1]==12
    assert (F0/Q**2).gcd(Q).deg()==(0,0)
    assert (B0/Q**4).deg()==(0,0)
    assert order0(hankel4(data))==1
    assert order0(D.op(b'r',E))==3 and order0(eq[0].op(b'r',eq[1]))==24
    print('[X] transverse Hankel example, three simple support nodes; valuations 1,3,24')
    import random
    r=random.Random(987);line=[r.randrange(1,110)+a*r.randrange(1,110) for j in range(7)]
    z=line_polynomial(line)
    assert z.deg()==(69,0) and [(v.deg()[0],m) for v,m in factor_a(z)]==[(69,1)]
    record('prefix-invariant','generic_line',line=list(map(str,line)),factor=str(z))
    vals=[s.rem(a) for s in line]
    assert not (evaluate_at(vals)-z.rem(a))
    from rational import value
    sample=[60,467,120,335,778,568,1]
    assert value(hankel4(list(map(pol,sample))),0,0,1009)
    assert not value(evaluate_at(sample),0,0,1009)
    sample[0]+=1
    assert value(evaluate_at(sample),0,0,1009)
    print('[M] the reduced invariant vanishes at the genuine opening-control moments and detects the changed moment')
    print('[X] reduced degree-69 prefix polynomial is irreducible on the recorded rational line')
if __name__=='__main__':run()
