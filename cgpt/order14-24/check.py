from fractions import Fraction
from math import factorial
from certificate import K, common, ialpha, rank_test
from implicit import substituted

def main():
    for j in range(1,7):
        assert sum(a*Fraction(factorial(i)*factorial(j),factorial(i+j+1))
                   for i,a in enumerate(K))==0
    print("K is orthogonal to t,...,t^6; K_1 = K(1) = 1")
    assert K[1]==sum(K)==1
    minors=common()
    for state,deg,right in [('I-alpha',5,ialpha()),('I-beta',9,substituted('Ib',4)),
                            ('II-alpha',9,substituted('IIa',4))]:
        print(state,flush=True)
        assert rank_test(minors+right,deg,1009)
if __name__=='__main__':main()
