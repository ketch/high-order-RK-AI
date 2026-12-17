"""Search fixed (c11,h6) specializations for a quartic in r2 with a low-degree factor."""
from collections import Counter
from itertools import product
from search import tape,symbolic,places,C,F,flint

def coordinates(p,d,z):
    q=lambda x:flint.nmod(x.numerator%p,p)/flint.nmod(x.denominator%p,p)
    a,x,v=C.evaluator(['c4','c6','c10'],q)({'d':d,'z':z})
    data={'d':d,'a':a,'x':x,'z':z,'v':v}
    fs=[F(1,10),F(1,4),F(1,3),F(2,5),F(1,2),F(2,3),F(3,4),F(39,50)]
    left={str(t):q(t) for t in fs};right=left.copy()
    for k,y in data.items():
        left[k+'/2']=y/2;left['(1+'+k+')/2']=(1+y)/2
        right[k+'/2']=y/2;right['2'+k]=2*y;right['(1+'+k+')/2']=(1+y)/2
    return left,right

def main():
    prog,_=tape();active=None;cnt=Counter();attempts=Counter();errors=Counter()
    for p,d,z in places():
        left,right=coordinates(p,d,z)
        if active is None:active={ij:{1,2} for ij in product(left,right)}
        for (i,j),opts in active.items():
            pair=i,j
            if not opts or (not cnt[pair] and attempts[pair]>=3):continue
            attempts[pair]+=1
            try:
                a,b=symbolic(prog,p,d,z,left[i],F(0),'r',right[j])
                if b is None or a.degree()!=4 or a.gcd(a.derivative()).degree()!=0:
                    errors['wrong degree or repeated root']+=1;continue
            except ZeroDivisionError:
                errors['pole']+=1;continue
            possible={0}
            for f,e in a.factor()[1]:
                assert e==1
                possible|={x+f.degree() for x in possible}
            opts.intersection_update(possible);cnt[pair]+=1
        if not any(s and cnt[ij] for ij,s in active.items()):break
    no_data=[ij for ij in active if not cnt[ij]]
    residual=[(ij,sorted(s),cnt[ij]) for ij,s in active.items() if s and cnt[ij]]
    print('Choices',len(active),'regular quartic factorizations',sum(cnt.values()),'choices with no good data',len(no_data))
    print('Failed specializations',dict(errors))
    print('Degree-one/two candidates after regular quartic tests',residual)
    print('No regular quartic in the first three attempts',no_data)
if __name__=='__main__':main()
