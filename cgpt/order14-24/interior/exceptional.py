from curves import generic_chart
from points import check_points
from shapes import *
from algebraic import Fibre

def charts():
    for st in ('Ib','IIb'):
        e,p=stage(st)[-1]
        for L in e.op(b'r',p).factors():
            if st=='IIb' and not (a*(a-1)).rem(L):continue
            F=Fibre(L);g=F.gcd([e,p])
            if g and g.degree()==0:continue
            assert st=='IIb' and g.degree()==1
            x=b-F.unpack(g)
            for recip in (False,True):
                exc=(lambda k,unused,d,z=x:(k,z,d),recip)
                yield L,exc
def run():
 for L,exc in charts():
    for flag in ('F4','F2'):
        h,q,rc,pairs,_=regular('IIb',flag,exc)
        result=generic_chart(L,h,q,rc,pairs,'IIb',flag,0,exc)
        assert result!='free'
        print('[X] extra',str(L),exc[1],flag,result,flush=True)
    check_points('IIb',exc,L)
if __name__=='__main__':run()
