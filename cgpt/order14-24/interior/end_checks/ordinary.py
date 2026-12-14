"""Complete ordinary state/flag certificates where the positive-dimensional shapes are rational."""
from rational import *
from simple import linear_curve,ia_f2
from planes import partition
from orbits import check_shape

def all_rational(st,flag):
    if (st,flag)==('Ia','F2'):
        for kind,C,f in ia_f2():
            assert kind=='curve'
            solve_family(linear_curve(C,f))
        return
    assert flag=='F4' and st in ('Ia','Ib','IIa')
    vs,fs=partition(st,flag)
    for L in vs:
        print('vertical',str(L),flush=True)
        F=Fibre(L)
        for typ,_,g,f,q in decompose(st,flag,L,None):
            if typ=='pencil':continue # Euler argument
            if typ=='curve':
                assert L.deg()[0]==1
                s=[pol(str(z).replace('b','a')) for z in f]
                solve_family(s);continue
            assert typ=='regular'
            for G,e in F.get(g).factor_list()[1]:
                why=check_shape(F,G,f)
                assert 'survives' not in why,why
                print('[X] isolated',G.degree(),why)
    for typ,C,f,_ in fs:
        assert typ=='regular'
        solve_family(linear_curve(C,f))
if __name__=='__main__':
    sys.path.append(str(Path(__file__).resolve().parents[2]))
    for st,fl in [('Ia','F4'),('Ia','F2'),('Ib','F4'),('IIa','F4')]:
        import os
        os.environ['END_FAMILY']=st+fl
        print('[X] ordinary',st,fl,flush=True)
        all_rational(st,fl)
