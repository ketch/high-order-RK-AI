from planes import *
from discriminant import disc
from norms import norm_factors
from rational import *
from algebra import cof,qcols
def projection_data(st,flag):
    _,fs=partition(st,flag)
    assert len(fs)==1 and fs[0][0]=='regular'
    _,C,f,_=fs[0]
    M,mc=prim(cof(qcols(f)))
    D=disc([z*k for z,k in zip(M,K)])
    for v in (f[0]*f[-1]).factors():
        while not D.rem(v):D=D/v
    print('primitive discriminant',D.deg(),flush=True)
    vals=norm_factors(C,D)
    from records import record
    for L,e in vals:record(st+flag+'-plane','a',factor=str(L),multiplicity=e)
    print('exact projection (degree,multiplicity)',sorted((q.deg()[0],e) for q,e in vals),flush=True)
    return C,D,f,M,vals
if __name__=='__main__':projection_data(*sys.argv[1:])
