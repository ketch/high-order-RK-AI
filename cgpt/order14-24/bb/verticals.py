"""Opposite traces on the two nonzero verticals of the regular backward charts."""
from exceptional_elim import setup,pol,a,b,grid_norm,factor_a,linear_places,sp,value,test_scale,sys

def run(st):
    level = pol('5/2' if st=='Ib' else '2')
    _, params, moments, P, Q, extra = setup(st)
    red = lambda z:z.rem(a-level)
    row = lambda ys:list(map(red,ys))
    params,moments,P,Q=map(row,(params,moments,P,Q))
    while P and not P[-1]:P.pop()
    while Q and not Q[-1]:Q.pop()
    assert (len(P),len(Q))==(6,7)
    guard=b*params[0]*params[-1]*(params[0]-b*params[-1])*red(extra[1])
    move=lambda v:pol(str(v).replace('b','a'))
    pieces=factor_a(move(grid_norm(P,Q)))
    assert sorted((v.deg()[0],e) for v,e in pieces)==[(1,14),(1,34),(33,1)]
    count=0
    for L,mu in pieces:
        if not move(guard).rem(L):continue
        assert L.deg()[0]==33
        for p in sp.primerange(1009,2400):
            for D in linear_places(L,p):
                if not value(guard,0,D,p):continue
                result=test_scale(p,0,D,moments,P,Q,params)
                if result and result[0].startswith('trace'):break
            else:continue
            break
        else:raise AssertionError('degree-33 fibre')
        print('[X]',st,'vertical',level,'only off-guard node factor has degree 33;',result)
        count+=1
    assert count==1
if __name__=='__main__':run(sys.argv[1])
