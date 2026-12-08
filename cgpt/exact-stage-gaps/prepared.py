"""Certified small-minor solves to avoid coefficient growth in rational elimination."""
from certify import ball,dot,lin,J,tx,nonzero
from order18 import Adjoint,exact,solve
Q=ball.Q

def enable(S,degree):
    U=[list(map(Q,t)) for t in S.U(degree-1)]
    S.row=Adjoint.row.__get__(S)
    def prepare(x,fs,index):
        mat=[[dot(f,v) for f in fs] for u in U for v in (J(u),tx(u,x))]
        others=[i for i in range(len(fs)) if i!=index]
        if mat:
            w=exact.coordinates([[r[i] for r in mat] for i in others],[-r[index] for r in mat],len(mat))
            w.insert(index,Q(1))
        else:w=[Q(1)]*len(fs)
        f=lin(w,fs)
        S.stage(x,degree,f)
        if U:
            vals=[dot(u,f) for u in U]
            pivot=max(range(len(U)),key=lambda j:abs(vals[j].m))
            assert nonzero(vals[pivot])
            U[:]=[[v-(vals[j]/vals[pivot])*vp for v,vp in zip(u,U[pivot])] for j,u in enumerate(U) if j!=pivot]
        return f
    def full():
        assert not U
        fs=[list(map(Q,f)) for f,_ in S.avail(degree)]
        assert len(exact.pivots(list(map(list,zip(*fs)))))==degree+1
    return prepare,full
