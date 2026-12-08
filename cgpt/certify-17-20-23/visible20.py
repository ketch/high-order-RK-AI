"""Joint interval certificate for the two polynomial flags and the chain at (47,20)."""
from adjoint23 import *
import chain21 as chain
import sympy as sp
src20=here.parents[1]/'realization/moderate/explicit20b/data'
D=json.loads((src20/'s20_47_e2_1.json').read_text())
L=json.loads((src20/'s20_47_e2_1.first.json').read_text())
def U(j):
    M=sp.Matrix([[int(i==0) for i in range(j+1)],[1]*(j+1)]+[[sp.Rational(1,i+k+1) for i in range(j+1)] for k in range(9-j)])
    return [[iv(F(q)) for q in r] for r in M.nullspace()]
u6,u7,u8=map(U,[6,7,8])
mult=lambda f,z:add([shift(f),f],[1,-z])
def left(v,detail=False):
    s,alpha,*rest=v;xs=rest[:3];h1,h2,h3=rest[3:]
    q=add(u6,[alpha,1])
    ev=[b.pw(x,8) for x in xs];ints=[[x*t*F(1,j+1) for j,t in enumerate(r)] for x,r in zip(xs,ev)]
    marks=[ints[0],add([ints[1],ev[0]],[1,h1]),add([ints[2],ev[0],ev[1]],[1,h2,h3])]
    # Choose the dual representative on six independent monomials of U8.
    ids=select(list(zip(*u8)),6)[0];du=[basis(9)[k] for k in ids]
    T,=annihilate(du,[mult(f,s) for f in u7]+[J(J(q))])
    K=restrict(u8,marks)
    eq=[apply(T,f) for f in K]
    tj=[t/(i+1) for i,t in enumerate(T[1:])]
    FF=restrict(u7,[T,tj])
    # V(f) maps this plane isomorphically to its image; two coordinates suffice.
    M=[[apply(r,f) for f in FF] for r in marks]
    ixs=select(M,2)[0];rr=[marks[i] for i in ixs]
    jm,tm=[solve([M[i] for i in ixs],[[apply(r,op(f)) for f in FF] for r in rr]) for op in (J,shift)]
    tr=lambda M:M[0][0]+M[1][1]
    eq += [tr(jm),jm[0][0]*jm[1][1]-jm[0][1]*jm[1][0],sum(jm[i][j]*tm[j][i] for i in range(2) for j in range(2))]
    if detail:return q,T,tj,FF,marks,jm,tm
    return eq
def run():
    actual=list(map(iv,L['q']))
    rat=actual[-2]/actual[-1]
    assert all((a/actual[-1]-t).mag()<iv('1e-100').mag() for a,t in zip(actual,add(u6,[rat,1])))
    init=list(map(iv,[L['s']]))+[rat]+list(map(iv,L['x']))
    d=F(D['d']);chain.nodes=[F(x)*d for x in D['x']]
    V=init+[iv(d),iv(D['marks'][0]),*map(iv,chain.nodes[1:])]
    C=chain.constants()
    def fn(v):
        chain.ratios=v[2:5]
        return left(v[:8])+chain.equations(v[8:],C)
    from iv import independent
    ff=fn(independent(V));p=select([x.g for x in ff],13)[1]
    fixed=next(j for j in range(len(V)) if j not in p)
    def put(w):
        t=list(V)
        for j,z in zip(p,w):t[j]=z
        return t
    f=lambda w:fn(put(w))
    print('Fixed joint coordinate',fixed,'plus the first chain node',flush=True)
    center=newton(f,[V[j] for j in p],2)
    ok,box=krawczyk(f,center,iv('1e-87').mag());assert ok=='PASSED'
    v=put(box);chain.ratios=v[2:5]
    return v,chain.equations(v[8:],C,True)
if __name__=='__main__':run()
