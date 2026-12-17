"""Residues witnessing nonvanishing in the degree-192 field, plus two controls."""
import json
from fractions import Fraction
import flint
from tower import C,HERE,candidates
import method as M
import exact_halves as H

def check(p,d,z,h):
    def Q(x):
        if isinstance(x,flint.nmod):return x
        x=Fraction(x);return flint.nmod(x.numerator%p,p)/flint.nmod(x.denominator%p,p)
    H.set_field(Q); d,z,h=map(Q,(d,z,h)); mid=M.middle(H,d)
    L,X=M.make_left(H,mid,z)
    a,x6,x8,x9,x10,d,h8,rho,sig=X
    tail,r3,th,R,S=M.tail(H,L,X,h)
    assert all(v==0 for v in H.linear_system(X,Q(M.C11))+H.nonlinear(L,R,th,S)+[tail])
    vals={}
    def need(n,v):
        assert v!=0,n
        vals[n]=int(v)
    fit=json.loads((HERE/"rational_fits.json").read_text())
    w=h*(d-h)/(1+rho*h)
    def evalpoly(cs,x):
        out=Q(0)
        for v in reversed(cs):out=out*x+v
        return out
    coeff=[evalpoly(list(map(Q,row)),d) for row in fit[1][1]]
    den=evalpoly(coeff,w);assert den!=0
    print("Quartic-fit denominator residue",int(den))
    F=L.F
    for n,v in [('c2',a*Q(M.ALPHA)),('a',a),('x6',x6),('x6-a',x6-a),('x6-a/2',x6-a/2),('x8',x8),('x8-x6',x8-x6),('x8-a',x8-a),('nu9(l)',F['e'][2]),('nu11(f5)',H.ap(L.nu11,F['f5']))]:need(n,v)
    assert x8==a/2
    need('nu10(f1) or nu10(f2)',next(x for x in F['n10'] if x!=0))
    for i,v in enumerate(L.zeta,6):need(f'left zeta {i}',v)
    assert all(row[j]==0 for _,row,_ in L.ann[4:] for j in (1,2,3,5))
    def det(A):
        n=len(A)
        if n==1:return A[0][0]
        return sum(((-1)**j*A[0][j]*det([r[:j]+r[j+1:] for r in A[1:]]) for j in range(n)),Q(0))
    stages=(4,6,7)
    need('left three-column determinant',det([[L.t[i]for i in stages],[L.c[i]*L.t[i] for i in stages],[H.ev(H.tL(),L.c[i]) for i in stages]]))
    r2=Q(M.R2); hh=R.c; h7=hh[6];q,q2,qd=H.qq(d)
    for n,v in [('d',d),('r2',r2),('1-2r2',1-2*r2),('r3-r2',r3-r2),('r3',r3),('1-r2',1-r2),('1-r3',1-r3),('opening g',R.g),('h6',h),('h6-d',h-d),('h7-h6',h7-h),('nu7((s-h6)qqprime)',H.ap(R.ann[4][2],H.sh(qd,h))),('nu8(q^2)',H.ap(R.ann[5][2],q2)),('1-theta',1-th)]:need(n,v)
    for i,v in enumerate(R.zeta,6):need(f'right zeta {i}',v)
    for i,x in enumerate(L.c,1):
        for j,y in enumerate(S['y']):need(f'c{i}-c{19-j}',x-y)
    for i,v in enumerate(H.mix(S['eta'],th)[::-1],12):need(f'eta {i}',v)
    assert len(vals)==131
    A,b,c=H.tableau(L,R,th,S)
    m=[sum((v*w for v,w in zip(row,hh)),Q(0))-x*x/2 for row,x in zip(R.A,hh)]
    q5=[sum((v*w**4 for v,w in zip(row,hh)),Q(0))-x**5/5 for row,x in zip(R.A,hh)]
    need('additional right rank minor',det([[hh[i]**k*m[i]for k in range(4)]+[q5[i]] for i in range(1,6)]))
    need('order-13 star residual',sum((v*x**12 for v,x in zip(b,c)),Q(0))-Q(Fraction(1,13)))
    # Verify every literal division on the published circuit, with no skipping.
    names=list(C.outputs)
    out=dict(zip(names,C.evaluator(names,Q)({'d':d,'z':z,'h':h})))
    assert all(out[f'a{i+1}_{j+1}']==A[i][j] for i in range(19) for j in range(i))
    assert all(out[f'b{i+1}']==b[i] for i in range(19))
    assert all(out[f'linear{i}']==0 for i in range(1,10)) and out['tail']==0
    assert sum((b[i]*sum(A[i],Q(0)) for i in range(19)),Q(0))==Q(Fraction(1,2))
    A[18][0]+=1
    need('control a19_1 += 1, order-2 residual',sum((b[i]*sum(A[i],Q(0)) for i in range(19)),Q(0))-Q(Fraction(1,2)))
    return vals

if __name__=='__main__':
    for p,d,zs,hp in candidates([100019,100043]):
        for z in zs:
            for h,m in hp.roots():
                if m!=1:continue
                vals=check(p,d,z,h)
                print('Residue field',p,'d,z,h',int(d),int(z),int(h),'131 nonzero witnesses; separate 5x5 rank minor',vals['additional right rank minor'])
                print('order-13 star',vals['order-13 star residual'],'control at order 2',vals['control a19_1 += 1, order-2 residual'])
                (HERE/'residues.json').write_text(json.dumps(dict(p=p,d=int(d),z=int(z),h=int(h),residues=vals),indent=2)+'\n')
                break
            else:continue
            break
        else:continue
        break
    else:raise ValueError('no completely split point')
