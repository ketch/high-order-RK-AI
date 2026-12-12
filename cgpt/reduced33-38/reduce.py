"""Construct shorter certified tableaux with an adjustable adjoint degree."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'order33'))
import method as old
from method import (F, ROOT, base, ball, seed, MomentSystem, tx, ft, fJ, linear,
                    nonzero, patch, lru_cache, rigorous_join, power)
from math import prod
from blocks import read_predictor, save_adjoint, read_adjoint
from dual import coefficient_rows
from runpy import run_path
from decimal import Decimal, localcontext

def adjoint(marks,d,e,seq,short=False):
    I = 8 if e==18 else 7
    S = MomentSystem(14 if e==14 else 18, True)
    S.generic(seq)
    w = [F(1)]
    for m in marks:
        w = tx(w,1-m)
    w = [(-1)**len(marks)*v for v in w]
    moments = [sum(t/F(k+j+1) for j,t in enumerate(w))/d**(k+1) for k in range(e+I+3)]
    xs = [F(j,23) for j in (3,5,8,12,15,18,21,10)[:I]]
    psi = [moments]
    for x in reversed(xs):
        psi.insert(0,ft(psi[0],x))
    fun = [psi[0]] + [fJ(v) for v in psi[1:]]
    prep = []
    h = {14:6,15:5,16:6}.get(e,I) if short else I
    for m in range(h,0,-1):
        opts = [v[:e+1] for v in fun[:m+1]+psi[1:m]]
        x = F(7+(31*m)%83,101)
        if short:
            from pencil import choices, NoRoot
            choice=next(choices(S,e,opts,m),None)
            if choice is None:raise NoRoot(f"no real preparation at level {m}")
            x,f=choice
            print("Prepared",m,"at",float(F(x.m,ball.ONE)),flush=True)
            S.stage(x,e,f);prep.append(f)
        else:
            prep.append(S.prepare(x,e,opts,m))
    # Use every preparation row in the representation of psi[0], ensuring
    # that the final adjoint functional can have full stage support.
    assert not S.U(e-1)
    S.stage(F(61,103), e, linear([1]*(len(prep)+1),[fun[0][:e+1]]+prep))
    rho = S.row(e,fun[0][:e+1])
    for i,x in enumerate(xs,1):
        if i>h:assert not S.U(e)
        rho = S.stage(x,e+1,psi[i],prev=rho)
    assert not S.U(e) and all(nonzero(v) for v in rho)
    for node in S.c:
        pi = prod((1-ball.Q(d)*node-ball.Q(m) for m in marks), start=ball.Q(1))
        assert (abs(pi.m)-pi.r)*10**38 > ball.ONE
    return S,rho,coefficient_rows(S,e)


def build(p, folder, e, direct, tight, block=None, adj=None, prepare=False, pencil36=False):
    if direct:
        ball.P=3400
        ball.ONE=1<<ball.P
    n=p-e-2
    assert e<=n
    a,d=F(17,19),F(23,25)
    if block:
        A1,st,B=read_predictor(block)
    elif n==17:
        A1,st,B=old.predictor(False)
    elif n==18 and direct:
        from dense18 import predictor
        A1,st,B=predictor(9 if e==18 else 10)
    else:
        source=ROOT/('cgpt/order34/build.py' if n==18 else f'cgpt/order{n+16}/method{n+16}.py')
        A1,st,B=run_path(str(source))['predictor']()
    marks=[F(0)]+[a*y for y,_ in st]
    assert n+1-len(set(marks))==(8 if e==18 else 7)
    seq=[11]+[12]*2+[13]*3+[14]*4
    if e>=16:seq += [15]*(5 if tight else 6)
    if e>=17:seq += [16]*7
    if pencil36:
        assert (p,e,tight)==(36,17,True)
        seq.pop()  # six generic degree-16 rows; seven variable-node preparations
    if e>=18:seq += [17]*8
    if p==33:seq=[9]+[10]*2+[11]*3+[12]*4+[13]*5
    if adj and not prepare:
        S,r,H = read_adjoint(adj)
    else:
        if pencil36:
            # Preparations depend on earlier algebraic roots. Carry extra bits
            # through those enclosures, then round outward for the join.
            join_bits=ball.P
            ball.P=5000
            ball.ONE=1<<ball.P
        S,r,H = adjoint(marks,d,e,seq,short=(pencil36 or p==33 or (tight and e in (15,16))))
        if pencil36:
            factor=1<<(ball.P-join_bits)
            def rounded(v):
                center,rem=divmod(v.m,factor)
                return ball.B(center,(rem+v.r+factor-1)//factor)
            S.A=[[rounded(v) for v in row] for row in S.A]
            S.c,S.z,r=([rounded(v) for v in row] for row in (S.c,S.z,r))
            H=[[rounded(v) for v in row] for row in H]
            ball.P=join_bits
            ball.ONE=1<<ball.P
        if prepare:
            save_adjoint(adj, (S,r,H))
            print('Certified adjoint with',S.n,'stages',flush=True)
            return
    print('Blocks',len(A1),S.n,'n,e',n,e,flush=True)
    join=base.parts.join
    def cached(*args):
        with patch.object(ball.B,'__pow__',lru_cache(maxsize=4096)(ball.B.__pow__)):
            return join(*args)
    with patch.object(base.parts,'join',cached):
        A,b=rigorous_join(A1,st,B,S,r,H,marks,a,d,K=n-1,e=e)
    delta=(p+1)*sum((v*power(sum(row,ball.Q(0)),p) for v,row in zip(b,A)),ball.Q(0))-1
    assert nonzero(delta)
    scale=10**24
    lo=F((delta.m-delta.r)*scale//ball.ONE-1,scale)
    hi=F((delta.m+delta.r)*scale//ball.ONE+1,scale)
    assert lo>0 or hi<0
    print('Next bush:',lo,hi,flush=True)
    lines=[]; worst=F(0)
    with localcontext() as ctx:
        precision=225 if direct and tight else 150
        ctx.prec=precision+40
        for i,row in enumerate([*A,b],1):
            for j,v in enumerate(row,1):
                if i<=len(b) and not base.nz(v):continue
                key=f'a {i} {j}' if i<=len(b) else f'b {j}'
                value=format(Decimal(v.m)/Decimal(ball.ONE),f'.{precision-1}e') if v.m else '0'
                worst=max(worst,F((v-ball.Q(value)).mag(),max(ball.ONE,abs(v.m)-v.r)))
                lines.append(f'{key} {value}')
    digits=65 if worst<F(1,10**65) else 35
    print("Coefficient error bound",float(worst),flush=True)
    assert worst<F(1,10**digits)
    path=folder/f's{len(b)}_p{p}_reduced_1.txt'
    path.write_text(f'# Classical order {p}, {len(b)} explicit stages. cgpt/reduced33-38/reduce.py\n# Certified scaled decimal error < 1e-{digits}; next bush in ({lo},{hi}).\n'+'\n'.join(lines)+'\n')
    print('Wrote',path,flush=True)
if __name__=='__main__':
    with patch.object(base,'source',lambda q:seed(Path(sys.argv[2]),q)):
        p=int(sys.argv[1]); e=int(sys.argv[3]) if len(sys.argv)>3 else min(17,p-19)
        block=next((Path(arg[6:]) for arg in sys.argv[5:] if arg.startswith('block=')),None)
        adj=next((Path(arg[4:]) for arg in sys.argv[5:] if arg.startswith('adj=')),None)
        build(p,Path(sys.argv[4]) if len(sys.argv)>4 else ROOT/'search/solutions',e,'direct' in sys.argv[5:], 'tight' in sys.argv[5:], block, adj, 'prepare' in sys.argv[5:], 'pencil36' in sys.argv[5:])
