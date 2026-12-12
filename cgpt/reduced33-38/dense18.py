"""Direct dense order 18 from the certified 39-stage seed."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'order33'))
from method import F, MomentSystem, ev, integ, nonzero
from dual import coefficient_rows

def predictor(count=10):
    S=MomentSystem(18,False)
    S.generic([11]+[12]*2+[13]*3+[14]*4+[15]*5+[16]*7)
    print('Dense predictor generic rows certified',flush=True)
    nodes=[F(i,11) for i in range(1,count+1)]
    E=[ev(y,17) for y in nodes]
    H=[integ(y,17) for y in nodes]
    for m in range(8,0,-1):
        x=F(7+(31*m)%83,101)
        S.prepare(x,17,H[:m]+E[:m-1],m-1)
    print('Dense predictor integration preparations certified',flush=True)
    marks=[(F(1),39)]
    for i,y in enumerate(nodes):
        if i==8:assert not S.U(17)
        S.stage(y,18,ev(y,18))
        marks.append((y,S.n-1))
    assert all(nonzero(v) for v in S.z)
    B=[[v*z for v,z in zip(row,S.z)] for row in coefficient_rows(S,17)]
    A=[[v*z/S.z[i] for v,z in zip(row,S.z)] for i,row in enumerate(S.A)]
    print('Dense order 18 certified with',len(A),'stages',flush=True)
    return A,marks,B


if __name__=='__main__':
    from blocks import save_predictor
    from method import ball, base, patch, seed
    ball.P=3400
    ball.ONE=1<<ball.P
    with patch.object(base,'source',lambda q:seed(Path(sys.argv[1]),q)):
        if sys.argv[2]=='dense17':
            import method
            ball.P=2600
            ball.ONE=1<<ball.P
            block=method.predictor(False)
        else:
            block=predictor(int(sys.argv[2]))
        save_predictor(Path(sys.argv[3]),block)
