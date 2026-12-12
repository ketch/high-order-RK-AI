"""Certified classical order 34 by extending the order-33 dense predictor."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'order33'))
import method as prior
from method import (F, nonzero, ball, base,
                    patch, power, rigorous_join, lru_cache, ROOT, Decimal, localcontext)

def predictor():
    A, stages, B = prior.predictor(False)
    # A dense polynomial supplies evaluation stages at arbitrary rational nodes.
    def append_dense(y):
        row = [sum((v * (y**(j+1)/F(j+1)) for j,v in enumerate(col)),ball.Q(0)) for col in zip(*B)]
        append_row(row)
    def append_row(row):
        for old in A:
            old.append(ball.Q(0))
        A.append(row+[ball.Q(0)]*(len(A)+1-len(row)))
    known = [(F(0),0)]+stages
    for z in (1,3,5,7,9,11):
        y = F(z,25)
        append_dense(y)
        known.append((y,len(A)-1))
    # Combine evaluations with the order-18 seed quadrature row on degree 17.
    from moments import transpose
    from construct import ev
    funs = [ev(y,17) for y,_ in known]+[[F(1,j+1) for j in range(18)]]
    assert len(funs)==18
    matrix = [list(map(ball.Q,col)) for col in transpose(funs)]
    identity = [[ball.Q(int(i==j)) for j in range(18)] for i in range(18)]
    weights = ball.solve(matrix,identity)
    dense = [[ball.Q(0) for _ in A] for _ in range(18)]
    for j,row in enumerate(dense):
        for k,(_,idx) in enumerate(known):
            row[idx] += weights[k][j]
        for idx,b in enumerate(A[39]):
            row[idx] += weights[-1][j]*b
    B = dense
    stages = [(F(1),39)]
    for k in range(1,11):
        y = F(k,11)
        append_dense(y)
        stages.append((y,len(A)-1))
    B = [row+[ball.Q(0)]*(len(A)-len(row)) for row in B]
    return A,stages,B


def build(output):
    a, d = F(17, 19), F(23, 25)
    A1, stages, B = predictor()
    print('Dense order 18 certified:', len(A1), 'stages including marks', flush=True)
    marks = [F(0)] + [a*x for x, _ in stages]
    assert len(set(marks))==12
    S, rho, H = prior.adjoint(marks, d)
    print('Adjoint degree 14 certified:', S.n, 'stages,', len(marks), 'marks, 7 chain stages', flush=True)
    # The joining formula evaluates each node power in many different tableau columns.
    original_join = base.parts.join
    def cached_join(*args):
        with patch.object(ball.B, '__pow__', lru_cache(maxsize=4096)(ball.B.__pow__)):
            return original_join(*args)
    with patch.object(base.parts, 'join', cached_join):
        A, b = rigorous_join(A1, stages, B, S, rho, H, marks, a, d, K=17, e=14)
    c = [sum(row, ball.Q(0)) for row in A]
    defect = 35 * sum((w*power(x,34) for w,x in zip(b,c)), ball.Q(0)) - 1
    assert nonzero(defect)
    print('Coefficient maxima |A| and |b|, approximately:', ball.lg(max(v.mag() for row in A for v in row)), ball.lg(max(v.mag() for v in b)), flush=True)
    assert len(b)==143
    scale = 10**22
    lo = F((defect.m-defect.r)*scale//ball.ONE-1,scale)
    hi = F((defect.m+defect.r)*scale//ball.ONE+1,scale)
    assert lo>0 or hi<0
    print(f'Order-35 bush in ({float(lo):.12g}, {float(hi):.12g}).',flush=True)
    dest = output or ROOT/'search/solutions'/f's{len(b)}_p34_dense18_1.txt'
    export_tableau(dest, A, b, lo, hi)


def export_tableau(dest, A, b, lo, hi):
    lines = []
    worst = F(0)
    with localcontext() as ctx:
        ctx.prec = 190
        scale = Decimal(ball.ONE)
        for i,row in enumerate([*A,b],1):
            for j,v in enumerate(row,1):
                if i<=len(b) and not base.nz(v):
                    continue
                key = f'a {i} {j}' if i<=len(b) else f'b {j}'
                printed = format(Decimal(v.m)/scale,'.149e') if v.m else '0'
                delta = (v-ball.Q(printed)).mag()
                worst = max(worst,F(delta,max(ball.ONE,abs(v.m)-v.r)))
                lines.append(f'{key} {printed}')
    # Round the error bound up to a power of ten using exact arithmetic.
    exponent = 0
    while worst < F(1,10**(exponent+1)):
        exponent += 1
    assert exponent>=60
    header = [f'# {len(b)}-stage explicit RK method of classical order 34 for nonlinear systems.',
              '# Real algebraic coefficients specified by cgpt/order34/build.py.',
              f'# Scaled error of each stored decimal < 1e-{exponent}; unlisted entries are exactly zero.',
              f'# Normalized order-35 bush defect in ({lo}, {hi}).']
    dest.write_text('\n'.join(header+lines)+'\n')
    print(f'All printed coefficients have certified scaled error < 1e-{exponent}.', flush=True)


if __name__=='__main__':
    seed_folder = Path(sys.argv[1])
    with patch.object(base,'source',lambda q: prior.seed(seed_folder,q)):
        build(Path(sys.argv[2]) if len(sys.argv)>2 else None)
