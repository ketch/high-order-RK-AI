"""Certified classical order 37 via simultaneous quadrature."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'order33'))
from runpy import run_path
import method as prior
from method import (F, nonzero, ball, base,
                    patch, power, rigorous_join, lru_cache, ROOT, Decimal, localcontext)

def quadrature_nodes(ends):
    import sympy as sp
    t = sp.Symbol('t')
    w = sp.Poly(t*sp.prod(t-sp.Rational(200*i-1,1000) for i in range(1,5)),t)
    equations = []
    for left,right,count in zip([0]+ends,ends,[6,3,2,1]):
        for k in range(count):
            row = []
            for j in range(13):
                primitive = (w*sp.Poly(t**(k+j),t)).integrate()
                row.append(primitive.eval(right)-primitive.eval(left))
            equations.append(row)
        w *= sp.Poly(t-right,t)
    M = sp.Matrix(equations)
    coeff = M[:,:12].inv()*(-M[:,12])
    poly = sp.Poly(t**12+sum(c*t**i for i,c in enumerate(coeff)),t)
    intervals = poly.intervals(eps=sp.Rational(1,10**240))
    assert len(intervals)==12
    result = []
    for (lo,hi),mult in intervals:
        assert mult==1 and lo>0 and hi<1
        lower,upper = ball.Q(F(lo)),ball.Q(F(hi))
        result.append(ball.B(lower.m,upper.m-lower.m+upper.r+lower.r))
    return result


def predictor():
    predictor20 = run_path(str(ROOT/'cgpt/order36/method36.py'))['predictor']
    A,stages,B = predictor20()
    # Keep the four degree-20 marks that enter the dense formula.
    assert len(A)==118 and all(not base.nz(x) for row in B for x in row[109:])
    A = [row[:109] for row in A[:109]]
    B = [row[:109] for row in B]
    def append(row):
        for old in A:
            old.append(ball.Q(0))
        A.append(row+[ball.Q(0)]*(len(A)+1-len(row)))
        return len(A)-1
    ends = [F(200*i-2,1000) for i in range(1,5)]
    known = [(ball.Q(0),0)]+[(ball.Q(y),idx) for y,idx in stages[:4]]
    assert [y for y,_ in stages[:4]]==[F(200*i-1,1000) for i in range(1,5)]
    for x in quadrature_nodes(ends):
        coeff = [power(x,j+1)/(j+1) for j in range(20)]
        row = [sum((c*v for c,v in zip(coeff,col)),ball.Q(0)) for col in zip(*B)]
        known.append((x,append(row)))
    def cardinal():
        basis = []
        for i,(x,idx) in enumerate(known):
            v = [ball.Q(1)]
            for j,(y,_) in enumerate(known):
                if i!=j:
                    v = [a/(x-y) for a in base.tx(v,y)]
            basis.append((idx,v))
        return basis
    marks = []
    for y in ends+[F(i,23) for i in range(1,20,2)]:
        basis = cardinal()
        row = [ball.Q(0) for _ in A]
        for idx,v in basis:
            row[idx] = sum((a*(y**(k+1)/F(k+1)) for k,a in enumerate(v)),ball.Q(0))
        idx = append(row)
        marks.append((y,idx))
        if len(known)<21:
            known.append((ball.Q(y),idx))
    assert len(known)==21
    B = [[ball.Q(0) for _ in A] for _ in range(21)]
    for idx,v in basis:
        for k,c in enumerate(v):
            B[k][idx]=c
    return A,marks,B


def build(output):
    a, d = F(17, 19), F(23, 25)
    A1, stages, B = predictor()
    print('Dense order 21 certified:', len(A1), 'stages including marks', flush=True)
    marks = [F(0)] + [a*x for x, _ in stages]
    assert len(set(marks))==15
    S, rho, H = prior.adjoint(marks, d)
    print('Adjoint degree 14 certified:', S.n, 'stages,', len(marks), 'marks, 7 chain stages', flush=True)
    # The joining formula evaluates each node power in many different tableau columns.
    original_join = base.parts.join
    def cached_join(*args):
        with patch.object(ball.B, '__pow__', lru_cache(maxsize=4096)(ball.B.__pow__)):
            return original_join(*args)
    with patch.object(base.parts, 'join', cached_join):
        A, b = rigorous_join(A1, stages, B, S, rho, H, marks, a, d, K=20, e=14)
    c = [sum(row, ball.Q(0)) for row in A]
    defect = 38 * sum((w*power(x,37) for w,x in zip(b,c)), ball.Q(0)) - 1
    assert nonzero(defect)
    print('Coefficient maxima |A| and |b|, approximately:', ball.lg(max(v.mag() for row in A for v in row)), ball.lg(max(v.mag() for v in b)), flush=True)
    assert len(b)==191
    scale = 10**22
    lo = F((defect.m-defect.r)*scale//ball.ONE-1,scale)
    hi = F((defect.m+defect.r)*scale//ball.ONE+1,scale)
    assert lo>0 or hi<0
    print(f'Order-38 bush in ({lo}, {hi}).',flush=True)
    dest = output or ROOT/'search/solutions'/f's{len(b)}_p37_dense21_1.txt'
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
    header = [f'# {len(b)}-stage explicit RK method of classical order 37 for nonlinear systems.',
              '# Real algebraic coefficients specified by cgpt/order37/method37.py.',
              f'# Scaled error of each stored decimal < 1e-{exponent}; unlisted entries are exactly zero.',
              f'# Normalized order-38 bush defect in ({lo}, {hi}).']
    dest.write_text('\n'.join(header+lines)+'\n')
    print(f'All printed coefficients have certified scaled error < 1e-{exponent}.', flush=True)


if __name__=='__main__':
    seed_folder = Path(sys.argv[1])
    with patch.object(base,'source',lambda q: prior.seed(seed_folder,q)):
        build(Path(sys.argv[2]) if len(sys.argv)>2 else None)
