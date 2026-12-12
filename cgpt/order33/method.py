"""Construct and enclose a classical order-33 explicit Runge--Kutta tableau."""
from fractions import Fraction as F
from functools import lru_cache
import argparse
from pathlib import Path
import sys
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / 'order27'))
import construct as base
from construct import ball, ev, ft, fJ, integ, nonzero, power, tx, unitrow
from export import rigorous_join
from decimal import Decimal, localcontext
from moments import MomentSystem, linear

ball.P = 2600
ball.ONE = 1 << ball.P


def seed(folder, q):
    size, exp = {14:(25,194),18:(39,179)}[q]
    filename = folder/f'seed{q}.txt'
    A = [[ball.Q(0) for _ in range(size)] for _ in range(size)]
    b = [ball.Q(0) for _ in range(size)]
    seen = set()
    for line in filename.read_text().splitlines():
        if not line or line.startswith('#'):
            continue
        kind, *coords, value = line.split()
        i, *col = [int(s) - 1 for s in coords]
        assert 0 <= i < size and (kind, *coords) not in seen
        seen.add((kind, *coords))
        center = F(value)
        v = ball.Q(center)
        v.r += ball.Q(F(1, 10**exp)).mag()
        if kind == 'a':
            j, = col
            assert 0 <= j < i
            A[i][j] = v
        else:
            assert kind == 'b' and not col
            # The seed join puts no weight on stages 2 through 14.
            if q == 18 and 1 <= i <= 13:
                assert v.has0()
                v = ball.Q(0)
            b[i] = v
    assert len(seen) == size * (size + 1) // 2
    return A, b, [sum(row, ball.Q(0)) for row in A]


def predictor(control):
    S = MomentSystem(18, False)
    degrees = [11] + [12]*2 + [13]*3 + [14]*4 + [15]*6
    S.generic(degrees)
    print("Generic predictor rows complete", flush=True)
    first = [F(t, 23) for t in (2, 6, 10, 13, 17, 21)]
    square = [F(1)]
    for y in [F(0),F(1)]+first:
        square = tx(tx(square,y),y)
    xi = sum(v/F(i+2) for i,v in enumerate(square))/sum(v/F(i+1) for i,v in enumerate(square))
    assert xi == F(1,2)
    kernel_primitive = tx(square,xi)
    value = lambda x: sum(v*x**i for i,v in enumerate(kernel_primitive))
    assert value(xi)==0 and value(F(4,23))!=0
    nodes = first + [F(4,23) if control else xi, F(8,23), F(19,23)]
    assert 0 < xi < 1 and len(set(nodes)) == 9
    print('Seventh interior node:', nodes[6], '(prepared)' if control else '(by symmetry)', flush=True)
    k = 16
    E = [ev(y, k) for y in nodes]
    H = [integ(y, k) for y in nodes]
    for m in range(7 if control else 6, 0, -1):
        x = F(7 + (31*m) % 83, 101)
        opts = H[:m] + E[:m-1]
        S.prepare(x, k, opts, m-1)
    marks = [(F(1), 39)]
    for i,y in enumerate(nodes):
        if i==6 and not control:
            assert len(S.U(k))==1
        if i==7:
            assert not S.U(k)
        S.stage(y, k+1, ev(y, k+1))
        marks.append((y, S.n-1))
    assert not S.U(k) and all(nonzero(z) for z in S.z)
    B = [[v*z for v,z in zip(unitrow(S,k,i), S.z)] for i in range(k+1)]
    A = [[v*z/S.z[i] for v,z in zip(row, S.z)] for i,row in enumerate(S.A)]
    return A, marks, B


def adjoint(marks,d):
    e, I = 14, 7
    S = MomentSystem(14, True)
    S.generic([9]+[10]*2+[11]*3+[12]*4+[13]*5)
    w = [F(1)]
    for m in marks:
        w = tx(w,1-m)
    w = [(-1)**len(marks)*v for v in w]
    moments = [sum(t/F(k+j+1) for j,t in enumerate(w))/d**(k+1) for k in range(e+I+3)]
    xs = [F(j,23) for j in (3,5,8,12,15,18,21)]
    psi = [moments]
    for x in reversed(xs):
        psi.insert(0,ft(psi[0],x))
    fun = [psi[0]] + [fJ(v) for v in psi[1:]]
    prep = []
    for m in range(I,0,-1):
        opts = [v[:e+1] for v in fun[:m+1]+psi[1:m]]
        x = F(7+(31*m)%83,101)
        prep.append(S.prepare(x,e,opts,m))
    # Use every preparation row in the representation of psi[0], ensuring
    # that the final adjoint functional can have full stage support.
    assert not S.U(e-1)
    S.stage(F(61,103), e, linear([1]*(I+1),[fun[0][:e+1]]+prep))
    rho = S.row(e,fun[0][:e+1])
    for i,x in enumerate(xs,1):
        rho = S.stage(x,e+1,psi[i],prev=rho)
    assert not S.U(e) and all(nonzero(v) for v in rho)
    assert all(nonzero(1-ball.Q(d)*x-ball.Q(m)) for x in S.c for m in marks)
    return S,rho,[unitrow(S,e,i) for i in range(e+1)]


def build(control, output):
    a, d = F(17, 19), F(23, 25)
    A1, stages, B = predictor(control)
    print('Dense order 17 certified:', len(A1), 'stages including marks', flush=True)
    marks = [F(0)] + [a*x for x, _ in stages]
    assert len(set(marks))==11
    S, rho, H = adjoint(marks, d)
    print('Adjoint degree 14 certified:', S.n, 'stages,', len(marks), 'marks, 7 chain stages', flush=True)
    # The joining formula evaluates each node power in many different tableau columns.
    original_join = base.parts.join
    def cached_join(*args):
        with patch.object(ball.B, '__pow__', lru_cache(maxsize=4096)(ball.B.__pow__)):
            return original_join(*args)
    with patch.object(base.parts, 'join', cached_join):
        A, b = rigorous_join(A1, stages, B, S, rho, H, marks, a, d, K=16, e=14)
    c = [sum(row, ball.Q(0)) for row in A]
    defect = 34 * sum((w*power(x,33) for w,x in zip(b,c)), ball.Q(0)) - 1
    assert nonzero(defect)
    print('Coefficient maxima |A| and |b|, approximately:', ball.lg(max(v.mag() for row in A for v in row)), ball.lg(max(v.mag() for v in b)), flush=True)
    assert len(b)==(128 if control else 127)
    lo,hi = ('4.24e-12','4.26e-12') if control else ('-1.79e-11','-1.77e-11')
    assert (defect-ball.Q(lo)).m>(defect-ball.Q(lo)).r
    assert (ball.Q(hi)-defect).m>(ball.Q(hi)-defect).r
    assert defect.r * 10**94 < ball.ONE
    print(f'Order-34 bush in ({lo}, {hi}), enclosure radius < 1e-94.', flush=True)
    dest = output or ROOT/'search/solutions'/f's{len(b)}_p33_dense17_1.txt'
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
    assert exponent>=100
    header = [f'# {len(b)}-stage explicit RK method of classical order 33 for nonlinear systems.',
              '# Real algebraic coefficients specified by cgpt/order33/method.py.',
              f'# Scaled error of each stored decimal < 1e-{exponent}; unlisted entries are exactly zero.',
              f'# Normalized order-34 bush defect in ({lo}, {hi}).']
    dest.write_text('\n'.join(header+lines)+'\n')
    print(f'All printed coefficients have certified scaled error < 1e-{exponent}.', flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('seed_folder', type=Path)
    parser.add_argument('--control', action='store_true', help='use the separately prepared seventh evaluation')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    with patch.object(base,'source', lambda q: seed(args.seed_folder,q)):
        build(args.control,args.output)
