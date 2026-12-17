"""Verify the three real roots and enclose the tableau. Python standard library only.
Usage: python3 evaluate.py [--digits 110] [--output tableau.txt]
"""
import argparse
from fractions import Fraction
from operator import add, sub, mul, truediv
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]/'realization/checks/one_more_order12_nonlinear'))
import ball

OPS = {'+': add, '-': sub, '*': mul, '/': truediv}


class Circuit:
    def __init__(self, path):
        self.nodes, self.roots, self.outputs = [], {}, {}
        for line in path.read_text().splitlines():
            if not line or line.startswith('#'):
                continue
            op, *args = line.split()
            if op == 'P':
                self.p = list(map(int, args))
            elif op == 'root':
                self.roots[args[0]] = tuple(map(Fraction, args[1:]))
            elif op == 'out':
                self.outputs[args[0]] = int(args[1])
            elif op in OPS:
                i, j = map(int, args)
                assert 0 <= i < len(self.nodes) and 0 <= j < len(self.nodes)
                self.nodes.append((op, i, j))
            elif op == 'input':
                self.nodes.append((op, args[0]))
            elif op == 'const':
                self.nodes.append((op, Fraction(args[0])))
            else:
                raise ValueError(op)

    def evaluator(self, names, Q):
        end = [self.outputs[name] for name in names]
        needed = set(end)
        for i in range(max(end), -1, -1):
            if i in needed and self.nodes[i][0] in OPS:
                needed.update(self.nodes[i][1:])
        instructions = [(i,self.nodes[i]) for i in sorted(needed)]
        def evaluate(inputs):
            vals = [None]*(max(end)+1)
            for i, (op, *args) in instructions:
                if op == 'input':
                    vals[i] = inputs[args[0]]
                elif op == 'const':
                    vals[i] = Q(args[0])
                else:
                    vals[i] = OPS[op](vals[args[0]], vals[args[1]])
            return [vals[i] for i in end]
        return evaluate


def enclosing(lo, hi):
    return ball.B((lo+hi)//2, (hi-lo+1)//2)


def isolate(name, function, interval, goal):
    lo, hi = [ball.Q(v) for v in interval]
    X = enclosing(lo.m-lo.r, hi.m+hi.r)
    f_lo, f_hi = function(lo), function(hi)
    assert not f_lo.has0() and not f_hi.has0() and f_lo.m*f_hi.m < 0, name
    grad = function(ball.variables([X])[0]).g[0]
    assert not grad.has0(), (name,'derivative contains zero')
    print(f'{name}: endpoint signs {1 if f_lo.m>0 else -1:+d}, {1 if f_hi.m>0 else -1:+d}; '
          f'derivative sign {1 if grad.m>0 else -1:+d}')
    for _ in range(18):
        center = X.mid()
        grad = function(ball.variables([X])[0]).g[0]
        N = center-function(center)/grad
        left, right = max(X.m-X.r, N.m-N.r), min(X.m+X.r, N.m+N.r)
        assert left <= right
        X = enclosing(left, right)
        if X.r <= goal:
            return X
    raise ArithmeticError(f'precision insufficient to refine {name}')


def certified(C, digits):
    # Use extra precision for the conditioning of the equations and the
    # successive extensions. The decimal output test below bounds rounding too.
    ball.P = max(1600, 4*(digits+200))
    ball.ONE = 1 << ball.P
    def poly(x):
        result = ball.Q(C.p[0])
        for k in C.p[1:]:
            result = result*x+k
        return result
    unit = lambda n: ball.ONE//10**n
    d = isolate('d', poly, C.roots['d'], unit(digits+150))
    zfn = C.evaluator(['quadratic'], ball.Q)
    z = isolate('z', lambda v:zfn({'d':d,'z':v})[0], C.roots['z'], unit(digits+100))
    hfn = C.evaluator(['tail'], ball.Q)
    h = isolate('h', lambda v:hfn({'d':d,'z':z,'h':v})[0], C.roots['h'], unit(digits+55))
    names = list(C.outputs)
    values = C.evaluator(names, ball.Q)({'d':d, 'z':z, 'h':h})
    out = dict(zip(names,values))
    for i in range(1,20):
        row = sum((out[f'a{i}_{j}'] for j in range(1,i)),ball.Q(0))
        assert (row-out[f'c{i}']).has0()
    defect = ball.Q(Fraction(-1,13))
    for i in range(1,20):
        power = ball.Q(1)
        for _ in range(12):
            power *= out[f'c{i}']
        defect += out[f'b{i}']*power
    assert not defect.has0()
    lower, upper = Fraction('-8.843e-8'), Fraction('-8.841e-8')
    assert lower < Fraction(defect.m-defect.r, ball.ONE)
    assert Fraction(defect.m+defect.r, ball.ONE) < upper
    print('order-13 star defect strictly between -8.843e-8 and -8.841e-8')
    return out


def decimal(value, digits):
    scale = 10**digits
    n = (value.m*scale+ball.ONE//2)//ball.ONE
    assert abs(value.m*scale-n*ball.ONE)+value.r*scale < ball.ONE
    whole, frac = divmod(abs(n),scale)
    return ('-' if n < 0 else '')+str(whole)+'.'+str(frac).zfill(digits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--digits', type=int, default=110)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.digits < 1:
        parser.error('--digits must be positive')
    C = Circuit(HERE/'rk12_19_exact.txt')
    out = certified(C,args.digits)
    rows = []
    for i in range(1,20):
        for j in range(1,i):
            rows.append(f'a {i} {j} '+decimal(out[f'a{i}_{j}'],args.digits))
    for i in range(1,20):
        rows.append(f'b {i} '+decimal(out[f'b{i}'],args.digits))
    print(f'{len(rows)} coefficients enclosed to absolute error < 1e-{args.digits}')
    if args.output:
        args.output.write_text('# Algebraic RK(19,12) rounded to decimal, absolute error < '
                               f'1e-{args.digits}. Source: rk12_19_exact.txt\n'+'\n'.join(rows)+'\n')


if __name__ == '__main__':
    main()
