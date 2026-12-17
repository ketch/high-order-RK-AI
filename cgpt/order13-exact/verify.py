"""Enclose the 22-stage tableau from its portable equations. Standard library only."""
from pathlib import Path
from fractions import Fraction
import argparse
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'order12-exact'))
from evaluate import Circuit, decimal, ball


def isolate(circuit,digits):
    ball.P = max(1450,4*(digits+205))
    ball.ONE = 1<<ball.P
    names = list(circuit.roots)
    n = len(names)
    evaluate = circuit.evaluator([f'eq{i+1}' for i in range(n)],ball.Q)
    box = []
    for lo,hi in circuit.roots.values():
        x,r = ball.Q((lo+hi)/2),ball.Q((hi-lo)/2)
        assert x.r==r.r==0
        box.append(ball.B(x.m,r.m))
    target = ball.ONE//10**(digits+125)
    for step in range(12):
        center = [x.mid() for x in box]
        radii = [x.r for x in box]
        fc = evaluate(dict(zip(names,center)))
        jac = [v.g for v in evaluate(dict(zip(names,ball.variables(box))))]
        inverse = ball.solve([[v.mid() for v in row] for row in jac],
                             [[ball.Q(int(i==j)) for j in range(n)]for i in range(n)])
        Y = [[v.mid() for v in row]for row in inverse]
        K, norms = [],[]
        for i,row in enumerate(Y):
            correction = center[i]-sum((y*f for y,f in zip(row,fc)),ball.Q(0))
            norm=0
            for j in range(n):
                r = int(i==j)-sum((row[k]*jac[k][j] for k in range(n)),ball.Q(0))
                norm += r.mag()
                correction += r*ball.B(0,radii[j])
            K.append(correction)
            norms.append(norm)
        # The first pass proves existence, uniqueness, and a nonsingular Jacobian.
        # On later passes the known root lies in K by the mean value theorem.
        if step==0:
            assert max(norms)<ball.ONE and all(k.inside(b) for k,b in zip(K,box))
            print('Strict Krawczyk inclusion; upper bound for ||I-YJ||_inf',ball.lg(max(norms)))
        box = K
        print('Krawczyk step', step+1, 'maximum coordinate radius',ball.lg(max(v.r for v in box)))
        if max(v.r for v in box)<target:
            return dict(zip(names,box))
    raise ArithmeticError('root refinement exceeded iteration limit')


def coefficients(circuit,root,digits):
    names = list(circuit.outputs)
    out = dict(zip(names,circuit.evaluator(names,ball.Q)(root)))
    for i in range(1,23):
        row=sum((out[f'a{i}_{j}'] for j in range(1,i)),ball.Q(0))
        assert (row-out[f'c{i}']).has0()
    entries = [(f'a {i} {j}',out[f'a{i}_{j}']) for i in range(1,23) for j in range(1,i)]
    entries += [(f'b {i}',out[f'b{i}'])for i in range(1,23)]
    rows = [name+' '+decimal(v,digits) for name,v in entries]
    witness=ball.Q(Fraction(-1,14))
    for i in range(1,23):
        power=ball.Q(1)
        for _ in range(13):
            power*=out[f'c{i}']
        witness+=out[f'b{i}']*power
    assert not witness.has0()
    print('Order-14 star defect enclosed at',decimal(witness,16),'with absolute error < 1e-16')
    print(len(rows),'tableau coefficients, each with absolute rounding error < 1e-'+str(digits))
    return out,rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--digits',type=int,default=110)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    if args.digits<1: parser.error('--digits must be positive')
    circuit=Circuit(HERE/'rk13_22_exact.txt')
    solution=isolate(circuit,args.digits)
    _,rows=coefficients(circuit,solution,args.digits)
    if args.output:
        args.output.write_text(f'# Algebraic RK(22,13) rounded with absolute error < 1e-{args.digits}\n'+'\n'.join(rows)+'\n')


if __name__=='__main__':
    main()
