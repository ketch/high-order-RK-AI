# Checker B: residuals of the linear (word) order conditions b^T W(A,C) e = int_0^1 W(J,t)1 dt,
# for random words W of each length L <= p (L = p must fail for an order-p method).
# Usage: python wordres_b.py METHOD_FILE ORDER DPS [SAMPLES]
import sys
import os
import random
import mpmath as mp
from mpmath import mpf
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from spans_b import load, matvec


def main():
    fn, p, dps = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    ns = int(sys.argv[4]) if len(sys.argv) > 4 else 200
    mp.mp.dps = dps
    A, b, c = load(fn)
    n = len(b)
    rng = random.Random(1)
    print(f'# {fn}: p = {p}, n = {n}; max |b^T W e - int W| over {ns} random words per length')
    for L in list(range(1, p + 1)):
        worst = mpf(0); wrel = mpf(0)
        for _ in range(ns):
            w = [rng.choice('AC') for _ in range(L)]
            v = [mpf(1)] * n
            poly = [Fraction(1)]
            for let in reversed(w):           # W = w[0] w[1] ... applied right to left
                if let == 'A':
                    v = matvec(A, v); poly = [Fraction(0)] + [x / (i + 1) for i, x in enumerate(poly)]
                else:
                    v = [ci * x for ci, x in zip(c, v)]; poly = [Fraction(0)] + poly
            exact = sum(x / (i + 1) for i, x in enumerate(poly))
            ex = mpf(exact.numerator) / exact.denominator
            err = abs(mp.fdot(b, v) - ex)
            worst = max(worst, err); wrel = max(wrel, err / abs(ex))
        print(f'  L = {L:2d}: absolute {mp.nstr(worst, 3)}, relative to |int W| {mp.nstr(wrel, 3)}')


if __name__ == '__main__':
    main()
