"""Check A of cgpt/order39-40: numerical test [N] of the 47-stage order-20 seed in reverse orientation
(cgpt/order39-40/README.md, "The seed in both orientations"). Adapted from ../../cgpt_reduced33_38_a/code/reflection18.py
(own code of an earlier check); reads only the exported seed decimals seed20.txt (absolute error < 1e-290, written by
cgpt/exact33-34/seed20.py in a scratch copy, as in run.sh).

Tests, in fixed-point integer arithmetic with 2^-1600 resolution:
  (a) the stagewise identity b^T A = b^T (I - C), C = diag(A 1), and c_47 = 1, b_47 != 0;
  (b) b = 0 on the 17 unmarked predictor stages 2..13, 15..19 (the decimals);
  (c) for the reflected system A* = P A^T P, C* = I - P C P, z* = P b:  A* z* = C* z*, and
      1^T C*^j w(A*,C*) z* = int_0^1 t^j w(J,t)1 dt for all words with |w| + j <= 12 and for random words with
      13 <= |w| + j <= 19; control: random words with |w| + j = 20 (the identity should fail for some).
Run: python3 -I reflection20.py SEED20.txt
"""
import random
import sys
from fractions import Fraction as F

S = 1600
ONE = 1 << S


def fx(v):
    return round(F(v) * ONE)


def load(path, s=47):
    A = [[F(0)] * s for _ in range(s)]
    b = [F(0)] * s
    for line in open(path):
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'a':
            A[int(w[1]) - 1][int(w[2]) - 1] = F(w[3])
        else:
            b[int(w[1]) - 1] = F(w[2])
    return A, b


def main(path):
    s = 47
    A, b = load(path)
    c = [sum(r) for r in A]
    print(f'(a) c_47 - 1 = {float(c[-1] - 1):.3e}; b_47 = {float(b[-1]):.6e}')
    bA = [sum(b[i] * A[i][j] for i in range(s)) for j in range(s)]
    bIC = [b[j] * (1 - c[j]) for j in range(s)]
    d = max(abs(x - y) for x, y in zip(bA, bIC))
    print(f'    max_j |(b^T A)_j - (b^T (I-C))_j| = {float(d):.3e}   (max |b_j| = {float(max(map(abs, b))):.3e})')
    dead = [i for i in range(22) if i not in (0, 13, 19, 20, 21)]
    print(f'(b) max |b_j| on the 17 unmarked stages (1-based {[i+1 for i in dead]}): {float(max(abs(b[i]) for i in dead)):.3e}; smallest other |b_j| {float(min(abs(b[i]) for i in range(s) if i not in dead)):.3e}')
    P = lambda i: s - 1 - i
    As = [[fx(A[P(j)][P(i)]) for j in range(s)] for i in range(s)]
    Cs = [fx(1 - c[P(i)]) for i in range(s)]
    zs = [fx(b[P(i)]) for i in range(s)]
    Az = [sum(a * z for a, z in zip(row, zs)) >> S for row in As]
    Cz = [x * z >> S for x, z in zip(Cs, zs)]
    print(f'(c) max |A* z* - C* z*| = {float(F(max(abs(x - y) for x, y in zip(Az, Cz)), ONE)):.3e}')

    def J(p): return [F(0)] + [a / (k + 1) for k, a in enumerate(p)]
    def T(p): return [F(0)] + p
    def mom(p, j): return sum(a / (k + j + 1) for k, a in enumerate(p))

    def apply(word):
        phi, poly = zs, [F(1)]
        for ch in reversed(word):          # rightmost letter acts first
            if ch == 'A':
                phi, poly = [sum(a * p for a, p in zip(r, phi)) >> S for r in As], J(poly)
            else:
                phi, poly = [x * p >> S for x, p in zip(Cs, phi)], T(poly)
        return phi, poly

    def defect(word, j):
        phi, poly = apply(word)
        val = sum(phi)
        if j:
            val = sum(p * (x ** j >> (S * (j - 1))) for p, x in zip(phi, Cs)) >> S
        return abs(F(val, ONE) - mom(poly, j))

    worst, count = F(0), 0
    # all words with |w| + j <= 12, enumerated level by level
    level = [(zs, [F(1)])]
    for L in range(0, 13):
        for phi, poly in level:
            for j in range(0, 13 - L):
                val = sum(phi) if j == 0 else sum(p * (x ** j >> (S * (j - 1))) for p, x in zip(phi, Cs)) >> S
                worst = max(worst, abs(F(val, ONE) - mom(poly, j)))
                count += 1
        if L == 12:
            break
        level = [nx for phi, poly in level for nx in
                 (([sum(a * p for a, p in zip(r, phi)) >> S for r in As], J(poly)),
                  ([x * p >> S for x, p in zip(Cs, phi)], T(poly)))]
    print(f'    all {count} pairs (w, j) with |w| + j <= 12: max defect {float(worst):.2e}')
    rng = random.Random(2026)
    worst2, n2 = F(0), 0
    for total in range(13, 20):
        for _ in range(300):
            L = rng.randint(0, total)
            word = ''.join(rng.choice('AC') for _ in range(L))
            worst2 = max(worst2, defect(word, total - L))
            n2 += 1
    print(f'    {n2} random pairs with 13 <= |w| + j <= 19: max defect {float(worst2):.2e}')
    ctrl = []
    for _ in range(200):
        L = rng.randint(0, 20)
        word = ''.join(rng.choice('AC') for _ in range(L))
        ctrl.append(defect(word, 20 - L))
    print(f'    control, 200 random pairs with |w| + j = 20: max defect {float(max(ctrl)):.2e}, '
          f'{sum(1 for v in ctrl if v > F(1, 10**20))} of 200 above 1e-20')
    assert d < F(1, 10**250) and abs(c[-1] - 1) < F(1, 10**250)
    assert worst < F(1, 10**200) and worst2 < F(1, 10**200) and max(ctrl) > F(1, 10**15)
    print('all reflection checks passed')


if __name__ == '__main__':
    main(sys.argv[1])
