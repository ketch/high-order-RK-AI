"""Check the one-based coefficient file independently of the construction."""
from fractions import Fraction
from pathlib import Path
from random import Random
import sys

from flint import arb, arb_mat, ctx

ctx.prec = 4096
ctx.threads = 1


def load(path):
    stages = 266
    A = arb_mat(stages, stages)
    b = arb_mat(1, stages)
    lines = iter(line.split() for line in path.read_text().splitlines()
                 if line.strip() and not line.startswith("#"))
    for i in range(stages):
        for j in range(i):
            key, si, sj, coefficient = next(lines)
            assert (key, int(si), int(sj)) == ("a", i + 1, j + 1)
            A[i, j] = arb(coefficient)
    for j in range(stages):
        key, sj, coefficient = next(lines)
        assert (key, int(sj)) == ("b", j + 1)
        b[0, j] = arb(coefficient)
    assert next(lines, None) is None
    return A, b


def rhs(x, y, k, factors):
    """Coefficient of t^k for a vector field with all six quadratic monomials."""
    monomials = (int(k == 0), x[k], y[k],
                 sum(x[i] * x[k-i] for i in range(k+1)),
                 sum(x[i] * y[k-i] for i in range(k+1)),
                 sum(y[i] * y[k-i] for i in range(k+1)))
    return [sum(a*b for a, b in zip(row, monomials)) for row in factors]


def check(A, b, seed):
    rng = Random(seed)
    coefficients = [[rng.choice((-5, -4, -3, -2, -1, 1, 2, 3, 4, 5))
                     for _ in range(6)] for _ in range(2)]
    n = A.nrows()
    x = [[arb(0)] for _ in range(n)]
    y = [[arb(0)] for _ in range(n)]
    u, v = [Fraction(0)], [Fraction(0)]
    errors = []
    for k in range(51):
        exact = rhs(u, v, k, coefficients)
        u.append(exact[0]/(k+1))
        v.append(exact[1]/(k+1))
        slopes = arb_mat([rhs(xx, yy, k, coefficients) for xx, yy in zip(x, y)])
        endpoint = b * slopes
        error = []
        for i, value in enumerate((u[-1], v[-1])):
            target = arb(value.numerator) / value.denominator
            error.append(abs(endpoint[0, i] - target)/max(arb(1), abs(target)))
        errors.append(max(e.upper() for e in error))
        if k < 50:
            update = (A * slopes).tolist()
            for j, (dx, dy) in enumerate(update):
                x[j].append(dx)
                y[j].append(dy)
    print(f"Printed tableau, quadratic system {seed}, max scaled error through 50 "
          f"{max(errors[:50]).str(4)}, order 51 {max(error).str(5)}", flush=True)
    assert max(errors[:50]) < arb("1e-70") and max(error) > arb("1e-30")


if __name__ == "__main__":
    check(*load(Path(sys.argv[1])), int(sys.argv[2]))
