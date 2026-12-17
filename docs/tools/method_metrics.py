"""Reproduce the explicit-method comparisons in docs/methods.md (Python 3)."""
from decimal import Decimal, localcontext
from pathlib import Path

SOLUTIONS = Path(__file__).resolve().parents[2] / 'search' / 'solutions'
METHODS = [
    (19, 12, 'balanced'), (19, 12, 'minerr'), (19, 12, 'smallcoef'),
    (22, 13, 'first'), (25, 14, 'first'), (25, 14, 'small'),
]


def load(path, stages):
    A = [[] for _ in range(stages)]
    b = [Decimal(0)] * stages
    for line in path.read_text().splitlines():
        words = line.split()
        if not words or words[0].startswith('#') or words[0] == 'c':
            continue
        if words[0] == 'a':
            _, i, j, value = words
            A[int(i) - 1].append((int(j) - 1, Decimal(value)))
        elif words[0] == 'b':
            _, i, value = words
            b[int(i) - 1] = Decimal(value)
        else:
            raise ValueError(line)
    return A, b


def errors(A, b, p):
    """Enumerate rooted trees through order p + 1 using the recurrence in
    realization/one_more/order12_opt/errnorm.py, with decimal arithmetic.
    """
    trees = []  # (order, density, symmetry, A Phi), sorted by order
    counts = [0]  # number of trees through each order

    def forests(size, stop, last=None, copies=0):
        # Descending IDs enumerate each multiset of children once. The kth
        # copy of a child contributes an extra factor k to the symmetry.
        if size == 0:
            yield 1, 1, [Decimal(1)] * len(b)
            return
        for i in range(min(counts[size], stop)):
            order, gamma, sigma, v = trees[i]
            k = copies + 1 if last == i else 1
            for g, s, w in forests(size - order, i + 1, i, k):
                yield gamma * g, sigma * k * s, [x * y for x, y in zip(v, w)]

    worst = squared = Decimal(0)
    for q in range(1, p + 2):
        for g, sigma, phi in forests(q - 1, len(trees)):
            gamma = q * g
            residual = gamma * sum(x * y for x, y in zip(b, phi)) - 1
            if q <= p:
                worst = max(worst, abs(residual))
                v = [sum((a * phi[j] for j, a in row), Decimal(0)) for row in A]
                trees.append((q, gamma, sigma, v))
            else:
                squared += (residual / (gamma * sigma)) ** 2
        counts.append(len(trees))
    return worst, squared.sqrt()


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 140
        for stages, p, name in METHODS:
            filename = f's{stages}_p{p}_realization_{name}.txt'
            A, b = load(SOLUTIONS / filename, stages)
            a = [value for row in A for _, value in row]
            c = [sum(value for _, value in row) for row in A]
            worst, norm = errors(A, b, p)
            print(filename, f'max |a| = {max(map(abs, a)):.5g}, max |b| = {max(map(abs, b)):.5g},',
                  f'c in [{min(c):.5f}, {max(c):.5f}],',
                  f'C{p+1} = {norm:.5e}, max |gamma b.Phi - 1| through order {p} = {worst:.2e}',
                  flush=True)
