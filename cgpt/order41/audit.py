"""Test the exported decimals independently of the construction and pivot choices."""
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "order39-40"))
from audit import check, series_test


def audit(path):
    stages, order = 187, 41
    check(order, stages, path, Fraction(2, 10**190), -1)
    getcontext().prec = 320
    A = [[] for _ in range(stages)]
    b = [None] * stages
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        key, index, *fields = line.split()
        value = Decimal(fields[-1])
        if key == "a":
            if value:
                A[int(index) - 1].append((int(fields[0]) - 1, value))
        else:
            b[int(index) - 1] = value
    max_a = max(abs(x) for row in A for _, x in row)
    print(f"Largest |a| and |b|: {max_a:.4E}, {max(map(abs, b)):.4E}", flush=True)
    for seed in (17, 43, 101):
        series_test(A, b, order, seed)


if __name__ == "__main__":
    audit(Path(sys.argv[1]))
