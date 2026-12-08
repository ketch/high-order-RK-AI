"""Verify the dense nonlinear order lift on rooted trees over a prime field."""
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] /
                       "realization/checks/quadratic_construct"))
from core import P, closure, inv, mm, solve_row
from pipeline import build
from trees import trees


def powers(nodes, count):
    return np.array([[pow(int(x), j, P) for j in range(count)] for x in nodes],
                    dtype=np.int64)


def linear_sweep(p):
    A = build(p - 1, True, 77 + p).full()
    level = closure(A, p - 1)[-1]
    B = np.zeros((p + 1, len(A)), dtype=np.int64)
    for j in range(1, p + 1):
        B[j] = solve_row(level, len(A), [0] * (j - 1) + [inv(j)], None, False)
    return A, B


def lift(old_A, old_B, p):
    A, B = linear_sweep(p)
    nodes = A.sum(axis=1) % P
    q = len(old_B) - 1
    derivative = old_B[1:] * np.arange(1, q + 1)[:, None] % P
    slopes = mm(powers(nodes, q), derivative)
    cross = (mm(powers(nodes, q + 1), old_B) - mm(A, slopes)) % P
    old_output = np.zeros((p + 1, len(old_A)), dtype=np.int64)
    old_output[:q + 1] = old_B
    combined = np.block([[old_A, np.zeros((len(old_A), len(A)), dtype=np.int64)],
                         [cross, A]])
    assert np.array_equal(combined.sum(axis=1)[len(old_A):] % P, nodes)
    return combined, np.hstack(((old_output - mm(B, slopes)) % P, B))


def failures(A, B, p):
    stage_weights = []
    failed = [0] * (p + 1)
    for n, children, gamma, _ in trees(p):
        x = np.ones((len(A), 1), dtype=np.int64)
        for child in children:
            x = x * stage_weights[child] % P
        expected = np.zeros(len(B), dtype=np.int64)
        expected[n] = inv(gamma)
        failed[n] += int(not np.array_equal(mm(B, x)[:, 0], expected))
        stage_weights.append(mm(A, x))
    return failed[1:]


if __name__ == "__main__":
    A = np.zeros((0, 0), dtype=np.int64)
    B = np.zeros((1, 0), dtype=np.int64)
    for p in (2, 4, 10):
        raw_A, raw_B = linear_sweep(p)
        A, B = lift(A, B, p)
        corrected = failures(A, B, p)
        print(p, len(A), "raw failures", failures(raw_A, raw_B, p),
              "corrected failures", corrected)
        assert not any(corrected)
