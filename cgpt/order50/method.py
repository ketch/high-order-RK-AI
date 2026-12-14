"""Construct and certify the rational tableau, then export its coefficients."""
import json
from pathlib import Path
import sys

from flint import arb

from moments import (Engine, Q, J, Ji, U, dot, front, initial, layer, marks,
                     mult, pipe_terminal, pmul, terminal, zeros)
from tableau import assemble, interpolate, join, mix

FILENAME = "s266_p50_rational_1.txt"
SCALE = Q(23, 25)
DEGREE = 24
CHAIN_LENGTH = 5
# Reflected nodes of the ten provable zeros of the terminal signed row.
ZERO_NODES = [Q(3, 55), *[Q(i, 997) for i in (933, 140, 447, 155, 298, 938)],
              *[Q(i, 991) for i in (1, 5, 9)]]


def load_predictor(path):
    system = Engine(3)
    for x, k, f, v, g, m in json.loads(path.read_text()):
        system.append(Q(x), k, list(map(Q, f)), v,
                      [(j, Q(a)) for j, a in g], [(j, Q(a)) for j, a in m])
    return system


def check_predecessors(s):
    """Verify the sparse identities directly, without solving linear equations."""
    for i in range(1, len(s.rows)):
        k, f, v = s.rows[i]
        g, m = s.moves[i]
        assert len(f) == k+1 and 0 < v <= k+1
        assert s.linear or 2*v >= k+1
        for weights, target, threshold in [(g, Ji(f), 0), (m, mult(f, s.nodes[i]), v)]:
            assert all(0 <= j < i and s.rows[j][0] >= k-1 and s.v[j] >= threshold
                       for j, weight in weights)
            for h, value in enumerate(target):
                assert sum((a*s.rows[j][1][h] for j, a in weights), Q(0)) == value


def correction(pool):
    s = Engine(29, linear=True)
    initial(s, Path(__file__).with_name("initial.json"), linear=True)
    layer(s, 6, 6, 1, 0)
    layer(s, 6, 7, 2, 0)
    pipe_terminal(s, front(s), DEGREE, CHAIN_LENGTH, pool)
    end = len(s.rows)-1
    assert end == 124 and s.rows[end-CHAIN_LENGTH][0] == DEGREE
    expected = terminal(pool, SCALE, DEGREE+CHAIN_LENGTH)
    for i in range(end, end-CHAIN_LENGTH-1, -1):
        k, f, _ = s.rows[i]
        assert f == expected[:k+1]
        if i > end-CHAIN_LENGTH:
            assert k == DEGREE+1 and s.moves[i][1] == [(i-1, Q(1))]
            expected = mult(expected, s.nodes[i])

    for x in ZERO_NODES[-3:]:
        kernel = U(s, DEGREE-1, 0)
        free = zeros([J(u) for u in kernel] + [pmul([-x, 1], u) for u in kernel],
                     DEGREE+1)
        weights = [Q(s.rng.randint(1, 907), 911) for _ in free]
        s.stage(x, DEGREE, [dot(weights, col) for col in zip(*free)])
    assert len(s.rows) == 128 and s.full(DEGREE, 0)
    check_predecessors(s)
    A, R, z = assemble(s)
    rho = R[end] + [arb(0)]*3
    support_zeros = []
    for j, entry in enumerate(rho):
        if entry.is_zero():
            support_zeros.append(j)
        else:
            assert not entry.contains(0)
    assert [s.nodes[j] for j in support_zeros] == ZERO_NODES
    print("Correction: degree-24 rank 25, terminal row 125, three following rows. "
          "Exact zero entries (one based):", [i+1 for i in support_zeros])
    H = []
    for k in range(DEGREE+1):
        target = [Q(int(i == k)) for i in range(DEGREE+1)]
        weights = s.fit(DEGREE, 0, target)
        assert all(sum(w*s.rows[j][1][h] for j, w in weights) == target[h]
                   for h in range(DEGREE+1))
        H.append(mix(weights, R, len(R)))
    return A, s.nodes, z, rho, H, SCALE


def construct(path):
    predictor = load_predictor(path)
    check_predecessors(predictor)
    pool = [predictor.nodes[j] for j in marks(predictor, 24)]
    pool += [1-SCALE*x for x in ZERO_NODES] + [Q(i, 83) for i in (4, 7, 10, 13)]
    assert pool[0] == 0 and len(set(pool)) == len(pool) == 25-CHAIN_LENGTH
    P, beta, indices = interpolate(predictor, pool)
    adjoint = correction(pool)
    A, b = join(P, beta, indices, pool, *adjoint)
    assert len(P) == 138 and len(b) == len(A) == 266
    assert all(len(row) == i for i, row in enumerate(A))
    nodes = predictor.nodes + [x for x, i in zip(pool, indices) if i >= len(predictor.nodes)]
    nodes += [1-SCALE*x for x in reversed(adjoint[1])]
    c = [sum(row, arb(0)) for row in A]
    assert len(nodes) == len(c) and all((t-arb(x)).contains(0)
                                        for x, t in zip(nodes, c))
    for k in range(51):
        defect = (k+1)*sum(w*t**k for w, t in zip(b, c))-1
        if k < 50:
            assert defect.contains(0)
    assert not defect.contains(0)
    print("138 + 128 = 266 stages; all 50 bush conditions enclose zero.")
    print("51 b^T c^50 - 1 =", defect.str(32))
    print("Largest |a| and |b| (approx.): %.6e, %.6e" %
          (max(float(abs(t).mid()) for row in A for t in row),
           max(float(abs(t).mid()) for t in b)))
    return A, b


def export(path, A, b):
    tolerance = arb("1e-410")
    with path.open("w") as stream:
        print("# Explicit classical order 50, 266 stages. Exact rational specification in cgpt/order50/README.md.", file=stream)
        print("# Each decimal v has error below 1e-410 times max(1,abs(v)).", file=stream)
        for i, row in enumerate([*A, b]):
            for j, value in enumerate(row):
                decimal = value.mid().str(430, radius=False)
                rounded = arb(decimal)
                assert abs(value-rounded) < tolerance*max(arb(1), abs(rounded))
                key = f"b {j+1}" if i == len(A) else f"a {i+1} {j+1}"
                print(key, decimal, file=stream)
    print("Certified every exported coefficient with scaled error < 1e-410.", flush=True)


if __name__ == "__main__":
    export(Path(sys.argv[2]), *construct(Path(sys.argv[1])))
