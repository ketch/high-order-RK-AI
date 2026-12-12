"""Construct, certify and export a 187-stage classical order-41 tableau."""
import json
from pathlib import Path
import sys

from layers import (Q, chain_functionals, fmpq_mat, opening, pivot_columns,
                    preparation_node, prescribed, seed_rows)

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "order39-40"))
import build as rk
import pencil

FILENAME = "s187_p41_exact_1.txt"
SCALE = Q(17, 19)
REVERSE_SCALE = Q(23, 25)
Y = [Q(2*i+1, 21) for i in range(10)]
CHAIN = [Q(i, 23) for i in (3, 5, 8, 12, 15, 18, 21, 10, 16)]


def ball(q):
    return rk.R(str(q))


class LayerSystem(rk.System):
    def __init__(self, work, reverse, stages):
        super().__init__(work, reverse)
        self.rational = seed_rows()
        row = None
        for x, k, f, continued in stages:
            row = self.stage(ball(x), k, list(map(ball, f)), previous=row if continued else None)
            self.rational.append((k, f))

    def available(self, k):
        # Layers give redundant moment rows. Select an exact basis for the
        # rational prefix before appending the subsequent certified rows.
        prefix = [(i, f[:k+1]) for i, (order, f) in enumerate(self.rational) if order >= k]
        _, indices = pivot_columns(fmpq_mat([f for _, f in prefix]).transpose())
        selected = [self.rows[prefix[j][0]] for j in indices]
        eligible = selected + [r for r in self.rows[len(self.rational):] if r[0] >= k]
        return [(f[:k+1], row) for _, f, row in eligible]

    def exact_preparation(self, options, m, index):
        x, f = prescribed(self.rational, options, m, index)
        enclosed = list(map(ball, f))
        self.stage(ball(x), 19, enclosed)
        self.rational.append((19, f))
        return enclosed


def predictor(work, stages):
    system = LayerSystem(work, False, stages)
    evaluations = [[y**j for j in range(20)] for y in Y]
    integrals = [[y**(j+1)/(j+1) for j in range(20)] for y in Y]
    assert len(system.U(18)) == 8
    for m in range(9, 0, -1):
        options = integrals[:m] + evaluations[:m-1]
        if m >= 8:
            system.exact_preparation(options, m, m-1)
        else:
            system.prepare(ball(preparation_node(m)), 19, [list(map(ball, f)) for f in options], m-1)
    indices = [0, 47]
    for i, y in enumerate(Y):
        if i == 9:
            assert not system.U(19)
        indices.append(len(system.c))
        system.stage(ball(y), 20, rk.pows(ball(y), 20), evaluation=True)
    H = system.express(19, [rk.unit(j, 20) for j in range(20)])
    for z in system.z:
        rk.chk(z)
    A = [[v*system.z[j]/system.z[i] for j, v in enumerate(r)] for i, r in enumerate(system.A)]
    B = [[v*z for v, z in zip(r, system.z)] for r in H]
    assert len(A) == 94
    return A, B, indices


def correction(work, stages, marks):
    system = LayerSystem(work, True, stages)
    psi, functions = chain_functionals(marks, REVERSE_SCALE, CHAIN)
    assert len(system.U(18)) == 8
    prepared = []
    for m in range(8, 0, -1):
        options = [g[:20] for g in functions[:m+1]+psi[1:m]]
        if m >= 7:
            f = system.exact_preparation(options, m, m)
        else:
            x, f = pencil.choose(system, 19, [list(map(ball, g)) for g in options], m,
                                 rk.kernel, rk.lincomb, rk.piv, rk.select)
            system.stage(x, 19, f)
        prepared.append(f)
    assert not system.U(18)
    base = list(map(ball, functions[0][:20]))
    system.stage(ball(Q(61, 103)), 19, rk.lincomb([rk.R(1)]*9, [base]+prepared))
    rho, = system.express(19, [base])
    for i, x in enumerate(CHAIN, 1):
        if i == 9:
            assert not system.U(19)
        rho = system.stage(ball(x), 20, list(map(ball, psi[i][:21])), previous=rho)
    H = system.express(19, [rk.unit(i, 20) for i in range(20)])
    assert len(system.c) == 93
    for v in rho:
        rk.chk(v)
    return system, rho, H


def construct(work):
    rk.setprec(6400)
    chart = json.loads((HERE / "chart.json").read_text())
    rk.CHART = chart["pivots"]
    pencil.CENTERS[19] = chart["centers"]
    stages = opening()
    marks = [Q(0), SCALE]+[SCALE*y for y in Y]
    assert len(marks) + len(CHAIN) == 21
    P, B, indices = predictor(work, stages)
    system, rho, H = correction(work, stages, marks)
    assert not rk.CHART
    A, b = rk.join(P, B, indices, list(map(ball, marks)), system, rho, H,
                   ball(SCALE), ball(REVERSE_SCALE), 19)
    assert len(A) == len(b) == 187 and all(len(row) == i for i, row in enumerate(A))
    c = [sum(row, rk.R(0)) for row in A]
    defect = 42*rk.dot(b, [x**41 for x in c])-1
    assert defect < rk.R(0)
    print("Stages: 94 predictor + 93 correction = 187.")
    print("Normalized order-42 bush defect:", defect.str(30), flush=True)
    return A, b


def export(work, A, b):
    tolerance = rk.R("2e-190")
    lines = [
        "# Explicit classical order 41, 187 stages. Exact specification in cgpt/order41/README.md.",
        "# Each decimal v differs from its exact coefficient by less than 2e-190 times max(1,abs(v)).",
    ]
    errors = []
    for i, row in enumerate([*A, b]):
        for j, entry in enumerate(row):
            decimal = rk.mid(entry).str(275, False)
            value = rk.R(decimal)
            error = abs(entry-value)/max(rk.R(1), abs(value))
            assert error < tolerance
            errors.append(error)
            key = f"b {j+1}" if i == len(A) else f"a {i+1} {j+1}"
            lines.append(f"{key} {decimal}")
    print("Largest scaled export error (upper bound, rounded for display):", rk.small(rk.biggest(errors)))
    (work / FILENAME).write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    # The exact rational layer preparations contain integers longer than 4300 digits.
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    work = Path(sys.argv[1])
    export(work, *construct(work))
