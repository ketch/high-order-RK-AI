"""Recover all coefficient functionals using one certified matrix inverse."""
from method import ball
from moments import pivot_columns, transpose


def coefficient_rows(system, degree):
    moments, stage_rows = zip(*system.avail(degree))
    matrix = [list(map(ball.Q, row)) for row in transpose(moments)]
    basis = pivot_columns(matrix)
    assert len(basis) == degree+1
    square = [[row[j] for j in basis] for row in matrix]
    identity = [[ball.Q(int(i == j)) for j in range(degree+1)] for i in range(degree+1)]
    weights = ball.solve(square, identity)
    return [
        [sum((w*stage_rows[j][i] for w,j in zip(column,basis) if i<len(stage_rows[j])),ball.Q(0))
         for i in range(system.n)]
        for column in transpose(weights)
    ]
