"""Rational polynomial functionals for the 27 shared opening stages."""
from random import Random

from flint import fmpq as Q, fmpq_mat

# Initial degree, degree cap, number of stages.
PLAN = [
    (12, 15, 4), (13, 15, 3), (14, 15, 2), (15, 15, 1),
    (15, 16, 2), (15, 17, 3), (16, 18, 3), (16, 18, 4),
    (17, 18, 3), (18, 18, 2),
]


def pivot_columns(matrix):
    reduced, rank = matrix.rref()
    indices = [next(j for j in range(reduced.ncols()) if reduced[i, j]) for i in range(rank)]
    return reduced, indices


def kernel(rows, width):
    if rows:
        reduced, pivots = pivot_columns(fmpq_mat(rows))
    else:
        pivots = []
    vectors = []
    for j in range(width):
        if j in pivots:
            continue
        v = [Q(0)] * width
        v[j] = Q(1)
        for i, k in enumerate(pivots):
            v[k] = -reduced[i, j]
        vectors.append(v)
    return vectors


def product(p, q):
    r = [Q(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i+j] += a*b
    return r


def integral(u):
    return [Q(0)] + [v/(i+1) for i, v in enumerate(u)]


def moments(rows, degree):
    return [f[:degree+1] for order, f in rows if order >= degree]


def seed_rows():
    rows = [(99, [Q(1)] + [Q(0)]*32), (20, [Q(1)]*21)]
    return rows + [(19-j, [Q(1, i+j+1) for i in range(20-j)]) for j in range(20)]


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def opening():
    rng = Random(37)
    def draw():
        return Q(rng.randrange(1, 97), 101)

    rows, stages, used = seed_rows(), [], set()
    for start, cap, length in PLAN:
        degrees = [min(start+i, cap) for i in range(length)]
        nodes = []
        while len(nodes) < length:
            x = draw()
            if x not in used:
                nodes.append(x)
                used.add(x)
        suffix = [[Q(1)]]
        for x in reversed(nodes):
            suffix.insert(0, product([-x, Q(1)], suffix[0]))

        width = max(k+length-i for i, k in enumerate(degrees))
        constraints = [product(suffix[0], u) for u in kernel(moments(rows, start-1), start)]
        for i, k in enumerate(degrees):
            for u in kernel(moments(rows, k-1), k):
                constraints.append(product(suffix[i+1], integral(u)))
        free = kernel([u+[Q(0)]*(width-len(u)) for u in constraints], width)
        weights = [draw() for _ in free]
        psi = [dot(weights, col) for col in zip(*free)]
        for i, (x, k) in enumerate(zip(nodes, degrees)):
            f = [dot(suffix[i+1], psi[j:]) for j in range(k+1)]
            predecessors = [[v/(j+1) for j, v in enumerate(f[1:])],
                            [v-x*w for v, w in zip(f[1:], f)]]
            pool = moments(rows, k-1)
            assert fmpq_mat(pool+predecessors).rank() == fmpq_mat(pool).rank()
            if i:
                assert predecessors[1] == rows[-1][1][:k]
            stages.append((x, k, f, i > 0))
            rows.append((k, f))
    assert len(stages) == 27 and len(kernel(moments(rows, 18), 19)) == 8
    return stages


def preparation_node(m):
    return Q(115+57*m, 1031)


def prescribed(rows, options, m, index):
    """Solve both predecessor constraints exactly and normalize the distinguished coefficient."""
    x = preparation_node(m)
    constraints = []
    for u in kernel(moments(rows, 18), 19):
        for polynomial in (integral(u), product([-x, Q(1)], u)):
            constraints.append([dot(polynomial, t) for t in options])
    free = kernel(constraints, len(options))
    w = [sum((i+1)*v for i, v in enumerate(col)) for col in zip(*free)]
    assert w[index] and all(dot(c, w) == 0 for c in constraints)
    f = [dot(w, col)/w[index] for col in zip(*options)]
    print(f"Rational preparation {m}, nullity {len(free)}", flush=True)
    return x, f


def chain_functionals(marks, scale, nodes):
    poly = [Q(1)]
    for y in marks:
        poly = product(poly, [1-y, Q(-1)])
    psi = [[sum(t/(j+k+1) for k,t in enumerate(poly))/scale**j for j in range(32)]]
    for x in reversed(nodes):
        psi.insert(0, [b-x*a for a,b in zip(psi[0], psi[0][1:])])
    functions = [psi[0]] + [[v/(j+1) for j,v in enumerate(g[1:])] for g in psi[1:]]
    return psi, functions
