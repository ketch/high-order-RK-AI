"""Exact 348-stage order-60 construction, including its characteristic-zero certificate."""
import sys
from pathlib import Path
from flint import ctx
from preparations import Realizer, Pair
from moments import Engine, Q, Ji, ev, extend, initial, layer, mult, terminal
from tableau import mix, join, B, BM

HERE = Path(__file__).resolve().parent
ctx.prec = 6144
ctx.threads = 1

class Grid(Engine):

    def __init__(self, seed):
        super().__init__(seed)
        self.draw = 0

    def node(self):
        while True:
            self.draw += 1
            x = Q(self.draw, 181)
            if x not in self.nodes:
                return x


def check(s, begin):
    for i in range(begin, len(s.rows)):
        k, f, v = s.rows[i]
        g, m = s.moves[i]
        assert len(f) == k+1 and 0 < v <= k+1
        assert s.linear or 2 * v >= k + 1
        for target, weights, threshold in [(Ji(f), g, 0), (mult(f, s.nodes[i]), m, v)]:
            assert all((0 <= j < i and s.rows[j][0] >= k - 1 and (s.v[j] >= threshold) for j, w in weights))
            assert all((sum((w * s.rows[j][1][a] for j, w in weights), Q(0)) == t for a, t in enumerate(target)))


def lower():
    """Reach dense order 14 and retain five marked evaluations."""
    start, m = 41, 4
    s = Grid(3)
    initial(s, Path(__file__).with_name('open6.json'))
    for g in [(7,8,2), (8,8,1), (8,9,2), (8,10,3), (9,11,3),
              (9,12,4), (10,13,4), (11,13,4), (12,13,3)]:
        layer(s, *g, 7)
    assert len(s.rows) == start, (len(s.rows), start)
    check(s, 1)
    r = Realizer(s, 13, 7)
    ys = [Q(i, 31) for i in range(1, m + 1)]
    r.finish_predict(ys, s.node)
    reuse = {Q(0): 0, **r.evals}
    nodes = r.nodes
    A, H, ids = r.predictor(list(reuse), reuse)
    print(f'Dense order 14: {len(A)} stages and {len(ys)+1} reusable marks.', flush=True)
    return (A, H, ids, nodes)


def bridge(A, H, ids, nodes):
    """Use the 14 dense coefficient rows for integration and the marks for multiplication."""
    s = Grid(31)
    s.draw = 60
    rows = [None] * len(A)
    rows[0] = [B(1)]
    z = [B(1)] * len(A)
    assert not set(range(1, 15)).intersection(ids)
    for j in range(1, len(A)):
        if j in ids:
            s.append(nodes[j], 14, ev(nodes[j], 14), 15, None, None)
            rows[j] = [B(0)] * j + [B(1)]
        elif j <= 14:
            s.append(nodes[j], 13, [Q(int(i == j - 1)) for i in range(14)], 0, None, None)
            rows[j] = H[j - 1]
        else:
            s.append(nodes[j], 0, [Q(0)], 0, None, None)
            rows[j] = []
    return (s, (A, rows, z))


def rest(s, physical):
    """Realize upper stages on the physical lower tableau and its dense rows."""
    A, R, z = physical
    for i in range(len(A), len(s.nodes)):
        x = s.nodes[i]
        f = s.rows[i][1]
        g, m = s.moves[i]
        gg = mix(g, R, i)
        mm = mix(m, R, i)
        assert all(t.is_zero() or s.v[j] >= s.v[i] for j, t in enumerate(mm))
        for j, y in enumerate(s.nodes[:i]):
            if y == x:
                assert mm[j].is_zero()
            else:
                mm[j] /= B(x - y)
        a = gg[:]
        for j, w in enumerate(mm):
            if not w.is_zero():
                for h, v in enumerate(A[j]):
                    a[h] += w * v
        A.append(a)
        R.append([-t for t in mm] + [B(1)])
        z.append(B(f[0]) + sum((t * w for t, w in zip(mm, z))))
    return (A, R, z)


def predictor():
    """Extend the dense output to order 29 and retain eight marks."""
    start, m = 152, 7
    a, h, ids, nodes = lower()
    assert len(a) == 49 and len(ids) == 5
    s, phys = bridge(a, h, ids, nodes)
    initiallen = len(s.nodes)
    for g in [(14, 14, 3), (14, 14, 1), (15, 15, 1), (15, 15, 2), (15, 16, 2), (15, 17, 3)]:
        layer(s, *g, 15)
    assert len(s.rows) == 61
    extend(s, s.rows[-1][0], 28, 15, s.rows[-1][1], lambda: len(s.rows) == start)
    check(s, initiallen)
    r = Realizer(s, 28, 15, rest(s, phys))
    ys = [Q(i + 1, 37) for i in range(m)]
    r.finish_predict(ys, s.node)
    reuse = {Q(0): 0, **r.evals}
    print(f'Dense order 29: {len(r.A)} stages and {len(reuse)} reusable marks.', flush=True)
    assert len(r.nodes) == 166 and len(reuse) == 8
    return (r, reuse)


def correction_prefix():
    u = 6
    s = Grid(29)
    s.linear = True
    initial(s, HERE.parent / 'order50' / 'initial.json', True)
    groups = [(6,6,1), (6,7,2), (7,7,1), (7,8,2)]
    for g in groups:
        layer(s, *g, 0)

    def stop():
        return 29 - len(s.space(28, 0)[1].ids) <= u
    extend(s, s.rows[-1][0], 29, 0, s.rows[-1][1], stop)
    print('Correction prefix: %d stages, degree-28 codimension %d.' % (len(s.rows), u), flush=True)
    check(s, 1)
    return s


def complete(s, ms, I):
    k = 29
    d = Q(23, 25)
    r = Realizer(s, k, 0)
    xs = [Q(3 * i + 7, 89) for i in range(I)]
    xp = [Q(3 * i + 5, 113) for i in range(I + 1)]
    assert not set(xs + xp).intersection(s.nodes) and len(set(xs + xp)) == 2 * I + 1
    ps = [terminal(ms, d, k + I)]
    for x in reversed(xs):
        ps.insert(0, mult(ps[0], x))
    fs = [ps[0][:k + 1]] + [Ji(f[:k + 2]) for f in ps[1:]]
    source = {}
    for j in reversed(range(1, I + 1)):
        source[j] = r.prep(xp[j], [fs[j]] + fs[:j] + [f[:k + 1] for f in ps[1:j]])
    bottom, w = r.prep(xp[0], [fs[0]])
    rep = [{bottom: B(1)}]
    last = bottom
    chain = []
    for j, x in enumerate(xs, 1):
        pre, w = source[j]
        g = {pre: B(1)}
        for h in range(j):
            for a, v in rep[h].items():
                g[a] = g.get(a, B(0)) - w.b[0, 1 + h] * v
        for h, a in enumerate(chain):
            g[a] = g.get(a, B(0)) - w.b[0, 1 + j + h]
        rep.append(g)
        last = r.append(x, k + 1, Pair.of([ps[j][:k + 2]]), list(g.items()), [(last, B(1))])
        chain.append(last)
    ids, L, cols, inv = r.basis(k)
    assert len(cols) == k + 1, (len(cols), len(r.nodes))
    raw = BM([[r.R[j][i] if i <= j else B(0) for i in range(len(r.nodes))] for j in ids])
    H = (inv.b * raw).tolist()
    rho = r.R[-1]
    assert all((v.is_zero() or not v.contains(0) for v in rho))
    zero = [(j+1, str(r.nodes[j])) for j, v in enumerate(rho) if v.is_zero()]
    print(f'Correction: {len(r.A)} stages; terminal zeros (one-based stage, node) {zero}.', flush=True)
    return (r.A, r.nodes, r.z, rho, H, d)


def whole(pred, c, I):
    r, reuse = pred
    ms = list(reuse)
    d = Q(23, 25)
    assert len(c.rows) == 152 and I == 7
    required = [Q(3, 55), Q(8, 113)]
    ms.extend(1 - d*x for x in required)
    for i in range(1, 100):
        if len(ms) == 30-I:
            break
        y = Q(2*i+1, 83)
        if y not in ms:
            ms.append(y)
    assert len(ms) == len(set(ms)) == 23
    data = complete(c, ms, I)
    assert [x for x, t in zip(data[1], data[3]) if t.is_zero()] == required
    P, H, ids = r.predictor(ms, reuse)
    assert len(P) == 181 and len(data[0]) == 167
    print('join', len(P), len(data[0]), flush=True)
    A, b = join(P, H, ids, ms, *data)
    cs = [sum(row, B(0)) for row in A]
    nodes = r.nodes + [y for y in ms if y not in reuse] + [1 - d * x for x in reversed(data[1])]
    assert len(b) == len(A) == len(nodes) == 348 and all(((x - B(y)).contains(0) for x, y in zip(cs, nodes)))
    assert all(len(row) == i for i, row in enumerate(A))
    for k in range(61):
        bush = (k + 1) * sum((w * x ** k for w, x in zip(b, cs))) - 1
        if k < 60:
            assert bush.contains(0), (k, bush)
    assert not bush.contains(0)
    print('order 61 bush', bush.str(30), 'largest', max((float(abs(t).mid()) for row in A for t in row)), max((float(abs(t).mid()) for t in b)), flush=True)
    return (A, b)


def export(A, b, file):
    n = len(b)
    with Path(file).open('w') as f:
        print(f'# Explicit rational RK method of classical order 60 in {n} stages. Exact recipe in cgpt/order60/README.md.', file=f)
        print('# A printed decimal v has error below 1e-650 times max(1,abs(v)).', file=f)
        for i, row in enumerate([*A, b]):
            for j, v in enumerate(row):
                dec = v.mid().str(680, radius=False)
                ball = B(dec)
                assert abs(v - ball) < B('1e-650') * max(B(1), abs(ball)), (i, j)
                name = f'a {i + 1} {j + 1}' if i < n else f'b {j + 1}'
                print(name, dec, file=f)

if __name__ == "__main__":
    export(*whole(predictor(), correction_prefix(), 7), sys.argv[1])
