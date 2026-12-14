"""Realizer for the build (check B, order 60): exact System for everything except the preparations,
whose data are defined implicitly (ringla.prep) and represented here in the selection ring
Z/1000000007, which the recipe also uses to choose pivots.  Recorded per preparation: the exact trial
functionals T and the choices (ids, cols, cpicks).  Evaluation and chain stages have exact moment
rows; their g-combinations are derived from the preparation weights (recorded as recipes).
"""
from flint import fmpq as Q

from ringla import prep as ring_prep
from verify_gen import ModP

SEL = ModP(1000000007)


class RRealizer:
    def __init__(self, s, K, vmin, name):
        self.s, self.K, self.vmin, self.name = s, K, vmin, name
        self.R = SEL
        assert all(s.v[j] >= vmin for j in range(len(s.k)) if s.k[j] >= K - 1)
        self.order = [j for j in range(len(s.k)) if s.k[j] >= K - 1 and s.v[j] >= vmin]
        self.rows = {j: [self.R(t) for t in s.f[j][:min(K, s.k[j]) + 1]] for j in self.order}
        self.deg = {j: s.k[j] for j in self.order}
        self.evals = {}
        self.specs = {}            # stage index -> spec (prep / eval / chain)
        self.weights = {}          # prep stage index -> weights a in the selection ring
        self.cert = []

    def _append(self, x, k, f_exact, f_ring, v, kind, spec, g=None, m=None):
        s = self.s
        s._add(x, k, f_exact, v, g, m)
        i = len(s.k) - 1
        s.kind[i] = kind
        self.order.append(i)
        self.rows[i] = f_ring
        self.deg[i] = k
        self.specs[i] = spec
        return i

    def prep(self, x, T):
        k = self.K
        Tr = [[self.R(t) for t in row] for row in T]
        res = ring_prep(self.R, self.rows, self.order, self.deg, k, x, Tr)
        ch = res['choices']
        v = min([k + 1] + [self.s.v[j] for j in ch['ids']])     # conservative: all rows of the basis
        if not self.s.linear:
            assert 2 * v >= k + 1 and v >= self.vmin
        spec = {'kind': 'prep', 'T': [[str(t) for t in row] for row in T],
                'ids': ch['ids'], 'cols': ch['cols'], 'cpicks': ch['cpicks']}
        i = self._append(x, k, None, res['f'], v, 'prep', spec)
        self.weights[i] = res['a']
        self.cert.append({'stage': i, 'x': str(x), 'k': k, 'q': len(T), 'rank': len(ch['cols']),
                          'free': len(ch['free']), 'residual_rows': 2 * len(ch['free'])})
        return i

    def finish_predict(self, ys, prep_nodes):
        """prep_nodes: the nodes for the preparations in the order j = n-1, ..., 0."""
        k = self.K
        n = len(ys)
        ints = [[t / (i + 1) for i, t in enumerate([y ** j for j in range(k + 2)][1:])] for y in ys]
        es = [[y ** j for j in range(k + 1)] for y in ys]
        preps = {}
        for j, x in zip(reversed(range(n)), prep_nodes):
            preps[j] = self.prep(x, [ints[j]] + ints[:j] + es[:j])
        evals = []
        for j, y in enumerate(ys):
            f = [y ** i for i in range(k + 2)]
            i = self._append(y, k + 1, f, [self.R(t) for t in f], k + 2, 'eval',
                             {'kind': 'eval', 'block': self.name, 'j': j}, None, [])
            self.evals[y] = i
            evals.append(i)
        return {'ys': [str(y) for y in ys], 'preps': [preps[j] for j in range(n)], 'evals': evals}
