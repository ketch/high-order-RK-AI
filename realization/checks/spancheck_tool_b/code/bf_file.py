"""Brute-force all-trees order check of a tableau file (check B's own reader; no code of the tool is used).
Reads the 'a i j value' / 'b i value' layout, the number-field layout ('field m0 .. md', entries 'a i j c0 c1 ..'),
and the tower layout ('var name relation', entries as polynomial expressions). Works in the ring Q, Q[x]/(m)
(m made monic; a ring, not assumed to be a field), or the nested ring Q[y1]/(m1)[y2]/(m2)...; a condition holds iff
its residual is 0 in the ring (= at every point). Reports the first failing order, how many trees of that order fail,
and whether the first failing tree's residual is a unit (extended Euclid; univariate case only).
Usage: python3 bf_file.py FILE PMAX"""
import sys
import time
from fractions import Fraction as F

from bf import QQ, PolyMod, Evaluator, trees_of_order, tree_str


# ------------------------------------------------------------ expressions -> sparse polynomials {exps: Fraction}

def tokenize(s):
    toks, i = [], 0
    while i < len(s):
        ch = s[i]
        if ch.isspace():
            i += 1
        elif ch.isdigit() or ch == '.':
            j = i
            while j < len(s) and (s[j].isdigit() or s[j] == '.'):
                j += 1
            if j < len(s) and s[j] in 'eE' and j + 1 < len(s) and (s[j + 1].isdigit() or s[j + 1] in '+-'):
                j += 2
                while j < len(s) and s[j].isdigit():
                    j += 1
            toks.append(('num', F(s[i:j])))
            i = j
        elif ch.isalpha() or ch == '_':
            j = i
            while j < len(s) and (s[j].isalnum() or s[j] == '_'):
                j += 1
            toks.append(('name', s[i:j]))
            i = j
        elif s.startswith('**', i):
            toks.append(('op', '^'))
            i += 2
        elif ch in '+-*/^()':
            toks.append(('op', ch))
            i += 1
        else:
            raise ValueError('bad character %r in %r' % (ch, s))
    return toks


class Poly:
    def __init__(self, nv, d=None):
        self.nv, self.d = nv, dict(d or {})

    @staticmethod
    def const(nv, c):
        return Poly(nv, {(0,) * nv: F(c)} if c else {})

    def __add__(self, o):
        d = dict(self.d)
        for k, v in o.d.items():
            d[k] = d.get(k, 0) + v
            if d[k] == 0:
                del d[k]
        return Poly(self.nv, d)

    def __neg__(self):
        return Poly(self.nv, {k: -v for k, v in self.d.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        d = {}
        for k1, v1 in self.d.items():
            for k2, v2 in o.d.items():
                k = tuple(a + b for a, b in zip(k1, k2))
                d[k] = d.get(k, 0) + v1 * v2
        return Poly(self.nv, {k: v for k, v in d.items() if v})


def parse_expr(s, names):
    nv = len(names)
    toks = tokenize(s)
    pos = 0

    def peek():
        return toks[pos] if pos < len(toks) else (None, None)

    def expr():
        nonlocal pos
        v = term()
        while peek() in (('op', '+'), ('op', '-')):
            op = toks[pos][1]
            pos += 1
            w = term()
            v = v + w if op == '+' else v - w
        return v

    def term():
        nonlocal pos
        v = unary()
        while peek() in (('op', '*'), ('op', '/')):
            op = toks[pos][1]
            pos += 1
            w = unary()
            if op == '*':
                v = v * w
            else:
                if any(any(k) for k in w.d) or not w.d:
                    raise ValueError('division by a non-constant in %r' % s)
                c = w.d[(0,) * nv]
                v = Poly(nv, {k: x / c for k, x in v.d.items()})
        return v

    def unary():
        nonlocal pos
        if peek() == ('op', '-'):
            pos += 1
            return -unary()
        if peek() == ('op', '+'):
            pos += 1
            return unary()
        return power()

    def power():
        nonlocal pos
        v = atom()
        if peek() == ('op', '^'):
            pos += 1
            kind, e = toks[pos]
            pos += 1
            assert kind == 'num' and e.denominator == 1 and e >= 0, s
            r = Poly.const(nv, 1)
            for _ in range(int(e)):
                r = r * v
            v = r
        return v

    def atom():
        nonlocal pos
        kind, val = peek()
        pos += 1
        if kind == 'num':
            return Poly.const(nv, val)
        if kind == 'name':
            k = names.index(val)
            e = [0] * nv
            e[k] = 1
            return Poly(nv, {tuple(e): F(1)})
        if (kind, val) == ('op', '('):
            v = expr()
            assert peek() == ('op', ')'), s
            pos += 1
            return v
        raise ValueError('unexpected token %r in %r' % (val, s))
    v = expr()
    assert pos == len(toks), 'trailing input in %r' % s
    return v


# ------------------------------------------------------------ reading files

def read(path):
    lines = []
    with open(path) as f:
        for ln in f:
            t = ln.split('#', 1)[0].strip()
            if t:
                lines.append(t)
    field = None
    varlines = []
    ents = {}
    for t in lines:
        p = t.split()
        if p[0] == 'field':
            field = [F(x) for x in p[1:]]
        elif p[0] == 'root':
            pass
        elif p[0] == 'var':
            varlines.append((p[1], t.split(None, 2)[2]))
        elif p[0] == 'a':
            key = ('a', int(p[1]), int(p[2]))
            assert key not in ents
            ents[key] = p[3:] if not varlines else t.split(None, 3)[3]
        elif p[0] == 'b':
            key = ('b', int(p[1]))
            assert key not in ents
            ents[key] = p[2:] if not varlines else t.split(None, 2)[2]
        else:
            raise ValueError('unexpected line ' + t)
    s = max(k[1] if k[0] == 'b' else max(k[1], k[2]) for k in ents)
    if varlines:
        names = [n for n, _ in varlines]
        nv = len(names)
        R = QQ
        gens = []
        for k, (n, rel) in enumerate(varlines):
            P = parse_expr(rel, names)
            assert all(not any(e[k + 1:]) for e in P.d), 'relation uses a later variable'
            deg = max(e[k] for e in P.d)
            coeffs = []
            for j in range(deg + 1):
                sub = Poly(nv, {e: c for e, c in P.d.items() if e[k] == j})
                coeffs.append(to_ring(sub, R, gens, k))
            assert coeffs[-1] == R.one, 'relation not monic'
            Rn = PolyMod(R, coeffs, name=n)
            gens = [Rn.embed(g) for g in gens] + [Rn.gen()]
            R = Rn
        conv = lambda v: to_ring(parse_expr(v, names), R, gens, nv)
    elif field is not None:
        m = [x / field[-1] for x in field]
        R = PolyMod(QQ, m)
        conv = lambda v: R.reduce([F(x) for x in v])
    else:
        R = QQ
        conv = lambda v: (F(v[0]) if len(v) == 1 else (_ for _ in ()).throw(ValueError(v)))
    A = [[R.zero] * s for _ in range(s)]
    b = [R.zero] * s
    for k, v in ents.items():
        if k[0] == 'a':
            A[k[1] - 1][k[2] - 1] = conv(v)
        else:
            b[k[1] - 1] = conv(v)
    return R, A, b


def to_ring(P, R, gens, nvars_used):
    """sparse polynomial in the first nvars_used variables -> element of R (gens: generators embedded in R)"""
    acc = R.zero
    for e, c in P.d.items():
        term = R.from_rat(c)
        for k in range(nvars_used):
            for _ in range(e[k]):
                term = R.mul(term, gens[k])
        acc = R.add(acc, term)
    return acc


def main():
    path, pmax = sys.argv[1], int(sys.argv[2])
    t0 = time.time()
    R, A, b = read(path)
    print('%s: s = %d, ring %s' % (path, len(b), type(R).__name__ if R is not QQ else 'Q'), flush=True)
    E = Evaluator(R, A, b)
    if len(sys.argv) > 3:
        from bf import parse_tree, order
        t = parse_tree(sys.argv[3])
        print('tree %s (order %d): residual zero in the ring: %s (%.1f s)' % (sys.argv[3], order(t),
              R.is_zero(E.residual(t)), time.time() - t0), flush=True)
    ntrees = 0
    for q in range(1, pmax + 1):
        fails = []
        for t in trees_of_order(q):
            ntrees += 1
            if not R.is_zero(E.residual(t)):
                fails.append(t)
        print('order %2d: %5d trees, %5d fail (%.1f s)' % (q, len(trees_of_order(q)), len(fails), time.time() - t0),
              flush=True)
        if fails:
            res = E.residual(fails[0])
            unit = 'n/a'
            if isinstance(R, PolyMod) and R.base is QQ:
                try:
                    R.inv(res)
                    unit = 'yes'
                except ZeroDivisionError:
                    unit = 'no'
            print('first failing order %d: %d of %d trees fail; first failing tree %s, residual a unit: %s' %
                  (q, len(fails), len(trees_of_order(q)), tree_str(fails[0]), unit))
            print('all %d trees of order < %d hold (residual 0 in the ring); %.1f s' %
                  (ntrees - len(trees_of_order(q)), q, time.time() - t0))
            return 1
    print('all %d trees of order <= %d hold (residual 0 in the ring); %.1f s' % (ntrees, pmax, time.time() - t0))
    return 0


if __name__ == '__main__':
    sys.exit(main())
