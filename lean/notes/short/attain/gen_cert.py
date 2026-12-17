"""Span-closure certificate generator for the Lean checker RKShort.Attain (part att).

Usage:
    python3 -I gen_cert.py INPUT P NAME [OUT.lean] [--stats]

INPUT is a spancheck input file (read with realization/checks/tools/spancheck/tabio.py, read-only): the rational
'a i j value' / 'b i value' layout, a single quadratic 'var' line, or a tower of quadratic 'var' lines. The
tableau entries are converted by program into the arithmetic of the Lean checker (rationals, or nested pairs
(x, y) = x + y*v for v^2 = d + e*v), never typed by hand.

The certificate is computed exactly (Fractions) by the span-closure algorithm (spancheck NOTES.md, Section 1),
run on the stored basis vectors themselves: a basis B of vectors with grades, in echelon form (each vector has
the entry 1 at its pivot and 0 at the pivots of all earlier vectors), such that
  * E(v) lies in the span of the basis vectors of grade <= gr(v) + 1 (for gr(v) + 2 <= P),
  * M(v, w) lies in the span of the basis vectors of grade <= gr(v) + gr(w) (nonleaf v, w, gr v + gr w + 1 <= P),
  * l(v) = 0 for every basis vector v.
The first basis vector is the leaf (1, 1) with grade 0 and pivot 0; it is not written (the Lean checker adds it).
The polynomial part is stored unscaled: coefficient k of x^k, k = 0..P-1.

The certificate is then checked by `check`, a line-by-line mirror of `RKShort.Attain.check`, and written as a Lean
data file. Exit status 0 = certificate written and checked; any failure raises (fail fast).
"""
import hashlib
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
SPAN = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..', 'realization', 'checks', 'tools', 'spancheck'))
sys.path.insert(0, SPAN)
import tabio  # noqa: E402  (read-only use)

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)


# ---------------------------------------------------------------------------------------------------------------
# Arithmetics (mirror RKShort.Attain.ratArith and RKShort.Attain.quad)
# ---------------------------------------------------------------------------------------------------------------

OPS = {'add': 0, 'mul': 0}


class QA:
    """rationals"""
    level = 0
    zero = Fraction(0)
    one = Fraction(1)

    # zero shortcuts as in RKShort.Attain.ratArith; OPS counts the core Rat operations actually performed
    def add(self, x, y):
        if x == 0:
            return y
        if y == 0:
            return x
        OPS['add'] += 1
        return x + y

    def sub(self, x, y):
        if y == 0:
            return x
        OPS['add'] += 1
        return x - y

    def mul(self, x, y):
        if x == 0 or y == 0:
            return Fraction(0)
        OPS['mul'] += 1
        return x * y

    def smul(self, q, x):
        if x == 0:
            return Fraction(0)
        OPS['mul'] += 1
        return q * x

    def is_zero(self, x): return x == 0
    def of_q(self, q): return Fraction(q)

    def inv(self, x):
        if x == 0:
            raise ZeroDivisionError('inverse of 0 in Q')
        return 1 / x

    def lean(self, x):
        n, d = x.numerator, x.denominator
        return ('qp %d %d' % (n, d)) if n >= 0 else ('qm %d %d' % (-n, d))

    def comps(self, x):
        return [x]


class QuadA:
    """base[v]/(v^2 - d - e v); element (x, y) = x + y v"""

    def __init__(self, base, d, e):
        self.base, self.d, self.e = base, d, e
        self.level = base.level + 1
        self.zero = (base.zero, base.zero)
        self.one = (base.one, base.zero)

    def add(self, x, y): return (self.base.add(x[0], y[0]), self.base.add(x[1], y[1]))
    def sub(self, x, y): return (self.base.sub(x[0], y[0]), self.base.sub(x[1], y[1]))

    def mul(self, x, y):
        B = self.base
        if B.is_zero(x[1]):
            return (B.mul(x[0], y[0]), B.mul(x[0], y[1]))
        if B.is_zero(y[1]):
            return (B.mul(x[0], y[0]), B.mul(x[1], y[0]))
        vv = B.mul(x[1], y[1])
        return (B.add(B.mul(x[0], y[0]), B.mul(self.d, vv)),
                B.add(B.add(B.mul(x[0], y[1]), B.mul(x[1], y[0])), B.mul(self.e, vv)))

    def smul(self, q, x): return (self.base.smul(q, x[0]), self.base.smul(q, x[1]))
    def from_base(self, x): return (x, self.base.zero)
    def is_zero(self, x): return self.base.is_zero(x[0]) and self.base.is_zero(x[1])
    def of_q(self, q): return (self.base.of_q(q), self.base.zero)
    def var(self): return (self.base.zero, self.base.one)

    def inv(self, x):
        B = self.base
        u, v = x
        # (u + v t)((u + v e) - v t) = u^2 + e u v - d v^2 =: N
        N = B.sub(B.add(B.mul(u, u), B.mul(self.e, B.mul(u, v))), B.mul(self.d, B.mul(v, v)))
        if B.is_zero(N):
            raise ZeroDivisionError('zero divisor in the quadratic extension (norm 0)')
        Ni = B.inv(N)
        return (B.mul(B.add(u, B.mul(v, self.e)), Ni), B.sub(B.zero, B.mul(v, Ni)))

    def lean(self, x):
        return '(%s, %s)' % (self.base.lean(x[0]), self.base.lean(x[1]))

    def comps(self, x):
        return self.base.comps(x[0]) + self.base.comps(x[1])


class PolyModA:
    """Q[t]/(m), m monic of degree n >= 2; element = tuple of n Fractions (coefficients of 1, t, ..., t^(n-1)).
    Used for size measurements (Moenius); its Lean counterpart is planned for round 2."""

    def __init__(self, m):
        self.m = [Fraction(c) for c in m]
        self.n = len(m) - 1
        assert self.m[-1] == 1 and self.n >= 2
        self.base = QA()
        self.level = 1
        self.zero = tuple([Fraction(0)] * self.n)
        self.one = tuple([Fraction(1)] + [Fraction(0)] * (self.n - 1))

    def add(self, x, y): return tuple(self.base.add(a, b) for a, b in zip(x, y))
    def sub(self, x, y): return tuple(self.base.sub(a, b) for a, b in zip(x, y))
    def smul(self, q, x): return tuple(self.base.smul(q, a) for a in x)
    def is_zero(self, x): return all(a == 0 for a in x)
    def of_q(self, q): return tuple([Fraction(q)] + [Fraction(0)] * (self.n - 1))
    def from_base(self, x): return self.of_q(x)
    def var(self): return tuple([Fraction(0), Fraction(1)] + [Fraction(0)] * (self.n - 2))

    def mul(self, x, y):
        B, n, m = self.base, self.n, self.m
        r = [Fraction(0)] * (2 * n - 1)
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                r[i + j] = B.add(r[i + j], B.mul(a, b))
        for k in range(2 * n - 2, n - 1, -1):
            c = r[k]
            for i in range(n):
                r[k - n + i] = B.sub(r[k - n + i], B.mul(c, m[i]))
        return tuple(r[:n])

    def inv(self, x):
        import rings
        h, u, v = rings.pxgcd(list(x), self.m)
        if len(h) != 1:
            raise ZeroDivisionError('zero divisor in Q[t]/(m)')
        u = list(u) + [Fraction(0)] * (self.n - len(u))
        return tuple(u[:self.n])

    def lean(self, x):
        return '[' + ', '.join(self.base.lean(a) for a in x) + ']'

    def comps(self, x):
        return list(x)


def pow_(ar, x, k):
    r = ar.one
    for _ in range(k):
        r = ar.mul(r, x)
    return r


def build_arith(T):
    """arithmetic levels and a function converting an input entry into an element of the top level"""
    if T.tower is None and T.m is None:  # rationals: coefficient lists of length <= 1
        def conv0(co):
            if len(co) > 1:
                raise ValueError('rational entry with more than one coefficient')
            return Fraction(co[0]) if co else Fraction(0)
        return [QA()], conv0, []
    if T.tower is None:  # one variable: coefficient lists, minimal polynomial T.m
        m = [Fraction(c) for c in T.m]
        if len(m) != 3 or m[2] != 1:
            raise ValueError('only monic quadratic minimal polynomials are supported (got degree %d)' % (len(m) - 1))
        q = QuadA(QA(), -m[0], -m[1])
        t = q.var()

        def conv1(co):
            r = q.zero
            for k, c in enumerate(co):
                r = q.add(r, q.mul(q.of_q(c), pow_(q, t, k)))
            return r
        return [QA(), q], conv1, [(-m[0], -m[1])]
    # tower
    levels = [QA()]
    rels = []
    for k, (nm, rel) in enumerate(T.tower, 1):
        deg = max(e[-1] for e in rel)
        low = levels[-1]
        if deg != 2:
            if k != 1:
                raise ValueError('relation for %s has degree %d; only the first variable may have degree > 2' % (nm, deg))
            co = [Fraction(0)] * (deg + 1)
            for e, c in rel.items():
                co[e[0]] = c
            levels.append(PolyModA(co))
            rels.append(('polymod', co))
            continue
        c1 = {e[:-1]: c for e, c in rel.items() if e[-1] == 1}
        c0 = {e[:-1]: c for e, c in rel.items() if e[-1] == 0}
        d = low.sub(low.zero, eval_poly(levels, c0, k - 1))
        e_ = low.sub(low.zero, eval_poly(levels, c1, k - 1))
        levels.append(QuadA(low, d, e_))
        rels.append((d, e_))
    n = len(levels) - 1
    return levels, (lambda pd: eval_poly(levels, pd, n)), rels


def lift(levels, x, frm, to):
    for L in range(frm + 1, to + 1):
        x = levels[L].from_base(x)
    return x


def var_at(levels, k, to):
    """variable number k (1-based) as an element of level `to`"""
    return lift(levels, levels[k].var(), k, to)


def eval_poly(levels, pd, lev):
    """sparse polynomial {exponent tuple: Fraction} in the first `lev` variables, at level `lev`"""
    ar = levels[lev]
    r = ar.zero
    for ex, c in pd.items():
        term = ar.of_q(c)
        for k, a in enumerate(ex, 1):
            if a:
                if k > lev:
                    raise ValueError('variable %d used at level %d' % (k, lev))
                term = ar.mul(term, pow_(ar, var_at(levels, k, lev), a))
        r = ar.add(r, term)
    return r


# ---------------------------------------------------------------------------------------------------------------
# Joint vectors and the checker (mirror of RKShort/Attain/Cert.lean)
# ---------------------------------------------------------------------------------------------------------------

def vadd(ar, u, v): return [ar.add(x, y) for x, y in zip(u, v)]


def dot(ar, u, v):
    r = ar.zero
    for x, y in reversed(list(zip(u, v))):
        r = ar.add(ar.mul(x, y), r)
    return r


def mat_vec(ar, A, v): return [dot(ar, row, v) for row in A]


def integ(ar, f):
    # [f0, ..., f_{n-1}] -> [0, f0/1, f1/2, ..., f_{n-2}/(n-1)]
    return [ar.zero] + [ar.smul(Fraction(1, k + 1), f[k]) for k in range(len(f) - 1)]


def shiftT(ar, v): return ([ar.zero] + v)[:-1]


def pmul(ar, f, h):
    if not f:
        return [ar.zero for _ in h]
    return vadd(ar, [ar.mul(f[0], y) for y in h], shiftT(ar, pmul(ar, f[1:], h)))


def lin(ar, f):
    r = ar.zero
    for k in reversed(range(len(f))):
        r = ar.add(ar.smul(Fraction(1, k + 1), f[k]), r)
    return r


def extJ(ar, A, v): return (mat_vec(ar, A, v[0]), integ(ar, v[1]))


def mulJ(ar, v, w): return ([ar.mul(x, y) for x, y in zip(v[0], w[0])], pmul(ar, v[1], w[1]))


def lval(ar, b, v): return ar.sub(dot(ar, b, v[0]), lin(ar, v[1]))


def jget(ar, w, piv):
    full = w[0] + w[1]
    return full[piv] if piv < len(full) else ar.zero


def step(ar, w, e, c):
    if ar.is_zero(c):
        return w
    v = e['v']
    return ([ar.sub(x, ar.mul(c, y)) for x, y in zip(w[0], v[0])],
            [ar.sub(x, ar.mul(c, y)) for x, y in zip(w[1], v[1])])


def reduce_(ar, w, es):
    for e in es:
        w = step(ar, w, e, jget(ar, w, e['piv']))
    return w


def jzero(ar, w): return all(ar.is_zero(x) for x in w[0]) and all(ar.is_zero(x) for x in w[1])


def in_span(ar, bas, g, w): return jzero(ar, reduce_(ar, w, [e for e in bas if e['grade'] <= g]))


def leaf(ar, s, p): return {'v': ([ar.one] * s, [ar.one] + [ar.zero] * (p - 1)), 'grade': 0, 'piv': 0}


def check(ar, s, p, A, b, B):
    """mirror of RKShort.Attain.check; returns (ok, number of E checks, number of M checks)"""
    bas = [leaf(ar, s, p)] + B
    ok = (1 <= p and len(A) == s and all(len(r) == s for r in A) and len(b) == s and
          all(len(e['v'][0]) == s and len(e['v'][1]) == p and 1 <= e['grade'] for e in B))
    ok = ok and all(ar.is_zero(lval(ar, b, e['v'])) for e in bas)
    nE = nM = 0
    for e in bas:
        if ok and e['grade'] + 2 <= p:
            nE += 1
            ok = in_span(ar, bas, e['grade'] + 1, extJ(ar, A, e['v']))
    for i in range(len(B)):
        for j in range(i, len(B)):
            e, f = B[i], B[j]
            if ok and e['grade'] + f['grade'] + 1 <= p:
                nM += 1
                ok = in_span(ar, bas, e['grade'] + f['grade'], mulJ(ar, e['v'], f['v']))
    return ok, nE, nM


def check_lower(ar, A):
    return all(ar.is_zero(x) for i, row in enumerate(A) for x in row[i:])


# ---------------------------------------------------------------------------------------------------------------
# Generator
# ---------------------------------------------------------------------------------------------------------------

def generate(ar, s, p, A, b, pivot_rule='first'):
    import heapq
    bas = [leaf(ar, s, p)]
    if not ar.is_zero(lval(ar, b, bas[0]['v'])):
        raise ValueError('order-1 condition fails')
    heap, cnt = [], 0

    def sched(g, w):
        nonlocal cnt
        heapq.heappush(heap, (g, cnt, w))
        cnt += 1

    if 2 <= p:
        sched(1, extJ(ar, A, bas[0]['v']))
    while heap:
        g, _, w = heapq.heappop(heap)
        r = reduce_(ar, w, bas)
        if jzero(ar, r):
            continue
        full = r[0] + r[1]
        nz = [k for k, x in enumerate(full) if not ar.is_zero(x)]
        if pivot_rule == 'first':
            piv = nz[0]
        else:  # entry with the fewest digits
            piv = min(nz, key=lambda k: sum(len(str(c.numerator)) + len(str(c.denominator))
                                            for c in ar.comps(full[k])))
        ci = ar.inv(full[piv])
        r = ([ar.mul(ci, x) for x in r[0]], [ar.mul(ci, x) for x in r[1]])
        new = {'v': r, 'grade': g, 'piv': piv}
        if not ar.is_zero(lval(ar, b, r)):
            raise ValueError('a retained vector of grade %d has l != 0: some order condition of order %d fails'
                             % (g, g + 1))
        bas.append(new)
        if g + 2 <= p:
            sched(g + 1, extJ(ar, A, r))
        for e in bas[1:]:
            if g + e['grade'] + 1 <= p:
                sched(g + e['grade'], mulJ(ar, r, e['v']))
    return bas[1:]


def stats(ar, A, b, B):
    nums = []
    for e in B:
        for x in e['v'][0] + e['v'][1]:
            for c in ar.comps(x):
                nums.append(c)
    digs = [len(str(abs(c.numerator))) + len(str(c.denominator)) for c in nums]
    nz = sum(1 for c in nums if c != 0)
    return {'vectors': len(B), 'rational components': len(nums), 'nonzero': nz,
            'max digits (num+den)': max(digs), 'total digits': sum(digs)}


def lean_list(items, indent=''):
    return '[' + ', '.join(items) + ']'


def write_lean(path, name, src, P, ar, levels, rels, s, A, b, B, nE, nM):
    md5 = hashlib.md5(open(src, 'rb').read()).hexdigest()
    rel = os.path.relpath(os.path.abspath(src), os.path.normpath(os.path.join(HERE, '..', '..', '..', '..')))
    Rty = 'ℚ'
    for _ in range(ar.level):
        Rty = '(%s × %s)' % (Rty, Rty)
    if ar.level == 0:
        arith = 'ratArith'
        arith_def = ''
    else:
        lines = []
        prev = 'ratArith'
        for k, (d, e) in enumerate(rels, 1):
            nm = 'arith_%s_%d' % (name, k)
            lines.append('/-- Level %d of the arithmetic of `cert_%s` (generated from the `var` lines). -/' % (k, name))
            lines.append('def %s := quad %s (%s) (%s)' % (nm, prev, levels[k - 1].lean(d), levels[k - 1].lean(e)))
            prev = nm
        arith = prev
        arith_def = '\n'.join(lines) + '\n\n'
    out = []
    out.append('import RKShort.Attain.Arith\n')
    out.append('/-!\n# Span-closure certificate `cert_%s` (generated; do not edit)\n' % name)
    out.append('Generated by `lean/notes/short/attain/gen_cert.py` from `%s` (md5 %s), order %d.' % (rel, md5, P))
    out.append('Tableau entries converted from the input file by program. %d basis vectors besides the leaf;'
               % len(B))
    out.append('the checker evaluates %d extensions and %d products. Checked in Python by the mirror checker.\n-/\n'
               % (nE, nM))
    out.append('namespace RKShort.Attain\n')
    out.append(arith_def.rstrip('\n') + ('\n' if arith_def else ''))
    out.append('/-- Certificate for `%s`, order %d. -/' % (rel, P))
    out.append('def cert_%s : Cert %s where' % (name, Rty))
    out.append('  s := %d' % s)
    out.append('  p := %d' % P)
    out.append('  A := [' + ',\n    '.join(lean_list([ar.lean(x) for x in row]) for row in A) + ']')
    out.append('  b := ' + lean_list([ar.lean(x) for x in b]))
    vecs = []
    for e in B:
        vecs.append('⟨⟨%s,\n      %s⟩, %d, %d⟩' % (lean_list([ar.lean(x) for x in e['v'][0]]),
                                               lean_list([ar.lean(x) for x in e['v'][1]]), e['grade'], e['piv']))
    out.append('  B := [' + ',\n    '.join(vecs) + ']\n')
    out.append('/-- The arithmetic of `cert_%s`. -/' % name)
    out.append('abbrev arith_%s := %s\n' % (name, arith))
    out.append('/-- Kernel check of `cert_%s`. -/' % name)
    out.append('theorem cert_%s_check : check arith_%s cert_%s = true := by decide +kernel\n' % (name, name, name))
    out.append('/-- Kernel check that the tableau of `cert_%s` is strictly lower triangular. -/' % name)
    out.append('theorem cert_%s_lower : checkLower arith_%s cert_%s = true := by decide +kernel\n'
               % (name, name, name))
    out.append('end RKShort.Attain')
    with open(path, 'x') as f:
        f.write('\n'.join(out) + '\n')


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    flags = [a for a in sys.argv[1:] if a.startswith('--')]
    src, P, name = args[0], int(args[1]), args[2]
    out = args[3] if len(args) > 3 else None
    rule = 'small' if '--pivot-small' in flags else 'first'
    T = tabio.read_tableau(src)
    levels, conv, rels = build_arith(T)
    ar = levels[-1]
    s = T.s
    A = [[conv(T.A[i][j]) for j in range(s)] for i in range(s)]
    b = [conv(T.b[i]) for i in range(s)]
    B = generate(ar, s, P, A, b, rule)
    OPS['add'] = OPS['mul'] = 0
    ok, nE, nM = check(ar, s, P, A, b, B)
    print('core rational operations in the check: %d additions/subtractions, %d multiplications'
          % (OPS['add'], OPS['mul']))
    if not ok:
        raise SystemExit('internal error: the generated certificate does not pass the mirror checker')
    if not check_lower(ar, A):
        print('note: A is not strictly lower triangular')
    st = stats(ar, A, b, B)
    print('%s: s=%d P=%d level=%d  E checks %d, M checks %d, %s' % (name, s, P, ar.level, nE, nM, st))
    if out:
        write_lean(out, name, src, P, ar, levels, rels, s, A, b, B, nE, nM)
        print('written', out, os.path.getsize(out), 'bytes')


if __name__ == '__main__':
    main()
