#!/usr/bin/env python3
"""Exact order verification of a Runge-Kutta tableau by span closure (all rooted-tree conditions through order P).

Idea: D. K. Zhang's archive, external/RKResearch/ai-generated/research/rk-filtered-exact-order-verification/
(README.md there). First implementation in this project: realization/checks/zhang_review_b/code/spancheck.py (check B
of the Zhang-archive review). This is the reviewed project tool; proof in NOTES.md, usage in README.md.

Joint space V = K^s (+) K[x]/(x^P). A rooted tree t has the joint vector J(t) = (u(t), (|t|/gamma(t)) x^(|t|-1)), with
u(leaf) = 1 and u([t1,...,tm]) = (A u(t1)) o ... o (A u(tm)) (o = entrywise product). Leaf: (1, 1). Extension
E(v, f) = (A v, integral_0^x f), truncated; product M((v, f), (w, h)) = (v o w, f h), truncated. The condition of t is
l(J(t)) = 0 with l(v, f) = b.v - integral_0^1 f. Candidates are processed in increasing grade (grade = |t| - 1);
a candidate is retained iff it is not in the span of the retained ones; on retention, its extension and its products
with every retained nonleaf (itself included) are scheduled, if their grade is at most P-1. l is tested on each
retained candidate; the first failure is an actual tree of the smallest failing order.
The conditions checked are those of the autonomous form: u(leaf) = 1, i.e. c = A1 (row sums of A); c is never read.

usage: python3 spancheck.py FILE P [PRIME] [options]
  FILE   tableau ('a i j v' / 'b i v' lines, rkjit layout, number-field layout, or algebra layout with 'var' lines;
         see tabio.py / README.md)
  P      check all rooted trees of order 1..P
  PRIME  optional: work modulo this prime instead of exactly ([M] instead of [X]: evidence, not proof); 'auto' picks
         the first prime >= 10^9+7 at which the field polynomial (or every tower relation) has a root and all
         entries are P-integral
options:
  --perturb i j delta   add the rational delta to a_ij before the check (1 <= i, j <= s; may be repeated)
  --root-mod r          only for a number-field file with PRIME: use only this root r of m modulo PRIME (default:
                        every root); an error in every other case
  --dims                print the number of retained candidates of each grade (= dimension increments of the span)
  --no-test             do not test the order conditions; only build the span (for the dimension counts)
Exit status: 0 if every condition through order P holds (at every root or point checked), 1 if a condition fails
(at the roots or points of at least one factor or point: see the printed lines), 2 on any error (bad input, a zero
divisor in a tower, an internal error, out of memory, ...). Exit status 1 is used for nothing else.
"""
import heapq
import os
import re
import sys
import time
import resource
from fractions import Fraction

from rings import (NumberRing, PrimeField, Split, pdivmod, pmonic, peval, squarefree_part, sturm_count, roots_mod_p,
                   AlgebraRing, build_tower, NotUnit, is_probable_prime, value_at_root, fmt_sci)
from tabio import read_tableau, TableauError, parse_rational

if hasattr(sys, 'set_int_max_str_digits'):  # also set in rings.py and tabio.py; residuals can exceed 4300 digits
    sys.set_int_max_str_digits(0)


# ---------------------------------------------------------------------------------------------------- the algorithm

def check(A, b, p, R, test=True):
    """A: s x s list of ring elements, b: list of ring elements, R: ring (NumberRing, AlgebraRing or PrimeField).
    Returns a dict: ok (True / False / None if test is False), fail_order, tree, residual, evaluated, retained,
    grades (grades of the retained candidates, in order). May raise rings.Split (NumberRing with reducible g) or
    rings.NotUnit (AlgebraRing that is not a field)."""
    s = len(b)
    if p < 1:
        raise ValueError('order must be >= 1')
    add, sub, mul, isz = R.add, R.sub, R.mul, R.is_zero
    rows = [[(j, A[i][j]) for j in range(s) if not isz(A[i][j])] for i in range(s)]
    inv = [None] + [R.from_rational(Fraction(1, k)) for k in range(1, p + 1)]  # 1/k, k <= p (needs char 0 or > p)
    n = s + p
    zero, one = R.zero, R.one
    basis = {}  # pivot column -> (row, nonzero columns); rows in reduced echelon form with pivot entry 1

    def reduce(vec):
        v = list(vec)
        for piv in sorted(basis):
            f = v[piv]
            if not isz(f):
                row, nzc = basis[piv]
                for q in nzc:
                    v[q] = sub(v[q], mul(f, row[q]))
        return v

    def insert(vec):
        """reduce vec against the basis; if nonzero, normalize (the pivot must be a unit) and add; return True"""
        v = reduce(vec)
        piv = next((q for q in range(n) if not isz(v[q])), None)
        if piv is None:
            return False
        f = R.inv_or_split(v[piv])  # raises Split for a zero divisor
        v = [mul(x, f) if not isz(x) else zero for x in v]
        nzv = [q for q in range(n) if not isz(v[q])]
        for q in list(basis):  # keep the basis fully reduced
            r, _ = basis[q]
            g = r[piv]
            if not isz(g):
                r2 = list(r)
                for c in nzv:
                    r2[c] = sub(r2[c], mul(g, v[c]))
                basis[q] = (r2, [c for c in range(n) if not isz(r2[c])])
        basis[piv] = (v, nzv)
        return True

    def ext(v):
        st, po = v[:s], v[s:]
        st2 = [R.dot([(a, st[j]) for j, a in rows[i] if not isz(st[j])]) for i in range(s)]
        po2 = [zero] + [mul(po[k], inv[k + 1]) if not isz(po[k]) else zero for k in range(p - 1)]
        return st2 + po2

    def prod(v, w):
        st = [mul(x, y) for x, y in zip(v[:s], w[:s])]
        po = [zero] * p
        for i in range(p):
            if not isz(v[s + i]):
                for j in range(p - i):
                    if not isz(w[s + j]):
                        po[i + j] = add(po[i + j], mul(v[s + i], w[s + j]))
        return st + po

    def functional(v):
        acc = R.dot([(x, y) for x, y in zip(b, v[:s]) if not isz(x) and not isz(y)])
        for k in range(p):
            if not isz(v[s + k]):
                acc = sub(acc, mul(v[s + k], inv[k + 1]))
        return acc

    retained = []  # (grade, joint vector of the tree (not reduced), tree)
    heap, cnt, evaluated = [], 0, 0

    def push(g, kind, i, j):
        nonlocal cnt
        if g <= p - 1:
            heapq.heappush(heap, (g, cnt, kind, i, j))
            cnt += 1

    def failure(g, v, tree):
        res = functional(v)
        if isz(res):
            return None
        R.inv_or_split(res)  # a failure must be a unit: nonzero at every root of g (raises Split otherwise)
        return dict(ok=False, fail_order=g + 1, tree=tree, residual=res, evaluated=evaluated,
                    retained=len(retained) + 1, grades=[gg for gg, _, _ in retained] + [g])

    leaf = [one] * s + [one] + [zero] * (p - 1)
    evaluated = 1
    insert(leaf)
    if test:
        f = failure(0, leaf, ())
        if f:
            return f
    retained.append((0, leaf, ()))
    push(1, 'ext', 0, None)
    while heap:
        g, _, kind, i, j = heapq.heappop(heap)
        if kind == 'ext':
            v = ext(retained[i][1])
            tree = (retained[i][2],)  # a root with one child
        else:
            v = prod(retained[i][1], retained[j][1])
            tree = tuple(sorted(retained[i][2] + retained[j][2]))  # root children joined
        evaluated += 1
        if not insert(v):
            continue
        if test:
            f = failure(g, v, tree)
            if f:
                return f
        k = len(retained)
        retained.append((g, v, tree))
        push(g + 1, 'ext', k, None)
        for m in range(1, k + 1):  # every retained nonleaf, itself included
            push(g + retained[m][0], 'prod', k, m)
    return dict(ok=True if test else None, fail_order=None, tree=None, residual=None, evaluated=evaluated,
                retained=len(retained), grades=[g for g, _, _ in retained])


# ---------------------------------------------------------------------------------------------------- trees

def tree_str(t):
    return '[' + ','.join(tree_str(c) for c in t) + ']' if t else '*'


def tree_size(t):
    return 1 + sum(tree_size(c) for c in t)


def tree_gamma(t):
    g = tree_size(t)
    for c in t:
        g *= tree_gamma(c)
    return g


# ---------------------------------------------------------------------------------------------------- drivers

def peak_mb():
    r = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return r / 2 ** 20 if sys.platform == 'darwin' else r / 1024  # bytes on macOS, KiB on Linux


def map_entries(T, R, conv):
    A = [[conv(T.A[i][j]) if T.A[i][j] else R.zero for j in range(T.s)] for i in range(T.s)]
    b = [conv(T.b[i]) if T.b[i] else R.zero for i in range(T.s)]
    return A, b


def poly_mod_p(co, r, F):
    """value at x = r in F_P of a polynomial with rational coefficients"""
    acc = 0
    for c in reversed(co):
        acc = (acc * r + F.from_rational(c)) % F.P
    return acc


def run_exact_nf(T, p, test=True, log=print):
    """exact check in Q[x]/(g), g the squarefree part of m (or Q itself for a rational tableau), with splitting.
    Returns a list of (g, result) for the factors checked (one factor if a root interval is given)."""
    if T.m is None:
        R = NumberRing([0, 1])
        A, b = map_entries(T, R, lambda co: R.from_poly(co))
        return [([Fraction(0), Fraction(1)], check(A, b, p, R, test))]
    m = pmonic(T.m)
    g0 = squarefree_part(m)
    if len(g0) < len(m):
        log('note: m is not squarefree; working modulo its squarefree part (degree %d)' % (len(g0) - 1))
    root = T.root
    if root is not None:
        lo, hi = root
        if peval(g0, lo) == 0 or peval(g0, hi) == 0:
            raise ValueError('root interval endpoint is a root of m')
        nr = sturm_count(g0, lo, hi)
        if nr != 1:
            raise ValueError('root interval [%s, %s] contains %d roots of m, not exactly one' % (lo, hi, nr))
    todo, done = [g0], []
    while todo:
        g = todo.pop()
        R = NumberRing(g)
        A, b = map_entries(T, R, lambda co: R.from_poly(co))
        try:
            res = check(A, b, p, R, test)
        except Split as e:
            h = pmonic(e.h)
            q, r = pdivmod(g, h)
            if r:
                raise RuntimeError('internal error: the split factor does not divide the modulus')
            q = pmonic(q)
            if root is None:
                log('split: modulus of degree %d = (degree %d) x (degree %d); checking both factors' % (
                    len(g) - 1, len(h) - 1, len(q) - 1))
                todo += [q, h]
            else:
                ch = [f for f in (h, q) if (peval(f, lo) > 0) != (peval(f, hi) > 0)]
                if len(ch) != 1:
                    raise RuntimeError('root tracking failed after a split (sign changes in %d factors)' % len(ch))
                log('split: modulus of degree %d = (degree %d) x (degree %d); keeping the factor of degree %d '
                    'that has the root in [%s, %s]' % (len(g) - 1, len(h) - 1, len(q) - 1, len(ch[0]) - 1,
                                                        float(lo), float(hi)))
                todo.append(ch[0])
            continue
        done.append((g, res))
    return done


def run_exact_tower(T, p, test=True):
    """exact check in the tower algebra Q[y1..yn]/(m1, ..., mn); fails fast (NotUnit) at a zero divisor"""
    nv = len(T.tower)
    D, tab, gens = build_tower(T.tower, nv)
    R = AlgebraRing(D, tab)
    ge = [R.from_vec(g) for g in gens]
    cache = {}
    conv = lambda pd: R.from_polydict(pd, ge, cache)  # noqa: E731
    A = [[conv(T.A[i][j]) if T.A[i][j] else R.zero for j in range(T.s)] for i in range(T.s)]
    b = [conv(T.b[i]) if T.b[i] else R.zero for i in range(T.s)]
    return R, check(A, b, p, R, test)


def polydict_mod_p(pd, point, F):
    acc = 0
    for e, c in pd.items():
        t = F.from_rational(c)
        for r, k in zip(point, e):
            if k:
                t = t * pow(r, k, F.P) % F.P
        acc = (acc + t) % F.P
    return acc


def tower_points_mod_p(T, F):
    """all points (r1, ..., rn) in F_P^n with m_i(r1, ..., ri) = 0 for every i (roots chosen level by level)"""
    pts = [()]
    for lvl, (name, rel) in enumerate(T.tower):
        new = []
        for pt in pts:
            deg = max(e[lvl] for e in rel)
            co = [0] * (deg + 1)
            for e, c in rel.items():
                t = F.from_rational(c)
                for r, k in zip(pt, e[:lvl]):
                    if k:
                        t = t * pow(r, k, F.P) % F.P
                co[e[lvl]] = (co[e[lvl]] + t) % F.P
            for r in roots_mod_p([Fraction(c) for c in co], F.P):
                new.append(pt + (r,))
        pts = new
    return pts


def has_points(T, P):
    """True if the field polynomial (or the tower) has a root modulo P and all data are P-integral"""
    try:
        F = PrimeField(P)
        if T.tower is not None:
            pts = tower_points_mod_p(T, F)
            ents = [x for row in T.A for x in row if x] + [x for x in T.b if x]
            for pd in ents:
                for c in pd.values():
                    F.from_rational(c)
            return bool(pts)
        if T.m is None:
            ents = [x for row in T.A for x in row if x] + [x for x in T.b if x]
            for co in ents:
                F.from_rational(co[0])
            return True
        rts = roots_mod_p(T.m, P)
        ents = [x for row in T.A for x in row if x] + [x for x in T.b if x]
        for co in ents:
            for c in co:
                F.from_rational(c)
        return bool(rts)
    except (ZeroDivisionError, ValueError):
        return False


def describe(res, p, R, where, approx=None):
    if res['ok'] is None:
        return 'span built through grade %d over %s (%d candidates evaluated, %d retained)' % (
            p - 1, where, res['evaluated'], res['retained'])
    if res['ok']:
        return 'all rooted-tree conditions through order %d hold over %s (%d candidates evaluated, %d retained)' % (
            p, where, res['evaluated'], res['retained'])
    t = res['tree']
    rs = R.tostr(res['residual'])
    if approx is not None:
        rs += ' (about %s)' % approx
    return ('first failure at order %d over %s: tree %s (order %d, gamma %d), b.u(t) - 1/gamma(t) = %s '
            '(%d candidates evaluated)' % (res['fail_order'], where, tree_str(t), tree_size(t), tree_gamma(t), rs,
                                           res['evaluated']))


def grade_counts(res, p):
    c = [0] * p
    for g in res['grades']:
        c[g] += 1
    return c




def int_arg(tok, what, allow_negative=False):
    """an integer command-line argument written with ASCII digits (no underscores, no other digits)"""
    if not re.fullmatch(r'[+-]?[0-9]+' if allow_negative else r'\+?[0-9]+', tok, re.ASCII):
        raise ValueError('%s must be %sinteger written with ASCII digits, got %r' % (
            what, 'an ' if allow_negative else 'a nonnegative ', tok[:40]))
    return int(tok)


def main(argv):
    args = list(argv)
    perts, rootmod, dims, test = [], None, False, True
    while '--perturb' in args:
        k = args.index('--perturb')
        if len(args) < k + 4 or any(a.startswith('--') for a in args[k + 1:k + 4]):
            raise ValueError('--perturb needs three arguments: i j delta')
        perts.append((int_arg(args[k + 1], '--perturb i'), int_arg(args[k + 2], '--perturb j'),
                      parse_rational(args[k + 3], 'in --perturb')))
        del args[k:k + 4]
    if '--root-mod' in args:
        k = args.index('--root-mod')
        if len(args) < k + 2 or args[k + 1].startswith('--'):
            raise ValueError('--root-mod needs a value r')
        rootmod = int_arg(args[k + 1], '--root-mod r', allow_negative=True)
        del args[k:k + 2]
        if '--root-mod' in args:
            raise ValueError('--root-mod given twice')
    if '--dims' in args:
        args.remove('--dims')
        dims = True
    if '--no-test' in args:
        args.remove('--no-test')
        test = False
    if len(args) not in (2, 3) or any(a.startswith('--') for a in args):
        print(__doc__)
        return 2
    path, p = args[0], int_arg(args[1], 'P')
    if p < 1:
        raise ValueError('P must be >= 1')
    if rootmod is not None and len(args) != 3:
        raise ValueError('--root-mod r needs PRIME (it selects a root of m modulo PRIME); without PRIME it does not '
                         'apply')
    prime = None
    if len(args) == 3 and args[2] != 'auto':
        prime = int_arg(args[2], 'PRIME')
        if prime <= p:
            raise ValueError('the prime must exceed the order P (1/k for k <= P is needed)')
    T = read_tableau(path)
    if rootmod is not None and T.m is None:
        raise ValueError('--root-mod applies only to a number-field file (field line or one var line), not to %s' % (
            'a tower' if T.tower is not None else 'a rational tableau'))
    if len(args) == 3 and args[2] == 'auto':
        prime = 10 ** 9 + 7
        while not (prime > p and is_probable_prime(prime) and has_points(T, prime)):
            prime += 2
        print('auto: using the prime %d' % prime)
    kind = 'explicit' if T.explicit() else ('lower triangular (DIRK)' if T.lower() else 'implicit')
    if T.tower is not None:
        fld = 'the tower algebra over Q in %s (degrees %s)' % (
            ', '.join(nm for nm, _ in T.tower), ', '.join(str(max(e[k] for e in rel)) for k, (_, rel) in
                                                         enumerate(T.tower)))
    else:
        fld = 'Q' if T.m is None else 'Q[x]/(m), deg m = %d' % (len(T.m) - 1)
    print('%s: s = %d, %s, layout %s, entries in %s' % (path, T.s, kind, T.layout, fld))
    if T.max_decimals > 16 or T.max_sigdigits >= 15:
        print('warning: decimal entries with up to %d significant digits (up to %d after the decimal point), as '
              'written by floating-point or high-precision output: the check is exact for these decimal numbers, '
              'not for a method they approximate' % (T.max_sigdigits, T.max_decimals))
    if prime is not None and T.root is not None:
        print('warning: the root line is not used modulo a prime. %s, and the program cannot tell which root mod %d '
              'corresponds to the real root in [%.15g, %.15g]. If m is irreducible over Q this does not matter (a '
              'failure at any root proves the residual nonzero in Q(theta), so also at the real root). If m is '
              'reducible, the printed lines and the exit status may concern only factors of m other than the one '
              'that contains the real root (a factor without a root mod %d is not checked at all); the exact mode '
              '(no PRIME) follows the real root through every split.' % (
                  'Only the root given by --root-mod is checked' if rootmod is not None else
                  'Every root of m modulo %d is checked' % prime, prime, float(T.root[0]), float(T.root[1]), prime))
    for (i, j, dl) in perts:
        if not (1 <= i <= T.s and 1 <= j <= T.s):
            raise ValueError('--perturb %d %d: indices must satisfy 1 <= i, j <= s = %d' % (i, j, T.s))
        if T.tower is not None:
            pd = dict(T.A[i - 1][j - 1])
            z = (0,) * len(T.tower)
            pd[z] = pd.get(z, Fraction(0)) + dl
            T.A[i - 1][j - 1] = {e: c for e, c in pd.items() if c}
        else:
            co = list(T.A[i - 1][j - 1]) or [Fraction(0)]
            co[0] = Fraction(co[0]) + dl
            T.A[i - 1][j - 1] = co
        print('perturbed: a_%d,%d += %s' % (i, j, dl))
    t0 = time.time()
    ok_all = True
    if prime is None and T.tower is not None:
        try:
            R, res = run_exact_tower(T, p, test)
        except NotUnit as e:
            raise RuntimeError('%s (this program does not split tower algebras; convert to one variable)' % e)
        where = 'the tower algebra (no zero divisor met: holds at every point of the tower, real or complex)' \
            if res['ok'] else 'the tower algebra'
        if res['ok'] is False:
            where += ' (the residual is a unit: nonzero at every point of the tower)'
        print('[X] ' + describe(res, p, R, where))
        if dims:
            print('    retained per grade 0..%d: %s' % (p - 1, grade_counts(res, p)))
        ok_all &= bool(res['ok']) or res['ok'] is None
    elif prime is None:
        out = run_exact_nf(T, p, test)
        for g, res in out:
            if T.m is None:
                where, R, approx = 'Q', NumberRing([0, 1]), None
            else:
                R = NumberRing(g)
                full = len(g) == len(squarefree_part(T.m))
                gtxt = ' + '.join('%s*x^%d' % (c, k) for k, c in enumerate(g) if c)
                if len(gtxt) > 200:
                    gtxt = gtxt[:200] + '...'
                where = 'Q[x]/(g), deg g = %d, g = %s' % (len(g) - 1, 'the squarefree part of m' if full else
                                                          'a factor of m found by splitting: ' + gtxt)
                rt = ('the root in [%.15g, %.15g]' % (float(T.root[0]), float(T.root[1]))) if T.root else None
                if res['ok']:
                    where += ' (so at every root of g%s)' % ((', in particular at ' + rt) if rt else '')
                elif res['ok'] is False:
                    where += ' (the residual is a unit of Q[x]/(g): nonzero at every root of g%s)' % (
                        (', in particular at ' + rt) if rt else '')
                approx = None
                if res['ok'] is False and T.root is not None:
                    # value at the root theta* itself (interval refined by exact bisection), relative error < 1e-6
                    v = value_at_root(R.to_poly(res['residual']), g, T.root[0], T.root[1])
                    approx = fmt_sci(v) if v is not None else None
            print('[X] ' + describe(res, p, R, where, approx))
            if dims:
                print('    retained per grade 0..%d: %s' % (p - 1, grade_counts(res, p)))
            ok_all &= bool(res['ok']) or res['ok'] is None
    else:
        if prime <= p:
            raise ValueError('the prime must exceed the order P (1/k for k <= P is needed)')
        F = PrimeField(prime)
        if T.tower is not None:
            pts = tower_points_mod_p(T, F)
            if not pts:
                raise ValueError('the tower has no point modulo %d; choose another prime' % prime)
            for pt in pts:
                A, b = map_entries(T, F, lambda pd: polydict_mod_p(pd, pt, F))
                res = check(A, b, p, F, test)
                print('[M] ' + describe(res, p, F, 'F_%d (variables -> %s)' % (prime, pt)))
                if dims:
                    print('    retained per grade 0..%d: %s' % (p - 1, grade_counts(res, p)))
                ok_all &= bool(res['ok']) or res['ok'] is None
            roots = []
        elif T.m is None:
            roots = [None]
        else:
            if F.from_rational(T.m[-1]) == 0:
                raise ValueError('the leading coefficient of m is divisible by %d' % prime)
            roots = roots_mod_p(T.m, prime) if rootmod is None else [rootmod % prime]
            for r in roots:
                if poly_mod_p(T.m, r, F) != 0:
                    raise ValueError('%d is not a root of m modulo %d' % (r, prime))
            if not roots:
                raise ValueError('m has no root modulo %d; choose another prime' % prime)
            dsf = len(squarefree_part(T.m)) - 1
            if rootmod is None and len(roots) < dsf:
                print('note: m has %d distinct roots modulo %d, fewer than the degree %d of its squarefree part. If m '
                      'is reducible over Q, a factor of m with no root modulo %d is not checked at all (and a real '
                      'root may lie in such a factor); the exact mode (no PRIME) checks every factor.' % (
                          len(roots), prime, dsf, prime))
        for r in roots:
            if r is None:
                A, b = map_entries(T, F, lambda co: F.from_rational(co[0]))
                where = 'F_%d' % prime
            else:
                A, b = map_entries(T, F, lambda co: poly_mod_p(co, r, F))
                where = 'F_%d (x -> %d)' % (prime, r)
            res = check(A, b, p, F, test)
            print('[M] ' + describe(res, p, F, where))
            if dims:
                print('    retained per grade 0..%d: %s' % (p - 1, grade_counts(res, p)))
            ok_all &= bool(res['ok']) or res['ok'] is None
    print('time %.2f s, peak memory %.0f MB' % (time.time() - t0, peak_mb()))
    return 0 if ok_all else 1


def _error_exit(msg):
    """print the error and exit with status 2, also if printing fails (e.g. out of memory)"""
    try:
        sys.stdout.flush()
        print('error: %s' % msg)
        sys.stdout.flush()
    except BaseException:
        pass
    os._exit(2)


if __name__ == '__main__':
    # exit status 1 means "a condition fails" and nothing else: every exception gives 2 (checks A-C1, B-2)
    try:
        code = main(sys.argv[1:])
    except (TableauError, ValueError, ZeroDivisionError, RuntimeError, NotUnit, OSError) as e:
        _error_exit(e)
    except MemoryError:
        _error_exit('out of memory (MemoryError)')
    except Exception as e:
        _error_exit('unexpected %s: %s' % (type(e).__name__, e))
    sys.exit(code)
