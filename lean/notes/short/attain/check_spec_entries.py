"""Independent check of the tableau entries of lean/RKShort/Attain/Spec.lean (attainment, round 1 check).

Written by the round-1 statement checker (CHECK-attain-round1.md). Read-only on every other file.

Usage (from the project root):
    python3 -I lean/notes/short/attain/check_spec_entries.py [UPSTREAM_TABLEAUX_JSON]

What it does, all in exact arithmetic (Fractions; Q(sqrt 21) as pairs u + v*sqrt21):
 1. Parses the Lean literals of Spec.lean with its own parser (`!![..; ..]`, `![..]`, rationals,
    `u + v * Real.sqrt 21`), with matrix sizes from the `Matrix (Fin n) (Fin n)` / `Fin n ->` types.
 2. Compares every entry (zeros and the upper triangle included) with the original sources:
    * figures/structure/rkstruct.py `_classical` ("erk5", "erk6"; Cooper-Verner default branch) by calling the
      function itself (exact Fractions) for erk5/erk6; for Cooper-Verner (a) by executing the function's source
      text with `w` replaced by an exact symbolic sqrt(21) of this script (class QS), and (b) by checking that
      every QS value, evaluated at the module's own rational stand-in w0, equals the module's Fraction exactly;
    * data/rk79_F4_order7.txt (`a i j value`, `b i value`; missing entries = 0);
    * hand transcriptions (typed for this check) of Butcher (1964), J. Austral. Math. Soc. 4, p. 192, first
      array (order 6), and of Cooper-Verner as printed in Butcher (2016), Numerical Methods for ODEs, 3rd ed.,
      p. 210;
    * optionally the upstream examples/tableaux.json of Shonanu/rk79-structure (entry F4_example).
 3. Compares the certificate tableaux of RKShort/Attain/Cert*.lean (qp/qm literals) with the Spec entries.
 4. Checks every rooted-tree order condition through order p exactly (own tree enumeration; counts A000081),
    and reports the first failure at order p+1; prints c = A1 and sum(b) (sanity).
 5. Negative controls with the mirror checker of gen_cert.py (imported, not modified) on the certificates
    parsed from the Lean files: unchanged -> True; every single lower-triangular entry of A and every entry of
    b perturbed by 1/1000 (one at a time) -> the soundness implication "check True => all trees hold" is
    tested, and the number of perturbations that pass `check` is printed; an upper-triangular perturbation
    makes check_lower False.
Exit status 0 if all comparisons agree and all expected outcomes hold; raises otherwise (fail fast).
"""
import ast
import inspect
import json
import os
import re
import sys
from fractions import Fraction as Fr

ROOT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))
ATT = os.path.join(ROOT, 'lean', 'RKShort', 'Attain')


# ------------------------------------------------------------------------------------------------------------
# Exact Q(sqrt 21)
# ------------------------------------------------------------------------------------------------------------

class QS:
    """u + v*sqrt(21), u, v rational."""
    __slots__ = ('u', 'v')

    def __init__(self, u, v=0):
        self.u, self.v = Fr(u), Fr(v)

    @staticmethod
    def of(x):
        return x if isinstance(x, QS) else QS(x)

    def __add__(self, o): o = QS.of(o); return QS(self.u + o.u, self.v + o.v)
    __radd__ = __add__
    def __sub__(self, o): o = QS.of(o); return QS(self.u - o.u, self.v - o.v)
    def __rsub__(self, o): return QS.of(o) - self
    def __neg__(self): return QS(-self.u, -self.v)

    def __mul__(self, o):
        o = QS.of(o)
        return QS(self.u * o.u + 21 * self.v * o.v, self.u * o.v + self.v * o.u)
    __rmul__ = __mul__

    def __truediv__(self, o):
        o = QS.of(o)
        if o.v != 0:
            raise ValueError('division by an irrational element is not expected here')
        return QS(self.u / o.u, self.v / o.u)

    def __eq__(self, o): o = QS.of(o); return self.u == o.u and self.v == o.v
    def __hash__(self): return hash((self.u, self.v))
    def at(self, w): return self.u + self.v * w
    def flt(self): return float(self.u) + float(self.v) * 21 ** 0.5
    def __repr__(self): return '%s' % self.u if self.v == 0 else '(%s + %s r21)' % (self.u, self.v)


SQ21 = QS(0, 1)

# ------------------------------------------------------------------------------------------------------------
# Parser for the Lean literals
# ------------------------------------------------------------------------------------------------------------

TOK = re.compile(r'\s*(Real\.sqrt\s+21|\d+|[-+*/()])')


def parse_expr(s):
    """Lean term over R built from natural literals, + - * /, unary -, parentheses and `Real.sqrt 21`.
    Precedences as in Lean 4: + - (65, left), * / (70, left), unary - (75), application (max)."""
    toks, pos = [], 0
    s = s.strip()
    while pos < len(s):
        m = TOK.match(s, pos)
        if not m:
            raise ValueError('cannot tokenize %r at %d' % (s, pos))
        toks.append(m.group(1))
        pos = m.end()
    i = [0]

    def peek(): return toks[i[0]] if i[0] < len(toks) else None

    def eat(t=None):
        x = toks[i[0]]
        if t is not None and x != t:
            raise ValueError('expected %s, got %s in %r' % (t, x, s))
        i[0] += 1
        return x

    def atom():
        t = peek()
        if t == '(':
            eat('('); v = add(); eat(')'); return v
        if t is not None and t.startswith('Real.sqrt'):
            eat(); return SQ21
        if t is not None and t.isdigit():
            eat(); return QS(int(t))
        raise ValueError('unexpected %r in %r' % (t, s))

    def unary():
        if peek() == '-':
            eat('-'); return -unary()
        return atom()

    def mul():
        v = unary()
        while peek() in ('*', '/'):
            op = eat()
            r = unary()
            v = v * r if op == '*' else v / r
        return v

    def add():
        v = mul()
        while peek() in ('+', '-'):
            op = eat()
            r = mul()
            v = v + r if op == '+' else v - r
        return v

    v = add()
    if i[0] != len(toks):
        raise ValueError('trailing tokens in %r' % s)
    return v


def bracket_body(text, start):
    """text[start] == '['; return the content up to the matching ']'."""
    assert text[start] == '['
    depth = 0
    for k in range(start, len(text)):
        if text[k] == '[':
            depth += 1
        elif text[k] == ']':
            depth -= 1
            if depth == 0:
                return text[start + 1:k]
    raise ValueError('unbalanced brackets')


def split_top(s, sep):
    out, depth, cur = [], 0, ''
    for ch in s:
        if ch in '([⟨':
            depth += 1
        elif ch in ')]⟩':
            depth -= 1
        if ch == sep and depth == 0:
            out.append(cur); cur = ''
        else:
            cur += ch
    out.append(cur)
    return out


def parse_spec(path):
    text = open(path).read()
    mats, vecs = {}, {}
    for m in re.finditer(r'def (\w+) : Matrix \(Fin (\d+)\) \(Fin (\d+)\) ℝ := !!\[', text):
        name, n1, n2 = m.group(1), int(m.group(2)), int(m.group(3))
        body = bracket_body(text, m.end() - 1)
        rows = [split_top(r, ',') for r in split_top(body, ';')]
        A = [[parse_expr(x) for x in r] for r in rows]
        if len(A) != n1 or any(len(r) != n2 for r in A):
            raise ValueError('%s: shape %dx%s does not match the declared type %dx%d'
                             % (name, len(A), {len(r) for r in A}, n1, n2))
        mats[name] = A
    for m in re.finditer(r'def (\w+) : Fin (\d+) → ℝ := !\[', text):
        name, n = m.group(1), int(m.group(2))
        body = bracket_body(text, m.end() - 1)
        b = [parse_expr(x) for x in split_top(body, ',')]
        if len(b) != n:
            raise ValueError('%s: length %d, declared %d' % (name, len(b), n))
        vecs[name] = b
    return mats, vecs


# Certificates: qp n d / qm n d, pairs (x, y) = x + y sqrt21 for Cooper-Verner
QLIT = re.compile(r'(qp|qm) (\d+) (\d+)')


def qlit(s):
    m = QLIT.fullmatch(s.strip())
    if not m:
        raise ValueError('bad literal %r' % s)
    v = Fr(int(m.group(2)), int(m.group(3)))
    return v if m.group(1) == 'qp' else -v


def parse_elem(s, quad):
    s = s.strip()
    if quad:
        assert s[0] == '(' and s[-1] == ')', s
        x, y = split_top(s[1:-1], ',')
        return (qlit(x), qlit(y))
    return qlit(s)


def parse_list(s, quad):
    s = s.strip()
    assert s[0] == '[' and s[-1] == ']', s[:40]
    return [parse_elem(x, quad) for x in split_top(s[1:-1], ',')] if s[1:-1].strip() else []


def parse_cert(path, quad):
    text = open(path).read()
    s = int(re.search(r'\n  s := (\d+)', text).group(1))
    p = int(re.search(r'\n  p := (\d+)', text).group(1))
    a0 = text.index('\n  A := ') + len('\n  A := ')
    Abody = bracket_body(text, a0)
    A = [parse_list(r, quad) for r in split_top(Abody, ',')]
    b0 = text.index('\n  b := ') + len('\n  b := ')
    b = parse_list('[' + bracket_body(text, b0) + ']', quad)
    B0 = text.index('\n  B := ') + len('\n  B := ')
    Bbody = bracket_body(text, B0)
    B = []
    for item in split_top(Bbody, ','):
        item = item.strip()
        assert item.startswith('⟨⟨') and item.endswith('⟩'), item[:30]
        inner = item[2:-1]                      # "[st], [po]⟩, grade, piv"
        vpart, grade, piv = inner.rsplit(',', 2)
        vpart = vpart.strip()
        assert vpart.endswith('⟩')
        st, po = split_top(vpart[:-1], ',')
        B.append({'v': (parse_list(st, quad), parse_list(po, quad)), 'grade': int(grade), 'piv': int(piv)})
    return s, p, A, b, B


# ------------------------------------------------------------------------------------------------------------
# Sources
# ------------------------------------------------------------------------------------------------------------

def full(Arows, s, conv=lambda x: QS(x)):
    """rows of a strictly lower triangular tableau (row i has length i or s) -> s x s QS matrix"""
    M = [[QS(0)] * s for _ in range(s)]
    for i, row in enumerate(Arows):
        for j, x in enumerate(row):
            M[i][j] = conv(x)
    return M


def sources():
    sys.path.insert(0, os.path.join(ROOT, 'figures', 'structure'))
    import rkstruct
    out = {}
    for nm in ('erk5', 'erk6'):
        A, b = rkstruct._classical(nm)
        s = len(b)
        assert len(A) == s
        out[nm] = (full(A, s), [QS(x) for x in b])
    # Cooper-Verner: (a) symbolic sqrt(21) in the function's own source text
    src = inspect.getsource(rkstruct._classical)
    line = 'w = Fraction(isqrt(21 << 2000), 1 << 1000)'
    assert src.count(line) == 1
    ns = {'Fraction': Fr, '__SQ': SQ21}
    exec(src.replace(line, 'w = __SQ'), ns)
    A, b = ns['_classical']('erk8')
    s = len(b)
    cv = (full(A, s, QS.of), [QS.of(x) for x in b])
    # (b) the module's own rational numbers: QS value at w0 == module Fraction, exactly
    A0, b0 = rkstruct._classical('erk8')
    from math import isqrt
    w0 = Fr(isqrt(21 << 2000), 1 << 1000)
    assert w0.denominator > 10 ** 250, 'w0 should have a large denominator'
    for i in range(s):
        for j in range(s):
            x0 = A0[i][j] if j < len(A0[i]) else 0
            assert cv[0][i][j].at(w0) == x0, ('erk8 a', i, j)
    for i in range(s):
        assert cv[1][i].at(w0) == b0[i], ('erk8 b', i)
    out['erk8'] = cv
    # rk79 F4 data file
    s = 9
    A = [[QS(0)] * s for _ in range(s)]
    bb = [QS(0)] * s
    seen = set()
    for ln in open(os.path.join(ROOT, 'data', 'rk79_F4_order7.txt')):
        t = ln.split()
        if not t or t[0].startswith('#'):
            continue
        key = tuple(t[:-1])
        assert key not in seen, key
        seen.add(key)
        if t[0] == 'a':
            A[int(t[1]) - 1][int(t[2]) - 1] = QS(Fr(t[3]))
        elif t[0] == 'b':
            bb[int(t[1]) - 1] = QS(Fr(t[2]))
        else:
            raise ValueError(ln)
    out['rk79'] = (A, bb)
    return out


def F(x):
    return QS(Fr(x))


def hand_butcher1964_order6():
    """Butcher (1964), J. Austral. Math. Soc. 4, 179-194, p. 192, first array (lambda = 4, mu = 1/3)."""
    A = [[], ['1/3'], ['0', '2/3'], ['1/12', '1/3', '-1/12'], ['-1/16', '9/8', '-3/16', '-3/8'],
         ['0', '9/8', '-3/8', '-3/4', '1/2'], ['9/44', '-9/11', '63/44', '18/11', '0', '-16/11']]
    b = ['11/120', '0', '27/40', '27/40', '-4/15', '-4/15', '11/120']
    return full(A, 7, F), [F(x) for x in b]


def hand_butcher2016_cv():
    """Cooper-Verner as printed in Butcher (2016), 3rd ed., p. 210 (entries (u + v sqrt21)/d typed as (u, v, d))."""
    def e(u, v, d): return QS(Fr(u, d), Fr(v, d))
    z = QS(0)
    A = [[],
         [e(1, 0, 2)],
         [e(1, 0, 4), e(1, 0, 4)],
         [e(1, 0, 7), e(-7, -3, 98), e(21, 5, 49)],
         [e(11, 1, 84), z, e(18, 4, 63), e(21, -1, 252)],
         [e(5, 1, 48), z, e(9, 1, 36), e(-231, 14, 360), e(63, -7, 80)],
         [e(10, -1, 42), z, e(-432, 92, 315), e(633, -145, 90), e(-504, 115, 70), e(63, -13, 35)],
         [e(1, 0, 14), z, z, z, e(14, -3, 126), e(13, -3, 63), e(1, 0, 9)],
         [e(1, 0, 32), z, z, z, e(91, -21, 576), e(11, 0, 72), e(-385, -75, 1152), e(63, 13, 128)],
         [e(1, 0, 14), z, z, z, e(1, 0, 9), e(-733, -147, 2205), e(515, 111, 504), e(-51, -11, 56),
          e(132, 28, 245)],
         [z, z, z, z, e(-42, 7, 18), e(-18, 28, 45), e(-273, -53, 72), e(301, 53, 72), e(28, -28, 45),
          e(49, -7, 18)]]
    b = [e(1, 0, 20), z, z, z, z, z, z, e(49, 0, 180), e(16, 0, 45), e(49, 0, 180), e(1, 0, 20)]
    # printed nodes c, for the row-sum check
    c = [z, e(1, 0, 2), e(1, 0, 2), e(7, 1, 14), e(7, 1, 14), e(1, 0, 2), e(7, -1, 14), e(7, -1, 14), e(1, 0, 2),
         e(7, 1, 14), e(1, 0, 1)]
    return full(A, 11, QS.of), b, c


def upstream_rk79(path):
    d = json.load(open(path))
    e = [t for t in d['tableaux'] if t.get('name') == 'F4_example']
    assert len(e) == 1
    e = e[0]
    A = [[F(x) for x in row] for row in e['A']]
    b = [F(x) for x in e['b']]
    c = [F(x) for x in e['c']]
    return A, b, c


# ------------------------------------------------------------------------------------------------------------
# Rooted trees and exact order conditions
# ------------------------------------------------------------------------------------------------------------

def trees_by_order(nmax):
    """canonical unlabeled rooted trees: a tree is a sorted tuple of its children (index pairs)."""
    T = {1: [()]}
    idx = {}

    def forests(n, maxkey):
        """multisets of trees with total order n, children in nonincreasing key order"""
        if n == 0:
            yield ()
            return
        for m in range(n, 0, -1):
            for k, t in enumerate(T[m]):
                key = (m, k)
                if key > maxkey:
                    continue
                for rest in forests(n - m, key):
                    yield ((m, k),) + rest
    for n in range(2, nmax + 1):
        T[n] = list(forests(n - 1, (n, 0)))
    return T


def order_conditions(A, b, pmax):
    """{n: [(tree, ok)]} for n <= pmax, exact."""
    s = len(b)
    T = trees_by_order(pmax)
    counts = [len(T[n]) for n in range(1, pmax + 1)]
    expect = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719][:pmax]
    assert counts == expect, (counts, expect)
    Phi, gam = {}, {}
    res = {}
    for n in range(1, pmax + 1):
        res[n] = []
        for k, ch in enumerate(T[n]):
            v = [QS(1)] * s
            g = n
            for key in ch:
                w = Phi[key]
                Aw = [sum((A[i][j] * w[j] for j in range(s)), QS(0)) for i in range(s)]
                v = [v[i] * Aw[i] for i in range(s)]
                g *= gam[key]
            Phi[(n, k)], gam[(n, k)] = v, g
            lhs = sum((b[i] * v[i] for i in range(s)), QS(0))
            res[n].append(((n, k), lhs == QS(Fr(1, g))))
    return res


def first_failure(A, b, pmax):
    res = order_conditions(A, b, pmax)
    for n in range(1, pmax + 1):
        bad = [t for t, ok in res[n] if not ok]
        if bad:
            return n, len(bad), len(res[n])
    return None


# ------------------------------------------------------------------------------------------------------------
# Main
# ------------------------------------------------------------------------------------------------------------

def same(M1, M2):
    return len(M1) == len(M2) and all(len(r1) == len(r2) and all(x == y for x, y in zip(r1, r2))
                                      for r1, r2 in zip(M1, M2))


def main():
    mats, vecs = parse_spec(os.path.join(ATT, 'Spec.lean'))
    print('Spec.lean: matrices', {k: len(v) for k, v in mats.items()}, 'vectors', {k: len(v) for k, v in vecs.items()})
    src = sources()
    cases = [('erk5', 'erk5', 5, 'CertErk5.lean'), ('butcher6', 'erk6', 6, 'CertButcher6.lean'),
             ('rk79F4', 'rk79', 7, 'CertRk79F4.lean'), ('cooperVerner8', 'erk8', 8, 'CertCooperVerner8.lean')]
    assert set(mats) == {c[0] + 'A' for c in cases} and set(vecs) == {c[0] + 'b' for c in cases}
    nent = 0
    for nm, sk, p, cf in cases:
        A, b = mats[nm + 'A'], vecs[nm + 'b']
        As, bs = src[sk]
        s = len(b)
        assert len(A) == s == len(As) == len(bs)
        for i in range(s):
            for j in range(s):
                assert A[i][j] == As[i][j], (nm, 'a', i + 1, j + 1, A[i][j], As[i][j])
                nent += 1
            assert b[i] == bs[i], (nm, 'b', i + 1, b[i], bs[i])
            nent += 1
        print('%-14s s=%2d: all %d entries of A and %d of b equal the source (%s)' % (nm, s, s * s, s, sk))
    # hand transcriptions of the printed sources
    A6, b6 = hand_butcher1964_order6()
    assert same(A6, mats['butcher6A']) and b6 == vecs['butcher6b']
    print('butcher6       equals Butcher (1964) p. 192, first array (hand transcription)')
    Acv, bcv, ccv = hand_butcher2016_cv()
    assert same(Acv, mats['cooperVerner8A']) and bcv == vecs['cooperVerner8b']
    assert [sum(r, QS(0)) for r in Acv] == ccv
    print('cooperVerner8  equals Butcher (2016) p. 210 (hand transcription); row sums = printed c')
    if len(sys.argv) > 1:
        Au, bu, cu = upstream_rk79(sys.argv[1])
        assert same(Au, mats['rk79F4A']) and bu == vecs['rk79F4b']
        assert [sum(r, QS(0)) for r in Au] == cu
        print('rk79F4         equals upstream tableaux.json F4_example; its c = row sums of A')
    # certificates
    for nm, sk, p, cf in cases:
        quad = nm == 'cooperVerner8'
        s, pc, A, b, B = parse_cert(os.path.join(ATT, cf), quad)
        conv = (lambda x: QS(x[0], x[1])) if quad else (lambda x: QS(x))
        assert pc == p and s == len(vecs[nm + 'b'])
        assert same([[conv(x) for x in r] for r in A], mats[nm + 'A']), nm
        assert [conv(x) for x in b] == vecs[nm + 'b'], nm
        print('%-14s certificate %s: s=%d p=%d, tableau equals Spec; %d basis vectors' % (nm, cf, s, pc, len(B)))
    # exact order conditions, all rooted trees
    for nm, sk, p, cf in cases:
        A, b = mats[nm + 'A'], vecs[nm + 'b']
        s = len(b)
        assert all(A[i][j] == QS(0) for i in range(s) for j in range(i, s)), nm + ' not strictly lower'
        ff = first_failure(A, b, p + 1)
        assert ff is not None and ff[0] == p + 1, (nm, ff)
        c = [sum(r, QS(0)) for r in A]
        print('%-14s all rooted trees through order %d hold exactly; order %d: %d of %d fail; sum b = %s; '
              'c = %s' % (nm, p, p + 1, ff[1], ff[2], sum(b, QS(0)), ['%.6f' % x.flt() for x in c]))
    # negative controls with the mirror checker
    sys.path.insert(0, os.path.join(ROOT, 'lean', 'notes', 'short', 'attain'))
    import gen_cert as G
    eps = Fr(1, 1000)
    for nm, sk, p, cf in cases:
        quad = nm == 'cooperVerner8'
        ar = G.QuadA(G.QA(), Fr(21), Fr(0)) if quad else G.QA()
        s, pc, A, b, B = parse_cert(os.path.join(ATT, cf), quad)
        ok, nE, nM = G.check(ar, s, pc, A, b, B)
        assert ok and G.check_lower(ar, A), nm
        npass = ntot = 0
        conv = (lambda x: QS(x[0], x[1])) if quad else (lambda x: QS(x))

        def pert(x):
            return (x[0] + eps, x[1]) if quad else x + eps
        spots = [('a', i, j) for i in range(s) for j in range(i)] + [('b', i, None) for i in range(s)]
        for kind, i, j in spots:
            A2 = [list(r) for r in A]
            b2 = list(b)
            if kind == 'a':
                A2[i][j] = pert(A2[i][j])
            else:
                b2[i] = pert(b2[i])
            ok2, _, _ = G.check(ar, s, pc, A2, b2, B)
            ntot += 1
            if ok2:
                npass += 1
                ff = first_failure([[conv(x) for x in r] for r in A2], [conv(x) for x in b2], pc)
                assert ff is None, ('UNSOUND: check passes on a tableau failing order conditions', nm, kind, i, j)
        A3 = [list(r) for r in A]
        A3[0][s - 1] = pert(A3[0][s - 1])
        assert not G.check_lower(ar, A3)
        # p + 1 with the same basis must fail
        ok4, _, _ = G.check(ar, s, pc + 1, A, b,
                            [{'v': (e['v'][0], e['v'][1] + [ar.zero]), 'grade': e['grade'], 'piv': e['piv']}
                             for e in B])
        assert not ok4
        print('%-14s mirror check: unchanged True (%d E, %d M checks); %d of %d single-entry perturbations '
              '(+1/1000) pass check (each such case verified to keep all order conditions); upper-triangle '
              'perturbation fails check_lower; p+1 fails' % (nm, nE, nM, npass, ntot))
    print('compared %d Spec entries; ALL OK' % nent)


if __name__ == '__main__':
    main()
