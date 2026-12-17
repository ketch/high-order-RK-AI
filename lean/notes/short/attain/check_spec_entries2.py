#!/usr/bin/env python3
"""Independent check of the attainment statements of round 2 (orders 10 and 9).

Written for lean/notes/short/CHECK-attain-round2.md (brief_attcheck2.md). It does not import the project's generators
or converters (gen_spec.py, gen9.py, conv_stepanov.py, wit_gen.py): the Lean sources and the data files are parsed here.

Run from the project root:   python3 -I lean/notes/short/attain/check_spec_entries2.py [PART ...]
PART is any of: entries10 num10 entries9 num9 witness neg10 neg9 mutate (default: all), or spaninput=FILE
(writes the Spec10 tableau as a spancheck input; run spancheck.py FILE 10 on it).
Exit status 0 = every check passed; 1 = a check failed (the failing check is printed); 2 = error.

Checks
  entries10  every entry of stepanov10A / stepanov10b (Spec10.lean) against data/stepanov15_order10.txt
             (row order: 15 rows c, 15 rows b, then the strict lower part of A row by row; Stepanov 2025, Sec. 5);
             the definitions of stepAlpha, stepBeta, stepEntry and the two targets, as text.          [exact]
  num10      50 digits: c = A1 against the file's c rows; every rooted-tree condition through order 10 (1205 trees);
             the order-11 trees (some must fail).                                                     [numerical]
  entries9   moeniusF/P0/P1, moenius9A, moenius9b (Spec9.lean) against data/moenius13_order9_tower.json
             (tower.F, P0, P1, uv, system.fixed; unlisted coordinates are 0); definitions as text.     [exact]
  num9       real roots of F (Sturm count, exact), the discriminant P1^2 + 4 P0 at each (interval arithmetic), the
             16 real points; at each: row sums (c3 = theta, c12 = y), every condition through order 9 (486 trees);
             at the Point9 point: comparison with embedding 4 of data/moenius13_order9_16_embeddings.json,
             the larger-root condition, order 10 fails.                                              [exact/interval/numerical]
  witness    lean/RKBound/Witness/Data/{Tower,Tableau}.lean (tw, lo, hi, Arows, bv) against the JSON.  [exact]
  neg10/neg9 negative controls: single-entry perturbations make some order condition fail.            [numerical]
  mutate     positive control of the comparisons: one literal changed in a copy of the Lean text is reported.
"""
import json
import re
import sys
from fractions import Fraction as Fr

import mpmath
from mpmath import mp, mpf

ROOT = '.'
SPEC10 = 'lean/RKShort/Attain/Spec10.lean'
SPEC9 = 'lean/RKShort/Attain/Spec9.lean'
DATA10 = 'data/stepanov15_order10.txt'
DATA9 = 'data/moenius13_order9_tower.json'
EMB9 = 'data/moenius13_order9_16_embeddings.json'
WTOWER = 'lean/RKBound/Witness/Data/Tower.lean'
WTAB = 'lean/RKBound/Witness/Data/Tableau.lean'

FAILS = []


def check(cond, msg):
    if not cond:
        FAILS.append(msg)
        print('FAIL:', msg)
    return cond


def norm_ws(s):
    return ' '.join(s.split())


def strip_comments(s):
    """Remove Lean line comments (-- to end of line). Block comments are not expected inside the bodies parsed."""
    return '\n'.join(l.split('--', 1)[0] for l in s.split('\n'))


def top_split(body, open_tok):
    """From the first open_tok in body, split the bracketed literal at top level on ',' and ';'.
    Returns (entries, row_breaks): row_breaks lists entry indices after which a ';' occurred."""
    k = body.index(open_tok) + len(open_tok)
    depth, cur, ents, rows = 0, '', [], []
    for ch in body[k:]:
        if ch == '[':
            depth += 1
        if ch == ']':
            if depth == 0:
                break
            depth -= 1
        if depth == 0 and ch in ',;':
            ents.append(cur.strip())
            cur = ''
            if ch == ';':
                rows.append(len(ents))
        else:
            cur += ch
    else:
        raise ValueError('unterminated literal')
    ents.append(cur.strip())
    return ents, rows


def def_body(text, name, nxt=None):
    i = text.index('def ' + name + ' ')
    j = text.index('\ndef ', i + 1) if nxt is None else text.index(nxt, i + 1)
    # cut a following doc comment
    seg = text[i:j]
    d = seg.find('/--')
    return seg[:d] if d >= 0 else seg


def int_tok(t):
    m = re.fullmatch(r'\(?\s*(-?\d+)\s*\)?', t)
    if not m:
        raise ValueError('not an integer literal: %r' % t[:80])
    return int(m.group(1))


def rat_tok(t):
    t = t.strip()
    m = re.fullmatch(r'\(?\s*(-?\d+)\s*(?:/\s*(\d+))?\s*(?:: ℚ)?\s*\)?', t)
    if not m:
        raise ValueError('not a rational literal: %r' % t[:80])
    return Fr(int(m.group(1)), int(m.group(2) or 1))


def strip0(l):
    l = list(l)
    while l and l[-1] == 0:
        l.pop()
    return l


# ---------------------------------------------------------------------------------------------- rooted trees

def trees_by_order(nmax):
    """Rooted trees as sorted tuples of children (canonical), grouped by order. Counts must be A000081."""
    T = {1: [()]}
    order = {(): 1}
    for n in range(2, nmax + 1):
        res = set()
        # multisets of trees of total order n-1
        alltrees = [t for k in range(1, n) for t in T[k]]
        alltrees.sort()
        idx = {t: i for i, t in enumerate(alltrees)}

        def gen(rem, start, acc):
            if rem == 0:
                res.add(tuple(sorted(acc)))
                return
            for i in range(start, len(alltrees)):
                t = alltrees[i]
                if order[t] <= rem:
                    gen(rem - order[t], i, acc + [t])
        gen(n - 1, 0, [])
        T[n] = sorted(res)
        for t in T[n]:
            order[t] = n
    return T, order


A000081 = [1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842]


def gamma(t, order, memo={}):
    if t not in memo:
        g = order[t]
        for c in t:
            g *= gamma(c, order)
        memo[t] = g
    return memo[t]


def residuals(A, b, trees, order, nmax):
    """b . Phi(t) - 1/gamma(t) for all trees up to nmax (A as list of rows of mpf)."""
    s = len(b)
    Phi, APhi = {}, {}
    out = {}
    for n in range(1, nmax + 1):
        for t in trees[n]:
            v = [mpf(1)] * s
            for c in t:
                w = APhi[c]
                v = [x * y for x, y in zip(v, w)]
            Phi[t] = v
            APhi[t] = [mpmath.fsum(A[i][j] * v[j] for j in range(i)) for i in range(s)]
            out[t] = mpmath.fsum(x * y for x, y in zip(b, v)) - mpf(1) / gamma(t, order)
    return out


def tree_str(t):
    return '[' + ''.join(tree_str(c) if c else 'τ' for c in t) + ']' if t else 'τ'


# ---------------------------------------------------------------------------------------------- order 10

def parse_spec10(text):
    """Returns A (15x15 of None or 9-tuples), b (15 of 9-tuples), and the definition texts."""
    defs = {}
    for name in ('stepAlpha', 'stepBeta', 'stepEntry', 'stepanov10Statement', 'Least10Statement'):
        defs[name] = norm_ws(strip_comments(def_body(text, name, '\n/--' if name != 'Least10Statement' else '\nend')))
    bodyA = strip_comments(def_body(text, 'stepanov10A'))
    bodyb = strip_comments(def_body(text, 'stepanov10b'))
    check(re.search(r'def stepanov10A : Matrix \(Fin 15\) \(Fin 15\) ℝ := !!\[', bodyA), 'type of stepanov10A')
    check(re.search(r'def stepanov10b : Fin 15 → ℝ := !\[', bodyb), 'type of stepanov10b')

    def entry(e):
        if e == '0':
            return None
        m = re.fullmatch(r'stepEntry\s+(.*)', e, re.S)
        if not m:
            raise ValueError('unexpected entry %r' % e[:80])
        toks = re.findall(r'\(\s*-\s*\d+\s*\)|-?\d+|\S+', m.group(1))
        if len(toks) != 9:
            raise ValueError('stepEntry with %d arguments' % len(toks))
        v = tuple(int_tok(x.replace(' ', '')) for x in toks)
        if v[8] < 0:
            raise ValueError('negative denominator')
        return v
    ents, rows = top_split(bodyA, '!![')
    check(len(ents) == 225 and rows == [15 * k for k in range(1, 15)], 'stepanov10A is 15 x 15 (rows by ;)')
    A = [[entry(ents[15 * i + j]) for j in range(15)] for i in range(15)]
    entsb, rowsb = top_split(bodyb, '![')
    check(len(entsb) == 15 and rowsb == [], 'stepanov10b has 15 entries')
    b = [entry(e) for e in entsb]
    return A, b, defs


def read_data10():
    L = [l.split() for l in open(DATA10) if l.strip() and not l.startswith('#')]
    check(len(L) == 135 and all(len(r) == 9 for r in L), 'data file: 135 lines of 9 integers')
    L = [tuple(int(x) for x in r) for r in L]
    check(all(r[8] > 0 for r in L), 'data file: positive denominators')
    c = L[0:15]
    b = L[15:30]
    A = [[None] * 15 for _ in range(15)]
    k = 30
    for i in range(15):
        for j in range(i):
            A[i][j] = L[k]
            k += 1
    check(k == 135, 'data file: 105 lower entries')
    return c, b, A


def q8(v):
    """Element of Q^8 (coefficients in Stepanov's basis) of a 9-tuple, or 0."""
    if v is None:
        return (Fr(0),) * 8
    return tuple(Fr(x, v[8]) for x in v[:8])


EXPECT10 = {
    'stepAlpha': 'def stepAlpha : ℝ := Real.sqrt ((7 + 2 * Real.sqrt 7) / 21)',
    'stepBeta': 'def stepBeta : ℝ := Real.sqrt ((7 - 2 * Real.sqrt 7) / 21)',
    'stepEntry': 'def stepEntry (x₁ x₂ x₃ x₄ x₅ x₆ x₇ x₈ : ℤ) (d : ℕ) : ℝ := (x₁ + x₂ * Real.sqrt 3 + x₃ * Real.sqrt 7 '
                 '+ x₄ * Real.sqrt 21 + x₅ * stepAlpha + x₆ * stepBeta + x₇ * (Real.sqrt 7 * stepAlpha) '
                 '+ x₈ * (Real.sqrt 7 * stepBeta)) / d',
    'stepanov10Statement': 'def stepanov10Statement : Prop := OrderStatement 10 stepanov10A stepanov10b',
    'Least10Statement': 'def Least10Statement : Prop := IsLeast (RealStages 10) 15',
}


def compare10(A, b, defs, dA, db, verbose=True):
    bad = []
    for k, v in EXPECT10.items():
        if defs[k] != v:
            bad.append('definition %s: %r' % (k, defs[k]))
    nlit = 0
    for i in range(15):
        for j in range(15):
            if j >= i:
                if A[i][j] is not None:
                    bad.append('A(%d,%d) on/above the diagonal is not the literal 0' % (i + 1, j + 1))
                continue
            if q8(A[i][j]) != q8(dA[i][j]):
                bad.append('A(%d,%d): Lean %s, data %s' % (i + 1, j + 1, A[i][j], dA[i][j]))
            if A[i][j] is not None and A[i][j] == dA[i][j]:
                nlit += 1
    for i in range(15):
        if q8(b[i]) != q8(db[i]):
            bad.append('b(%d): Lean %s, data %s' % (i + 1, b[i], db[i]))
        elif b[i] == db[i]:
            nlit += 1
    return bad, nlit


def run_entries10():
    text = open(SPEC10).read()
    A, b, defs = parse_spec10(text)
    dc, db, dA = read_data10()
    bad, nlit = compare10(A, b, defs, dA, db)
    for x in bad:
        check(False, 'order 10: ' + x)
    nz = sum(1 for i in range(15) for j in range(i) if A[i][j] is not None)
    print('entries10: 225 + 15 entries compared; lower entries written as stepEntry: %d of 105 (rest literal 0);'
          ' %d stepEntry literals identical to the data line (incl. b); definitions as expected: %s; mismatches: %d'
          % (nz, nlit, all(defs[k] == v for k, v in EXPECT10.items()), len(bad)))
    # literal 0 entries must be zero in the data
    return A, b, dc


def basis_vals(dps):
    mp.dps = dps
    r3, r7, r21 = mpmath.sqrt(3), mpmath.sqrt(7), mpmath.sqrt(21)
    al = mpmath.sqrt((7 + 2 * r7) / 21)
    be = mpmath.sqrt((7 - 2 * r7) / 21)
    return [mpf(1), r3, r7, r21, al, be, r7 * al, r7 * be]


def val10(v, B):
    if v is None:
        return mpf(0)
    return mpmath.fsum(mpf(x) * y for x, y in zip(v[:8], B)) / v[8]


def real10(A, b, B):
    return ([[val10(A[i][j], B) for j in range(15)] for i in range(15)], [val10(x, B) for x in b])


def run_num10(A=None, b=None, dc=None):
    if A is None:
        A, b, _ = parse_spec10(open(SPEC10).read())
        dc = read_data10()[0]
    B = basis_vals(70)
    # Stepanov's Lobatto nodes and weights (Sec. 5): (1 -+ alpha)/2, (1 -+ beta)/2; alpha*beta = sqrt(21)/21
    al, be = B[4], B[5]
    check(abs(al * be - mpmath.sqrt(21) / 21) < mpf(10) ** -65, 'alpha*beta = sqrt(21)/21')
    check(al > be > 0, 'alpha > beta > 0')
    Ar, br = real10(A, b, B)
    c = [val10(x, B) for x in dc]
    rs = max(abs(mpmath.fsum(Ar[i]) - c[i]) for i in range(15))
    check(rs < mpf(10) ** -50, 'order 10: c = A1 to 50 digits (max diff %s)' % mpmath.nstr(rs, 5))
    print('num10: max |A1 - c(file)| = %s; c = %s' % (mpmath.nstr(rs, 3), [mpmath.nstr(x, 6) for x in c]))
    T, order = trees_by_order(11)
    check([len(T[n]) for n in range(1, 12)] == A000081, 'tree counts = A000081')
    res = residuals(Ar, br, T, order, 11)
    r10 = max(abs(res[t]) for n in range(1, 11) for t in T[n])
    fails11 = [t for t in T[11] if abs(res[t]) > mpf(10) ** -30]
    check(r10 < mpf(10) ** -50, 'order 10: all 1205 conditions through order 10 to 50 digits (max %s)'
          % mpmath.nstr(r10, 3))
    check(len(fails11) > 0, 'order 10: some order-11 condition fails')
    t11 = max(T[11], key=lambda t: abs(res[t]))
    print('num10: %d trees through order 10, max residual %s; order 11: %d of %d trees fail (|res| > 1e-30), '
          'largest %s at %s; tall tree [[[...]]] of order 11: residual %s; bushy [τ^10]: %s'
          % (sum(len(T[n]) for n in range(1, 11)), mpmath.nstr(r10, 3), len(fails11), len(T[11]),
             mpmath.nstr(res[t11], 5), tree_str(t11), mpmath.nstr(res[tall(11)], 5),
             mpmath.nstr(res[tuple([()] * 10)], 5)))
    return Ar, br, T, order


def tall(n):
    t = ()
    for _ in range(n - 1):
        t = (t,)
    return t


def perturbed_max(Ar, br, T, order, nmax, i=None, j=None, bi=None, delta=mpf('1e-6')):
    A2 = [row[:] for row in Ar]
    b2 = br[:]
    if bi is not None:
        b2[bi] += delta
    else:
        A2[i][j] += delta
    res = residuals(A2, b2, T, order, nmax)
    t = max((t for n in range(1, nmax + 1) for t in T[n]), key=lambda t: abs(res[t]))
    first = min(order[t] for n in range(1, nmax + 1) for t in T[n] if abs(res[t]) > mpf(10) ** -30)
    return abs(res[t]), t, first


def run_neg10():
    A, b, _ = parse_spec10(open(SPEC10).read())
    dc = read_data10()[0]
    Ar, br, T, order = run_num10(A, b, dc)
    cases = [('a', 5, 0), ('a', 14, 13), ('a', 8, 6), ('a', 12, 3), ('a', 6, 1), ('b', 0, None), ('b', 12, None)]
    for kind, i, j in cases:
        if kind == 'a':
            m, t, first = perturbed_max(Ar, br, T, order, 10, i=i, j=j)
            lab = 'a(%d,%d)' % (i + 1, j + 1)
        else:
            m, t, first = perturbed_max(Ar, br, T, order, 10, bi=i)
            lab = 'b(%d)' % (i + 1)
        check(m > mpf(10) ** -12, 'neg10: perturbation of %s detected' % lab)
        print('neg10: %s += 1e-6: max residual through order 10 = %s (tree %s), first failing order %d'
              % (lab, mpmath.nstr(m, 4), tree_str(t), first))


# ---------------------------------------------------------------------------------------------- order 9

EXPECT9 = {
    'moeniusPoly': 'def moeniusPoly : List ℚ → ℝ → ℝ | [], _ => 0 | c :: cs, θ => (c : ℝ) + θ * moeniusPoly cs θ',
    'Order9Statement': 'def Order9Statement : Prop := ∀ θ y : ℝ, moeniusF θ = 0 → y ^ 2 = moeniusP1 θ * y + '
                       'moeniusP0 θ → OrderStatement 9 (moenius9A θ y) (moenius9b θ y)',
    'Point9Statement': 'def Point9Statement : Prop := ∃ θ y : ℝ, θ ∈ Set.Icc (473/2500 : ℝ) (1893/10000) ∧ '
                       'moeniusF θ = 0 ∧ y ^ 2 = moeniusP1 θ * y + moeniusP0 θ ∧ moeniusP1 θ < 2 * y',
    'Least9Statement': 'def Least9Statement : Prop := IsLeast (RealStages 9) 13',
}


def parse_list(e):
    e = e.strip()
    if not (e.startswith('[') and e.endswith(']')):
        raise ValueError('not a list: %r' % e[:60])
    inner = e[1:-1].strip()
    return [] if not inner else [rat_tok(x) for x in inner.split(',')]


def parse_spec9(text):
    defs = {}
    for name in EXPECT9:
        nxt = '\nend' if name == 'Least9Statement' else '\n/--'
        defs[name] = norm_ws(strip_comments(def_body(text, name, nxt)))
    polys = {}
    for name in ('moeniusF', 'moeniusP0', 'moeniusP1'):
        body = norm_ws(strip_comments(def_body(text, name, '\n/--')))
        m = re.fullmatch(r'def %s \(θ : ℝ\) : ℝ := moeniusPoly (\[[^\]]*\]) θ' % name, body)
        if not m:
            raise ValueError('unexpected definition of %s' % name)
        polys[name] = parse_list(m.group(1))

    def entry(e):
        e = norm_ws(e)
        if e == '0':
            return ([], [])
        m = re.fullmatch(r'moeniusPoly (\[[^\]]*\]) θ \+ moeniusPoly (\[[^\]]*\]) θ \* y', e)
        if m:
            return (parse_list(m.group(1)), parse_list(m.group(2)))
        return ([rat_tok(e)], [])
    bodyA = strip_comments(def_body(text, 'moenius9A', '\n/--'))
    bodyb = strip_comments(def_body(text, 'moenius9b', '\n/--'))
    check(re.search(r'def moenius9A \(θ y : ℝ\) : Matrix \(Fin 13\) \(Fin 13\) ℝ := !!\[', bodyA), 'type of moenius9A')
    check(re.search(r'def moenius9b \(θ y : ℝ\) : Fin 13 → ℝ := !\[', bodyb), 'type of moenius9b')
    ents, rows = top_split(bodyA, '!![')
    check(len(ents) == 169 and rows == [13 * k for k in range(1, 13)], 'moenius9A is 13 x 13')
    A = [[entry(ents[13 * i + j]) for j in range(13)] for i in range(13)]
    entsb, rowsb = top_split(bodyb, '![')
    check(len(entsb) == 13 and rowsb == [], 'moenius9b has 13 entries')
    b = [entry(e) for e in entsb]
    return polys, A, b, defs


def read_json9():
    d = json.load(open(DATA9))
    sysd, tw = d['system'], d['tower']
    check(sysd['s'] == 13 and sysd['p'] == 9, 'JSON: s = 13, p = 9')
    fixed = {k: Fr(v) for k, v in sysd['fixed'].items()}
    free = sysd['free']
    uv = {k: ([Fr(x) for x in v[0]], [Fr(x) for x in v[1]]) for k, v in tw['uv'].items()}
    check(set(free) == set(uv), 'JSON: free coordinates = keys of tower.uv')
    check(not (set(free) & set(fixed)), 'JSON: free and fixed are disjoint')
    names = ['a%d,%d' % (i, j) for i in range(2, 14) for j in range(1, i)] + ['b%d' % i for i in range(1, 14)]
    check(set(free) | set(fixed) <= set(names), 'JSON: every coordinate is a strictly-lower a or a b')
    coord = {}
    for nm in names:
        if nm in uv:
            coord[nm] = (strip0(uv[nm][0]), strip0(uv[nm][1]))
        elif nm in fixed:
            coord[nm] = (strip0([fixed[nm]]), [])
        else:
            coord[nm] = ([], [])
    F = [Fr(int(x)) for x in tw['F']]
    check(all(Fr(x).denominator == 1 for x in tw['F']), 'JSON: F has integer coefficients')
    P0 = [Fr(x) for x in tw['P0']]
    P1 = [Fr(x) for x in tw['P1']]
    nunl = sum(1 for nm in names if nm not in uv and nm not in fixed)
    return F, P0, P1, coord, names, nunl


def compare9(polys, A, b, defs, F, P0, P1, coord):
    bad = []
    for k, v in EXPECT9.items():
        if defs[k] != v:
            bad.append('definition %s: %r' % (k, defs[k][:300]))
    for nm, ref in (('moeniusF', F), ('moeniusP0', P0), ('moeniusP1', P1)):
        if strip0(polys[nm]) != strip0(ref):
            bad.append('%s differs from the JSON' % nm)
    for i in range(13):
        for j in range(13):
            u, v = strip0(A[i][j][0]), strip0(A[i][j][1])
            if j >= i:
                if u or v:
                    bad.append('A(%d,%d) on/above the diagonal is nonzero' % (i + 1, j + 1))
                continue
            if (u, v) != coord['a%d,%d' % (i + 1, j + 1)]:
                bad.append('a%d,%d differs' % (i + 1, j + 1))
    for i in range(13):
        if (strip0(b[i][0]), strip0(b[i][1])) != coord['b%d' % (i + 1)]:
            bad.append('b%d differs' % (i + 1))
    return bad


def run_entries9():
    polys, A, b, defs = parse_spec9(open(SPEC9).read())
    F, P0, P1, coord, names, nunl = read_json9()
    bad = compare9(polys, A, b, defs, F, P0, P1, coord)
    for x in bad:
        check(False, 'order 9: ' + x)
    # literal lengths (are the Lean lists the JSON lists verbatim, without stripping zeros?)
    verb = sum(1 for i in range(13) for j in range(i) if (A[i][j][0], A[i][j][1]) == coord['a%d,%d' % (i + 1, j + 1)])
    print('entries9: F (deg %d), P0 (%d coeffs), P1 (%d coeffs), 78 lower entries of A, 91 zero entries on/above the '
          'diagonal, 13 weights compared (JSON: 77 free, 14 fixed, %d unlisted = 0); mismatches: %d; definitions as '
          'expected: %s; lower entries whose Lean lists equal the stripped JSON lists verbatim: %d of 78'
          % (len(strip0(F)) - 1, len(P0), len(P1), nunl, len(bad), all(defs[k] == v for k, v in EXPECT9.items()), verb))
    return polys, A, b


def peval(p, x):
    r = mpf(0)
    for c in reversed(p):
        r = r * x + mpf(c.numerator) / c.denominator
    return r


def eval9(coord, th, y):
    A = [[mpf(0)] * 13 for _ in range(13)]
    for i in range(13):
        for j in range(i):
            u, v = coord['a%d,%d' % (i + 1, j + 1)]
            A[i][j] = peval(u, th) + peval(v, th) * y
    b = [peval(coord['b%d' % (i + 1)][0], th) + peval(coord['b%d' % (i + 1)][1], th) * y for i in range(13)]
    return A, b


def coord_from_spec(A, b):
    c = {}
    for i in range(13):
        for j in range(i):
            c['a%d,%d' % (i + 1, j + 1)] = A[i][j]
        c['b%d' % (i + 1)] = b[i]
    return c


def real_points9(F, P0, P1, dps):
    """Exact: Sturm count of the real roots of F, isolating intervals (sympy). Interval: sign of D on each."""
    import sympy
    x = sympy.symbols('x')
    PF = sympy.Poly([sympy.Integer(int(c)) for c in reversed(F)], x)
    n_real = PF.count_roots()
    ivs = PF.intervals(eps=sympy.Rational(1, 10 ** 60))
    check(n_real == 8 and len(ivs) == 8 and all(m == 1 for _, m in ivs), 'F: 8 simple real roots (exact)')
    check(PF.degree() == 8 and sympy.gcd(PF, PF.diff(x)).degree() == 0, 'F: degree 8, squarefree (exact)')
    n_in = PF.count_roots(sympy.Rational(473, 2500), sympy.Rational(1893, 10000))
    check(n_in == 1, 'F: exactly one root in [473/2500, 1893/10000] (exact)')
    D = padd(pmul(P1, P1), [4 * c for c in P0])
    pts = []
    mp.dps = dps
    for (lo, hi), _ in ivs:
        lo, hi = Fr(int(lo.p), int(lo.q)), Fr(int(hi.p), int(hi.q))
        # interval value of D on [lo, hi]
        mpmath.iv.dps = 200
        X = mpmath.iv.mpf([(mpmath.iv.mpf(lo.numerator) / lo.denominator).a,
                           (mpmath.iv.mpf(hi.numerator) / hi.denominator).b])
        Dv = mpmath.iv.mpf(0)
        for c in reversed(D):
            Dv = Dv * X + mpmath.iv.mpf(c.numerator) / c.denominator
        check(Dv.a > 0, 'D > 0 on the isolating interval [%s, %s] (interval arithmetic)' % (float(lo), float(hi)))
        dF = [k * F[k] for k in range(1, len(F))]
        th = (mpf(lo.numerator) / lo.denominator + mpf(hi.numerator) / hi.denominator) / 2
        for _ in range(12):                       # Newton from a point within 1e-60 of a simple root
            th = th - peval(F, th) / peval(dF, th)
        check(mpf(lo.numerator) / lo.denominator <= th <= mpf(hi.numerator) / hi.denominator,
              'Newton stays in the isolating interval')
        p1, dd = peval(P1, th), peval(D, th)
        for sgn in (+1, -1):
            pts.append((th, (p1 + sgn * mpmath.sqrt(dd)) / 2, sgn, (lo, hi), Dv))
    return pts


def padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def pmul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, c in enumerate(q):
            r[i + j] += a * c
    return r


def run_num9(polys=None, A=None, b=None, dps=400):
    if polys is None:
        polys, A, b, _ = parse_spec9(open(SPEC9).read())
    coord = coord_from_spec(A, b)
    F, P0, P1 = polys['moeniusF'], polys['moeniusP0'], polys['moeniusP1']
    pts = real_points9(F, P0, P1, dps)
    T, order = trees_by_order(10)
    worst = mpf(0)
    lines = []
    for th, y, sgn, iv, Dv in pts:
        mp.dps = dps
        Ar, br = eval9(coord, th, y)
        c = [mpmath.fsum(r) for r in Ar]
        e3, e12 = abs(c[2] - th), abs(c[11] - y)
        tw_ok = abs(y ** 2 - peval(P1, th) * y - peval(P0, th))
        mp.dps = 60
        Ar = [[+x for x in r] for r in Ar]
        br = [+x for x in br]
        res = residuals(Ar, br, T, order, 9)
        m = max(abs(v) for v in res.values())
        worst = max(worst, m)
        lines.append('  theta = %s, y = %s (%s root): |c3 - theta| = %s, |c12 - y| = %s, max residual through order 9 '
                     '= %s, max |a_ij| = %s'
                     % (mpmath.nstr(th, 12), mpmath.nstr(y, 12), 'larger' if sgn > 0 else 'smaller',
                        mpmath.nstr(e3, 2), mpmath.nstr(e12, 2), mpmath.nstr(m, 3),
                        mpmath.nstr(max(abs(x) for r in Ar for x in r), 4)))
        check(m < mpf(10) ** -50 and e3 < mpf(10) ** -50 and e12 < mpf(10) ** -50 and tw_ok < mpf(10) ** -50,
              'order 9 at the real point theta = %s, y = %s' % (mpmath.nstr(th, 8), mpmath.nstr(y, 8)))
    print('num9: %d real points; at each (dps %d for the entries, 60 for the trees): all 486 conditions through '
          'order 9, c3 = theta, c12 = y; worst residual %s' % (len(pts), dps, mpmath.nstr(worst, 3)))
    for l in lines:
        print(l)
    check(len(pts) == 16, '16 real points')
    # the Point9 point
    sel = [p for p in pts if Fr(473, 2500) <= p[3][0] and p[3][1] <= Fr(1893, 10000) and p[2] > 0]
    check(len(sel) == 1, 'one point with theta in [473/2500, 1893/10000] and the larger root')
    th, y = sel[0][0], sel[0][1]
    mp.dps = dps
    check(peval(P1, th) < 2 * y, 'larger root: P1(theta) < 2 y')
    Ar, br = eval9(coord, th, y)
    emb = json.load(open(EMB9))['embeddings']
    e4 = [e for e in emb if e['index'] == 4]
    check(len(e4) == 1, 'embedding 4 present')
    e4 = e4[0]
    vals = {}
    for i in range(13):
        for j in range(i):
            vals['a%d,%d' % (i + 1, j + 1)] = Ar[i][j]
        vals['b%d' % (i + 1)] = br[i]
    diffs = []
    for k, v in e4['coefficients'].items():
        ref = mpf(v)
        diffs.append((abs(vals[k] - ref) / max(1, abs(ref)), k))
    md = max(diffs)
    other = [k for k in vals if k not in e4['coefficients'] and vals[k] != 0]
    check(md[0] < mpf(10) ** -27, 'Point9 point = embedding 4 (30 digits shown)')
    prim = vals['a3,1'] + vals['a3,2'] + y      # c3 + c12, the file's primitive element
    lo, hi = (mpf(Fr(x).numerator) / Fr(x).denominator for x in e4['theta_interval'])
    check(lo <= prim <= hi, 'c12 + c3 in the theta interval of embedding 4')
    print('num9: Point9 point theta = %s, y = %s; matches embedding 4: %d coordinates, max relative difference %s '
          '(%s); c3 + c12 = %s in its theta interval; nonzero coordinates missing from the file: %s'
          % (mpmath.nstr(th, 15), mpmath.nstr(y, 15), len(diffs), mpmath.nstr(md[0], 3), md[1], mpmath.nstr(prim, 15),
             other))
    # which embeddings are which points
    mp.dps = 60
    Ar60 = [[+x for x in r] for r in Ar]
    br60 = [+x for x in br]
    res = residuals(Ar60, br60, T, order, 10)
    f10 = [t for t in T[10] if abs(res[t]) > mpf(10) ** -30]
    check(len(f10) > 0, 'order 10 fails at the Point9 point')
    print('num9: at the Point9 point %d of 719 order-10 conditions fail (|res| > 1e-30), e.g. tall tree residual %s'
          % (len(f10), mpmath.nstr(res[tall(10)], 5)))
    # embedding thetas
    print('num9: theta intervals of the 16 embeddings (c3 + c12) vs. the 16 real points:')
    prims = sorted(mpmath.nstr(p[0] + p[1], 10) for p in pts)
    embs = sorted(mpmath.nstr(mpf(e['theta']), 10) for e in emb)
    check(prims == embs, 'the 16 values c3 + c12 at the real points equal the 16 embedding thetas (10 digits)')
    print('  equal to 10 digits:', prims == embs)
    return coord, th, y, T, order


def run_neg9():
    polys, A, b, _ = parse_spec9(open(SPEC9).read())
    coord, th, y, T, order = run_num9(polys, A, b)
    mp.dps = 400
    Ar, br = eval9(coord, th, y)
    mp.dps = 60
    Ar = [[+x for x in r] for r in Ar]
    br = [+x for x in br]
    for kind, i, j in (('a', 1, 0), ('a', 12, 8), ('a', 8, 1), ('a', 6, 3), ('a', 11, 10), ('b', 0, None),
                       ('b', 12, None)):
        if kind == 'a':
            m, t, first = perturbed_max(Ar, br, T, order, 9, i=i, j=j)
            lab = 'a%d,%d' % (i + 1, j + 1)
        else:
            m, t, first = perturbed_max(Ar, br, T, order, 9, bi=i)
            lab = 'b%d' % (i + 1)
        check(m > mpf(10) ** -12, 'neg9: perturbation of %s detected' % lab)
        print('neg9: %s += 1e-6 at the Point9 point: max residual through order 9 = %s (tree %s), first failing order %d'
              % (lab, mpmath.nstr(m, 4), tree_str(t), first))
    # perturb one coefficient of a polynomial (exactly), then re-evaluate
    c2 = dict(coord)
    u, v = c2['a7,4']
    c2['a7,4'] = (u[:3] + [u[3] * (1 + Fr(1, 10 ** 12))] + u[4:], v)
    mp.dps = 400
    A2, b2 = eval9(c2, th, y)
    mp.dps = 60
    res = residuals([[+x for x in r] for r in A2], [+x for x in b2], T, order, 9)
    m = max(abs(v) for v in res.values())
    check(m > mpf(10) ** -20, 'neg9: coefficient perturbation detected')
    print('neg9: coefficient t^3 of u(a7,4) times (1 + 1e-12): max residual through order 9 = %s' % mpmath.nstr(m, 4))


# ---------------------------------------------------------------------------------------------- Witness data

def run_witness():
    F, P0, P1, coord, names, _ = read_json9()
    s = open(WTOWER).read()
    m8 = re.search(r'F8 := (-?\d+)', s)
    mF = re.search(r'FdL := \[([^\]]*)\]', s)
    mP0 = re.search(r'P0 := \[([^\]]*)\]', s)
    mP1 = re.search(r'P1 := \[([^\]]*)\]', s)
    F8 = int(m8.group(1))
    FdL = [int(x) for x in mF.group(1).split(',')]
    Fw = [Fr(x) for x in reversed(FdL)] + [Fr(F8)]           # Tower.Fq = FdL.reverse ++ [F8]
    P0w = [rat_tok(x) for x in mP0.group(1).split(',')]
    P1w = [rat_tok(x) for x in mP1.group(1).split(',')]
    lo = rat_tok(re.search(r'def lo : ℚ := \((\d+ / \d+) : ℚ\)', s).group(1))
    hi = rat_tok(re.search(r'def hi : ℚ := \((\d+ / \d+) : ℚ\)', s).group(1))
    sameF = strip0(Fw) == strip0(F)
    # proportional?
    ratio = F[8] / Fw[8] if Fw[8] else None
    propF = all(a == ratio * c for a, c in zip(F, Fw))
    check(propF, 'Witness F is a nonzero multiple of the JSON F')
    check(strip0(P0w) == strip0(P0) and strip0(P1w) == strip0(P1), 'Witness P0, P1 = JSON P0, P1')
    check(Fr(473, 2500) <= lo <= hi <= Fr(1893, 10000), 'Witness [lo, hi] inside [473/2500, 1893/10000]')
    print('witness: F equal to the JSON F: %s; proportional (factor %s): %s; P0, P1 equal: %s; [lo, hi] = [%s, %s] '
          '= [%.12f, %.12f] inside [0.1892, 0.1893]: %s'
          % (sameF, ratio, propF, strip0(P0w) == strip0(P0) and strip0(P1w) == strip0(P1), lo, hi, float(lo),
             float(hi), Fr(473, 2500) <= lo <= hi <= Fr(1893, 10000)))
    t = open(WTAB).read()
    ia, ib = t.index('def Arows'), t.index('def bv')
    arows = t[ia:ib]
    arows = arows[arows.index(':=') + 2:]
    bvs = t[ib:t.index('end RK.Witness')]
    bvs = bvs[bvs.index('ofV') + 3:]

    def ofi(tup):
        U, V, d = tup
        return (strip0([Fr(x, d) for x in U]), strip0([Fr(x, d) for x in V]))
    import ast
    rows = ast.literal_eval(arows.replace('ofI', '').strip())
    bl = ast.literal_eval(bvs.strip())
    check([len(r) for r in rows] == list(range(13)) and len(bl) == 13, 'Witness shapes')
    bad = [('a%d,%d' % (i + 1, j + 1)) for i in range(13) for j in range(i)
           if ofi(rows[i][j]) != coord['a%d,%d' % (i + 1, j + 1)]]
    bad += ['b%d' % (i + 1) for i in range(13) if ofi(bl[i]) != coord['b%d' % (i + 1)]]
    check(not bad, 'Witness Arows, bv = JSON coordinates (%s)' % bad[:5])
    print('witness: Arows (78 entries) and bv (13) equal to the JSON coordinates: %s' % (not bad))


# ---------------------------------------------------------------------------------------------- mutation control

def run_mutate():
    text = open(SPEC10).read()
    dc, db, dA = read_data10()
    old = 'stepEntry 14 0 (-1) 0 (-14) 0 1 0 4,  -- a(15,14)'
    assert text.count(old) == 1
    A, b, defs = parse_spec10(text.replace(old, 'stepEntry 14 0 (-1) 0 (-14) 0 1 0 5,  -- a(15,14)'))
    bad, _ = compare10(A, b, defs, dA, db)
    check(len(bad) == 1 and 'A(15,14)' in bad[0], 'mutate10 reported')
    print('mutate: Spec10 with a(15,14) denominator 4 -> 5: reported %s' % bad)
    A, b, defs = parse_spec10(text.replace('Real.sqrt ((7 - 2 * Real.sqrt 7) / 21)',
                                           'Real.sqrt ((7 + 2 * Real.sqrt 7) / 21)'))
    bad, _ = compare10(A, b, defs, dA, db)
    check(len(bad) == 1 and 'stepBeta' in bad[0], 'mutate10 beta reported')
    print('mutate: Spec10 with stepBeta := stepAlpha: reported %s' % [x[:40] for x in bad])
    t9 = open(SPEC9).read()
    F, P0, P1, coord, names, _ = read_json9()
    i = t9.index('def moenius9A')
    j = t9.index('moeniusPoly [', i + 30)
    k = t9.index(',', j)
    # change the first coefficient of the first polynomial entry in moenius9A (a3,1: 0 -> 1/10**30)
    t9m = t9[:j] + 'moeniusPoly [1/1000000000000000000000000000000' + t9[k:]
    polys, A, b, defs = parse_spec9(t9m)
    bad = compare9(polys, A, b, defs, F, P0, P1, coord)
    check(len(bad) == 1 and 'a3,1' in bad[0], 'mutate9 reported')
    print('mutate: Spec9 with a3,1 constant term 0 -> 1e-30: reported %s' % bad)
    t9m = t9.replace('θ ∈ Set.Icc (473/2500 : ℝ) (1893/10000) ∧ moeniusF θ = 0 ∧\n    y ^ 2 = moeniusP1 θ * y + '
                     'moeniusP0 θ ∧ moeniusP1 θ < 2 * y',
                     'θ ∈ Set.Icc (473/2500 : ℝ) (1893/10000) ∧ moeniusF θ = 0 ∧\n    y ^ 2 = moeniusP1 θ * y + '
                     'moeniusP0 θ ∧ moeniusP1 θ ≤ 2 * y')
    assert t9m != t9
    polys, A, b, defs = parse_spec9(t9m)
    bad = compare9(polys, A, b, defs, F, P0, P1, coord)
    check(len(bad) == 1 and 'Point9Statement' in bad[0], 'mutate9 Point9 reported')
    print('mutate: Spec9 with < replaced by <= in Point9Statement: reported %s' % [x[:40] for x in bad])


def run_spaninput(out):
    """Write the Lean tableau of Spec10.lean (as parsed here) as a spancheck input over the tower
    r3^2 = 3, r7^2 = 7, al^2 = 1/3 + (2/21) r7, with sqrt(21) = r3 r7 and beta = r3 r7 al (7 - 2 r7)/21."""
    A, b, _ = parse_spec10(open(SPEC10).read())
    basis = ['1', 'r3', 'r7', 'r3*r7', 'al', '(r3*r7*al*(7-2*r7)/21)', 'r7*al', 'r7*(r3*r7*al*(7-2*r7)/21)']

    def expr(v):
        return ' + '.join('(%s)*%s' % (Fr(x, v[8]), e) for x, e in zip(v[:8], basis) if x != 0) or '0'
    with open(out, 'x') as f:
        f.write('# Spec10.lean (stepanov10A, stepanov10b) as parsed by check_spec_entries2.py\n')
        f.write('var r3 r3^2 - 3\nvar r7 r7^2 - 7\nvar al al^2 - 1/3 - 2/21*r7\n')
        for i in range(15):
            for j in range(i):
                if A[i][j] is not None and any(A[i][j][:8]):
                    f.write('a %d %d %s\n' % (i + 1, j + 1, expr(A[i][j])))
        for i in range(15):
            if any(b[i][:8]):
                f.write('b %d %s\n' % (i + 1, expr(b[i])))
    print('spaninput: wrote', out)


def main():
    parts = sys.argv[1:] or ['entries10', 'num10', 'entries9', 'num9', 'witness', 'neg10', 'neg9', 'mutate']
    for p in parts:
        print('==', p)
        if p == 'entries10':
            run_entries10()
        elif p == 'num10':
            run_num10()
        elif p == 'entries9':
            run_entries9()
        elif p == 'num9':
            run_num9()
        elif p == 'witness':
            run_witness()
        elif p == 'neg10':
            run_neg10()
        elif p == 'neg9':
            run_neg9()
        elif p.startswith('spaninput='):
            run_spaninput(p.split('=', 1)[1])
        elif p == 'mutate':
            run_mutate()
        else:
            raise ValueError('unknown part ' + p)
    print('RESULT:', 'ALL OK' if not FAILS else '%d FAILURES' % len(FAILS))
    return 0 if not FAILS else 1


if __name__ == '__main__':
    try:
        sys.exit(main())
    except SystemExit:
        raise
    except Exception as e:
        import traceback
        traceback.print_exc()
        sys.exit(2)
