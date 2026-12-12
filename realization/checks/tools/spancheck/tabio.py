"""Reading and writing tableau files for spancheck.py. All numbers are parsed exactly (fractions.Fraction):
decimals such as 0.1 or 1.5e-3 become the rationals they denote (1/10, 3/2000), and p/q is read as a rational.

Numbers: ASCII only, in one of the forms [+-]digits, [+-]digits/digits, or a decimal [+-]digits.digits with an
optional exponent (e or E); '.5' and '1.' are allowed. Underscores, non-ASCII digits, 'inf', 'nan' and hexadecimal are
errors. Indices are ASCII digits.

Accepted layouts (see README.md, "Input formats"):

1. 'a i j value' / 'b i value' lines (1-based; entries not given are zero; any square A, explicit, DIRK or implicit).
2. rkjit layout: one number per line, the strict lower part of A row by row, then b (explicit methods only). The
   layout is recognized by the count alone (N = s(s+1)/2 numbers): a file holding only the strict lower part of A
   of an (s+1)-stage method (no b) has the same count and is read as an s-stage method whose b is the last row of A.
3. number-field layout (the layout of analysis/certify18/s18_p11_exact_lob18_k156A.txt (removed 2026-12-12; see realization/cleanup/METHODS.md), extended):
       field m0 m1 ... md        minimal polynomial m(x) = m0 + m1 x + ... + md x^d (rationals, md != 0: a zero
                                 last coefficient is an error)
       root lo hi                optional: a rational interval containing exactly one real root theta of m
       a i j c0 c1 ... ck        entry c0 + c1 theta + ... + ck theta^k (k may exceed d-1; reduced modulo m)
       b i c0 c1 ... ck
   With a 'field' line, entries may have any number >= 1 of coefficients; without one, exactly one value.
4. algebra (tower) layout: entries are polynomial expressions in named algebraic numbers:
       var k  k^3 - 4/5*k^2 - 87/125*k + 1314/125     defines k by a monic relation (= 0) over Q
       var y  y^2 - (t^2 + 1/3)*y - 5                 a monic relation in y over the earlier variables
       root lo hi                                     optional, only with exactly one var line
       a i j <expression>    b i <expression>         expressions: + - * ^ (or **), parentheses, rational or
                                                      decimal numbers, the variables; '/' only by a number
   One var line is the same as a field line (Q[x]/(m)); two or more give the tower algebra
   Q[y1, ..., yn] / (m1(y1), m2(y1, y2), ..., mn(y1, ..., yn)), each m_i monic in y_i.
Lines starting with '#' and blank lines are ignored; text after a '#' inside a line is ignored as well.
Any other line, a duplicate entry, an index < 1, or a second 'field'/'root' line is an error (fail fast).
"""
import re
import sys
from fractions import Fraction

# Python >= 3.11 limits int <-> str conversion to 4300 digits by default; exact tableaux and residuals can have more
# (check B of the tool, correction 3). Remove the limit for this program.
if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)


class TableauError(ValueError):
    pass


_NUMBER = re.compile(r'[+-]?(?:[0-9]+/[0-9]+|(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)', re.ASCII)
_INDEX = re.compile(r'[0-9]+', re.ASCII)


def parse_rational(tok, where=''):
    """exact rational from an ASCII token: integer, p/q, or decimal with optional exponent (nothing else)"""
    if not _NUMBER.fullmatch(tok):
        raise TableauError('cannot read %r as an exact rational %s (allowed: [+-]digits, [+-]digits/digits, or a '
                           'decimal such as -1.5e-3; ASCII digits only)' % (tok[:80], where))
    try:
        return Fraction(tok)
    except (ValueError, ZeroDivisionError) as e:
        raise TableauError('cannot read %r as an exact rational %s: %s' % (tok[:80], where, e))


def parse_index(tok, where=''):
    """a positive integer written with ASCII digits"""
    if not _INDEX.fullmatch(tok) or int(tok) < 1:
        raise TableauError('bad index %r %s (positive integer, ASCII digits)' % (tok[:40], where))
    return int(tok)


def _decimal_digits(tok):
    """number of digits after the decimal point of a decimal token (0 for integers and p/q)"""
    t = tok.lower().split('e')[0]
    return len(t.split('.')[1]) if '.' in t else 0


def _significant_digits(tok):
    """number of significant digits of a decimal token (one with '.' or an exponent); 0 for integers and p/q.
    Leading zeros do not count; trailing zeros do (as written)."""
    if '/' in tok or not any(ch in tok for ch in '.eE'):
        return 0
    mant = tok.lstrip('+-').lower().split('e')[0].replace('.', '')
    return len(mant.lstrip('0'))


class Tableau:
    """s, A (s x s list of entries), b (list of entries), m (minimal polynomial or None), root ((lo, hi) or None),
    tower (None, or a list of (name, relation) for two or more variables), header (comment lines), layout,
    max_decimals (longest decimal fraction read), max_sigdigits (most significant digits of a decimal number read;
    used for the floating-point warning).
    Entries: coefficient lists (constant first; [] = 0) unless tower is set; then sparse polynomials
    {exponent tuple: Fraction} in the tower variables ({} = 0)."""

    def __init__(self, s, A, b, m=None, root=None, header=(), layout='', max_decimals=0, tower=None, max_sigdigits=0):
        self.s, self.A, self.b, self.m, self.root, self.tower = s, A, b, m, root, tower
        self.header, self.layout, self.max_decimals = list(header), layout, max_decimals
        self.max_sigdigits = max_sigdigits

    def is_rational(self):
        return self.m is None

    def explicit(self):
        return all(not any(self.A[i][j]) for i in range(self.s) for j in range(i, self.s))

    def lower(self):
        return all(not any(self.A[i][j]) for i in range(self.s) for j in range(i + 1, self.s))


def read_tableau(path):
    with open(path) as f:
        lines = f.read().splitlines()
    header = [ln for ln in lines if ln.strip().startswith('#')]
    body = []
    for no, ln in enumerate(lines, 1):
        t = ln.split('#', 1)[0].strip()
        if t:
            body.append((no, t.split()))
    if not body:
        raise TableauError('%s: no data' % path)
    keyed = any(p[0] in ('a', 'b', 'field', 'root', 'var') for _, p in body)
    if not keyed:
        return _read_rkjit(path, body, header)
    return _read_keyed(path, body, header)


def _read_rkjit(path, body, header):
    vals, maxdec, maxsig = [], 0, 0
    for no, p in body:
        if len(p) != 1:
            raise TableauError('%s line %d: rkjit layout expects one number per line, got %r' % (path, no, ' '.join(p)))
        vals.append(parse_rational(p[0], 'at %s line %d' % (path, no)))
        maxdec = max(maxdec, _decimal_digits(p[0]))
        maxsig = max(maxsig, _significant_digits(p[0]))
    N = len(vals)
    s = 1
    while s * (s + 1) // 2 < N:
        s += 1
    if s * (s + 1) // 2 != N:
        raise TableauError('%s: %d numbers is not s(s+1)/2 for any s (rkjit layout: strict lower A, then b)' % (path, N))
    A = [[[] for _ in range(s)] for _ in range(s)]
    k = 0
    for i in range(s):
        for j in range(i):
            A[i][j] = [vals[k]] if vals[k] != 0 else []
            k += 1
    b = [[v] if v != 0 else [] for v in vals[k:]]
    return Tableau(s, A, b, None, None, header, 'rkjit (%d numbers = s(s+1)/2 with s = %d)' % (N, s), maxdec,
                   max_sigdigits=maxsig)


def _read_keyed(path, body, header):
    if any(p[0] == 'var' for _, p in body):
        return _read_algebra(path, body, header)
    m, root = None, None
    ent_a, ent_b = {}, {}
    maxdec, maxsig = 0, 0
    for no, p in body:
        where = 'at %s line %d' % (path, no)
        key = p[0]
        if key == 'field':
            if m is not None:
                raise TableauError('second field line %s' % where)
            if ent_a or ent_b:
                raise TableauError('field line must come before the entries %s' % where)
            m = [parse_rational(t, where) for t in p[1:]]
            if m and m[-1] == 0:
                raise TableauError('the last coefficient md of the field line must be nonzero %s' % where)
            if len(m) < 2:
                raise TableauError('field polynomial must have degree >= 1 %s' % where)
        elif key == 'root':
            if root is not None:
                raise TableauError('second root line %s' % where)
            if len(p) != 3:
                raise TableauError('root line needs two rationals lo hi %s' % where)
            lo, hi = parse_rational(p[1], where), parse_rational(p[2], where)
            if not lo < hi:
                raise TableauError('root interval needs lo < hi %s' % where)
            root = (lo, hi)
        elif key in ('a', 'b'):
            ni = 3 if key == 'a' else 2
            if len(p) < ni:
                raise TableauError('bad index %s: %r' % (where, ' '.join(p)[:80]))
            idx = tuple(parse_index(t, where) for t in p[1:ni])
            vals = p[ni:]
            if not vals:
                raise TableauError('missing value %s' % where)
            if m is None and len(vals) != 1:
                raise TableauError('%d values for one entry but no field line %s' % (len(vals), where))
            co = [parse_rational(t, where) for t in vals]
            maxdec = max([maxdec] + [_decimal_digits(t) for t in vals])
            maxsig = max([maxsig] + [_significant_digits(t) for t in vals])
            while co and co[-1] == 0:
                co.pop()
            d = ent_a if key == 'a' else ent_b
            if idx in d:
                raise TableauError('duplicate entry %s %s %s' % (key, ' '.join(map(str, idx)), where))
            d[idx] = co
        else:
            raise TableauError('unexpected line %s: %r' % (where, ' '.join(p)[:80]))
    if root is not None and m is None:
        raise TableauError('%s: root line without field line' % path)
    s = max([max(k) for k in ent_a] + [k[0] for k in ent_b] + [0])
    if s == 0:
        raise TableauError('%s: no entries' % path)
    A = [[[] for _ in range(s)] for _ in range(s)]
    for (i, j), v in ent_a.items():
        A[i - 1][j - 1] = v
    b = [ent_b.get((i + 1,), []) for i in range(s)]
    return Tableau(s, A, b, m, root, header, 'number field' if m is not None else 'a/b', maxdec, max_sigdigits=maxsig)


def fmt_q(x):
    x = Fraction(x)
    return str(x.numerator) if x.denominator == 1 else '%d/%d' % (x.numerator, x.denominator)


def write_nf(path, header, m, root, A, b):
    """write the number-field layout; A, b entries are coefficient lists (constant first), [] for zero"""
    with open(path, 'x') as f:  # never overwrite
        for h in header:
            f.write('# %s\n' % h)
        f.write('field %s\n' % ' '.join(fmt_q(c) for c in m))
        if root is not None:
            f.write('root %s %s\n' % (fmt_q(root[0]), fmt_q(root[1])))
        s = len(b)
        for i in range(s):
            for j in range(s):
                if A[i][j] and any(A[i][j]):
                    f.write('a %d %d %s\n' % (i + 1, j + 1, ' '.join(fmt_q(c) for c in A[i][j])))
        for i in range(s):
            if b[i] and any(b[i]):
                f.write('b %d %s\n' % (i + 1, ' '.join(fmt_q(c) for c in b[i])))


# ---------------------------------------------------------------------------------------------------- expressions

# re.ASCII: \d and \s match ASCII digits and white space only (no other Unicode digits)
_TOKEN = re.compile(r'\s*(?:(\d+\.?\d*(?:[eE][+-]?\d+)?|\.\d+(?:[eE][+-]?\d+)?)|([A-Za-z_][A-Za-z0-9_]*)|(\*\*|[-+*/^()]))',
                    re.ASCII)
_NAME = re.compile(r'[A-Za-z_][A-Za-z0-9_]*', re.ASCII)


def _tokenize(text, where):
    toks, pos = [], 0
    text = text.strip()
    while pos < len(text):
        mt = _TOKEN.match(text, pos)
        if not mt or mt.end() == pos:
            raise TableauError('cannot parse %r at position %d %s' % (text[:60], pos, where))
        num, name, op = mt.groups()
        if num is not None:
            toks.append(('num', num))
        elif name is not None:
            toks.append(('name', name))
        else:
            toks.append(('op', '^' if op == '**' else op))
        pos = mt.end()
        while pos < len(text) and text[pos].isspace():
            pos += 1
    return toks


def parse_poly(text, names, where=''):
    """exact sparse polynomial {exponent tuple: Fraction} in the given variable names"""
    toks = _tokenize(text, where)
    n = len(names)
    zero_e = (0,) * n
    k = [0]

    def peek():
        return toks[k[0]] if k[0] < len(toks) else ('end', '')

    def take():
        t = peek()
        k[0] += 1
        return t

    def add(a, b, sign=1):
        r = dict(a)
        for e, c in b.items():
            v = r.get(e, 0) + sign * c
            if v:
                r[e] = v
            else:
                r.pop(e, None)
        return r

    def mul(a, b):
        r = {}
        for e1, c1 in a.items():
            for e2, c2 in b.items():
                e = tuple(x + y for x, y in zip(e1, e2))
                v = r.get(e, 0) + c1 * c2
                if v:
                    r[e] = v
                else:
                    r.pop(e, None)
        return r

    def const_of(a):
        if not a:
            return Fraction(0)
        if set(a) == {zero_e}:
            return a[zero_e]
        return None

    def expr():
        r = {}
        sign = 1
        if peek() in (('op', '+'), ('op', '-')):
            sign = -1 if take()[1] == '-' else 1
        r = add(r, term(), sign)
        while peek() in (('op', '+'), ('op', '-')):
            sign = -1 if take()[1] == '-' else 1
            r = add(r, term(), sign)
        return r

    def term():
        r = factor()
        while peek() in (('op', '*'), ('op', '/')):
            op = take()[1]
            f = factor()
            if op == '*':
                r = mul(r, f)
            else:
                c = const_of(f)
                if c is None or c == 0:
                    raise TableauError('division only by a nonzero number %s' % where)
                r = {e: v / c for e, v in r.items()}
        return r

    def factor():
        if peek() == ('op', '-'):
            take()
            return {e: -c for e, c in factor().items()}
        if peek() == ('op', '+'):
            take()
            return factor()
        r = base()
        if peek() == ('op', '^'):
            take()
            t = take()
            if t[0] != 'num' or not _INDEX.fullmatch(t[1]):
                raise TableauError('exponent must be a nonnegative integer %s' % where)
            e = int(t[1])
            out = {zero_e: Fraction(1)}
            for _ in range(e):
                out = mul(out, r)
            r = out
        return r

    def base():
        t = take()
        if t[0] == 'num':
            v = parse_rational(t[1], where)
            return {zero_e: v} if v else {}
        if t[0] == 'name':
            if t[1] not in names:
                raise TableauError('unknown name %r %s' % (t[1], where))
            e = [0] * n
            e[names.index(t[1])] = 1
            return {tuple(e): Fraction(1)}
        if t == ('op', '('):
            r = expr()
            if take() != ('op', ')'):
                raise TableauError('missing ) %s' % where)
            return r
        raise TableauError('unexpected %r in %r %s' % (t[1], text[:60], where))

    r = expr()
    if k[0] != len(toks):
        raise TableauError('trailing input %r %s' % (' '.join(x[1] for x in toks[k[0]:]), where))
    return r


def _read_algebra(path, body, header):
    names, rels, root = [], [], None
    ent_a, ent_b = {}, {}
    maxdec, maxsig = 0, 0
    var_lines = [(no, p) for no, p in body if p[0] == 'var']
    allnames = [p[1] for _, p in var_lines if len(p) > 1]
    if len(set(allnames)) != len(allnames):
        raise TableauError('%s: a variable is defined twice' % path)
    for no, p in body:
        where = 'at %s line %d' % (path, no)
        key = p[0]
        if key == 'var':
            if ent_a or ent_b:
                raise TableauError('var lines must come before the entries %s' % where)
            if len(p) < 3:
                raise TableauError('var line needs a name and a relation %s' % where)
            nm = p[1]
            if not _NAME.fullmatch(nm):
                raise TableauError('bad variable name %r (letters, digits, _; not starting with a digit) %s' % (
                    nm[:40], where))
            names.append(nm)
            rel = parse_poly(' '.join(p[2:]), names, where)
            deg = max((e[-1] for e in rel), default=0)
            if deg < 1:
                raise TableauError('relation for %s has degree 0 in %s %s' % (nm, nm, where))
            lead = {e[:-1]: c for e, c in rel.items() if e[-1] == deg}
            if lead != {(0,) * (len(names) - 1): Fraction(1)}:
                raise TableauError('relation for %s must be monic in %s (leading coefficient 1) %s' % (nm, nm, where))
            rels.append((nm, rel))
        elif key == 'root':
            if root is not None or len(p) != 3:
                raise TableauError('bad or second root line %s' % where)
            root = (parse_rational(p[1], where), parse_rational(p[2], where))
            if not root[0] < root[1]:
                raise TableauError('root interval needs lo < hi %s' % where)
        elif key in ('a', 'b'):
            ni = 3 if key == 'a' else 2
            if len(p) <= ni:
                raise TableauError('bad entry line %s' % where)
            idx = tuple(parse_index(t, where) for t in p[1:ni])
            text = ' '.join(p[ni:])
            nums = [t[1] for t in _tokenize(text, where) if t[0] == 'num']
            maxdec = max([maxdec] + [_decimal_digits(t) for t in nums])
            maxsig = max([maxsig] + [_significant_digits(t) for t in nums])
            d = ent_a if key == 'a' else ent_b
            if idx in d:
                raise TableauError('duplicate entry %s %s %s' % (key, ' '.join(map(str, idx)), where))
            d[idx] = parse_poly(text, names, where)
        elif key == 'field':
            raise TableauError('field and var lines cannot be mixed %s' % where)
        else:
            raise TableauError('unexpected line %s: %r' % (where, ' '.join(p)[:80]))
    s = max([max(k) for k in ent_a] + [k[0] for k in ent_b] + [0])
    if s == 0:
        raise TableauError('%s: no entries' % path)
    nv = len(names)
    if nv == 1:  # same as a field line: coefficient lists
        def colist(pd):
            if not pd:
                return []
            co = [Fraction(0)] * (max(e[0] for e in pd) + 1)
            for e, c in pd.items():
                co[e[0]] = c
            return co
        A = [[[] for _ in range(s)] for _ in range(s)]
        for (i, j), v in ent_a.items():
            A[i - 1][j - 1] = colist(v)
        b = [colist(ent_b.get((i + 1,), {})) for i in range(s)]
        return Tableau(s, A, b, colist(rels[0][1]), root, header, 'algebra, one variable %s' % names[0], maxdec,
                       max_sigdigits=maxsig)
    if root is not None:
        raise TableauError('%s: a root line is only allowed with one variable' % path)
    A = [[{} for _ in range(s)] for _ in range(s)]
    for (i, j), v in ent_a.items():
        A[i - 1][j - 1] = v
    b = [ent_b.get((i + 1,), {}) for i in range(s)]
    return Tableau(s, A, b, None, None, header, 'algebra, tower %s' % ', '.join(names), maxdec, tower=rels,
                   max_sigdigits=maxsig)


def poly_str(pd, names):
    """text of a sparse polynomial, readable by parse_poly"""
    if not pd:
        return '0'
    terms = []
    for e in sorted(pd, key=lambda x: x[::-1], reverse=True):
        c = pd[e]
        mono = '*'.join(nm if k == 1 else '%s^%d' % (nm, k) for nm, k in zip(names, e) if k)
        cs = fmt_q(abs(c))
        body = (cs + ('*' + mono if mono else '')) if (cs != '1' or not mono) else mono
        terms.append(('- ' if c < 0 else '+ ') + body)
    t = ' '.join(terms)
    return t[2:] if t.startswith('+ ') else '-' + t[2:]
