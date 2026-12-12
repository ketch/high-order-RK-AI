"""Convert an exact tableau stored as sparse JSON (keys 'a i j' / 'b i', values: rational coefficient lists in
ascending powers of a primitive element theta), as in ChatGPT's exports cgpt/order21/s58-p21-exact.json.gz and
cgpt/order21_56, cgpt/order22 (read only; never edit cgpt/), to the number-field layout of spancheck.py.

usage: python3 cgpt_json.py JSON[.gz] "m0,m1,...,md" THETA_APPROX DECIMAL_FILE OUTFILE
  m0..md        the field polynomial, constant first (rationals)
  THETA_APPROX  a decimal approximation (>= 40 digits) of the real root theta meant by the export
  DECIMAL_FILE  the decimal tableau that accompanies the export ('a i j v' / 'b i v'), for the numerical
                identification of the real method (entries at theta compared with it)
The root line written is a rational interval of half-width 1e-30 around THETA_APPROX; spancheck.py checks with Sturm's
theorem that it contains exactly one root of m.
Fails fast (no output file) if a JSON value is not a string or an integer (a JSON float would be a binary rational,
not the number meant), if a string is not an exact rational in tabio's syntax, if the field polynomial's last
coefficient is 0, or if the largest relative difference between the entries at theta and the decimal tableau
exceeds MAX_DIFF = 1e-30 (a wrong export, a wrong theta, or a wrong decimal file).
"""
import gzip
import json
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from tabio import read_tableau, write_nf, parse_rational, parse_index  # noqa: E402  (tabio lifts the int-str limit)
from rings import sturm_count, squarefree_part  # noqa: E402

MAX_DIFF = F(1, 10 ** 30)  # largest accepted relative difference |entry(theta) - decimal| / max(1, |entry|)


def exact_value(c, where):
    """a JSON coefficient: a string in tabio's exact syntax, or a JSON integer; floats and booleans are rejected"""
    if isinstance(c, bool) or not isinstance(c, (str, int)):
        raise SystemExit('error: %s: JSON value %r is not a string or an integer (floats are not exact)' % (
            where, c if not isinstance(c, str) else c[:40]))
    return F(c) if isinstance(c, int) else parse_rational(c, where)


def main(src, mstr, theta, decfile, out):
    raw = gzip.open(src).read() if src.endswith('.gz') else open(src, 'rb').read()
    d = json.loads(raw)
    if not isinstance(d, dict):
        raise SystemExit('error: the JSON file is not an object of entries')
    m = [parse_rational(x, 'in the field polynomial') for x in mstr.split(',')]
    if len(m) < 2 or m[-1] == 0:
        raise SystemExit('error: the field polynomial must have degree >= 1 and a nonzero last coefficient')
    ents_a, ents_b = {}, {}
    for key, co in d.items():
        kind, *idx = key.split()
        if not isinstance(co, list):
            raise SystemExit('error: entry %r is not a list of coefficients' % key)
        co = [exact_value(c, 'entry %r' % key) for c in co]
        while co and co[-1] == 0:
            co.pop()
        if kind == 'a' and len(idx) == 2:
            ents_a[tuple(parse_index(t, 'in key %r' % key) for t in idx)] = co
        elif kind == 'b' and len(idx) == 1:
            ents_b[parse_index(idx[0], 'in key %r' % key)] = co
        else:
            raise SystemExit('error: unexpected key %r' % key)
    s = max([max(k) for k in ents_a] + list(ents_b))
    A = [[ents_a.get((i + 1, j + 1), []) for j in range(s)] for i in range(s)]
    b = [ents_b.get(i + 1, []) for i in range(s)]
    th = F(theta)
    eps = F(1, 10 ** 30)
    root = (th - eps, th + eps)
    nr = sturm_count(squarefree_part(m), *root)
    if nr != 1:
        raise SystemExit('error: the interval THETA_APPROX +- 1e-30 contains %d roots of m, not 1' % nr)
    import mpmath as mp
    mp.mp.dps = 300
    # refine theta to 300 digits by Newton's method on m, starting at THETA_APPROX
    x = mp.mpf(theta)
    mm = [mp.mpf(c.numerator) / c.denominator for c in m]
    dm = [k * mm[k] for k in range(1, len(mm))]
    pv = lambda co, z: sum(c * z ** k for k, c in enumerate(co))  # noqa: E731
    for _ in range(30):
        x = x - pv(mm, x) / pv(dm, x)
    if not abs(x - mp.mpf(theta)) < mp.mpf(10) ** -30:
        raise SystemExit('error: Newton iteration from THETA_APPROX moved by more than 1e-30')
    T = read_tableau(decfile)
    if T.s != s:
        raise SystemExit('error: the decimal tableau has %d stages, the JSON export %d' % (T.s, s))
    worst = mp.mpf(0)
    for i in range(s):
        for j in range(s):
            ex = pv([mp.mpf(c.numerator) / c.denominator for c in A[i][j]], x) if A[i][j] else mp.mpf(0)
            dc = T.A[i][j][0] if T.A[i][j] else F(0)
            worst = max(worst, abs(ex - mp.mpf(dc.numerator) / dc.denominator) / max(1, abs(ex)))
        ex = pv([mp.mpf(c.numerator) / c.denominator for c in b[i]], x) if b[i] else mp.mpf(0)
        dc = T.b[i][0] if T.b[i] else F(0)
        worst = max(worst, abs(ex - mp.mpf(dc.numerator) / dc.denominator) / max(1, abs(ex)))
    print('s = %d, theta = %s, max relative |entry(theta) - decimal| = %s' % (s, mp.nstr(x, 30), mp.nstr(worst, 3)))
    if not worst <= mp.mpf(MAX_DIFF.numerator) / MAX_DIFF.denominator:
        raise SystemExit('error: the entries at theta differ from the decimal tableau by %s > 1e-30 (relative); '
                         'nothing written' % mp.nstr(worst, 3))
    hdr = ['exact tableau converted by realization/checks/tools/spancheck/convert/cgpt_json.py from %s' %
           os.path.relpath(src, os.path.abspath(os.path.join(HERE, *(['..'] * 5)))),
           'x = theta, root of the field polynomial below in the interval of the root line (theta = %s)' %
           mp.nstr(x, 40),
           'at theta, entries agree with %s to %s (relative to max(1, |entry|)) [N]' % (
               os.path.relpath(decfile, os.path.abspath(os.path.join(HERE, *(['..'] * 5)))), mp.nstr(worst, 2))]
    write_nf(out, hdr, m, root, A, b)
    print('written', out)


if __name__ == '__main__':
    if len(sys.argv) != 6:
        raise SystemExit(__doc__)
    try:
        main(*sys.argv[1:6])
    except ValueError as e:  # includes tabio.TableauError
        raise SystemExit('error: %s' % e)
