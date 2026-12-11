"""Independent exact check of a Nullstellensatz certificate 1 = sum_i m_i f_i over Q.

Inputs: the system as written by gen7.py in Singular format (sing/NAME.sing: line 2 names the variables, then the
polynomials f_i separated by ',\\n', ending with ';'), and the cofactors m_i written by cert.jl (cert/NAME.cert: line 1
names the variables, then one cofactor per line, in AbstractAlgebra's output syntax with '//' for fractions).
Parsing and arithmetic are done here with dictionaries {exponent tuple: Fraction}; no computer algebra library is used.

Usage: python3 verify_cert.py sing/NAME.sing cert/NAME.cert
"""
import re
import sys
from fractions import Fraction

TERM = re.compile(r'\s*([+-])?\s*([^+-]+)')


def parse_poly(s, idx):
    """Parse a sum of terms 'coef*x^k*y' (coef an integer or p//q or p/q, optional) into {exps: Fraction}."""
    s = s.strip().replace('//', '/')
    if s in ('0', ''):
        return {}
    # split into signed terms at top-level + and - (no parentheses occur; exponents are nonnegative integers)
    assert '(' not in s and ')' not in s, s[:80]
    out = {}
    pos = 0
    toks = re.findall(r'[+-]?[^+-]+', s.replace(' ', ''))
    for t in toks:
        sign = -1 if t.startswith('-') else 1
        t = t.lstrip('+-')
        coef = Fraction(sign)
        e = [0] * len(idx)
        for f in t.split('*'):
            if re.fullmatch(r'\d+(/\d+)?', f):
                coef *= Fraction(f)
            else:
                if '^' in f:
                    v, k = f.split('^')
                    k = int(k)
                else:
                    v, k = f, 1
                e[idx[v]] += k
        e = tuple(e)
        out[e] = out.get(e, 0) + coef
        if out[e] == 0:
            del out[e]
    return out


def mul(p, q):
    r = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            e = tuple(a + b for a, b in zip(e1, e2))
            r[e] = r.get(e, 0) + c1 * c2
    return {e: c for e, c in r.items() if c != 0}


def add_to(acc, p):
    for e, c in p.items():
        v = acc.get(e, 0) + c
        if v == 0:
            acc.pop(e, None)
        else:
            acc[e] = v


def main(fsing, fcert):
    L = open(fsing).read().split('\n')
    vars_s = re.search(r'\((.*)\), dp', L[1]).group(1).split(',')
    body = '\n'.join(L[3:]).strip().rstrip(';')
    fs_txt = body.split(',\n')
    C = open(fcert).read().split('\n')
    vars_c = C[0].split(',')
    assert sorted(vars_s) == sorted(vars_c), 'variable sets differ'
    idx = {v: i for i, v in enumerate(vars_s)}
    ms_txt = [x for x in C[1:] if x.strip() != '']
    # one cofactor line per polynomial (zero cofactors are printed as '0')
    assert len(ms_txt) == len(fs_txt), (len(ms_txt), len(fs_txt))
    acc = {}
    nterms = 0
    for ft, mt in zip(fs_txt, ms_txt):
        f = parse_poly(ft, idx)
        m = parse_poly(mt, idx)
        nterms += len(m)
        add_to(acc, mul(m, f))
    one = {tuple([0] * len(idx)): Fraction(1)}
    ok = acc == one
    print(f'{fsing.split("/")[-1]}: {len(fs_txt)} polynomials, {nterms} cofactor terms: '
          f'sum m_i f_i == 1 exactly: {ok}' + ('' if ok else f' ({len(acc)} terms remain)'))
    return ok


if __name__ == '__main__':
    sys.exit(0 if main(sys.argv[1], sys.argv[2]) else 1)
