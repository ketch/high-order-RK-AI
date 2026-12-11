"""compare_modq.py Q FILE_Q FILE_MODQ VARS
Reduce every element of FILE_Q (Singular output over Q, comma-separated, no parentheses) modulo the
prime Q, make it monic for Singular's dp order on VARS, and compare with the reduced basis FILE_MODQ
computed by Singular modulo Q (fresh_modq.sing).  Prints the number of elements, how many leading
monomials agree and how many elements agree exactly.  Modulo-prime evidence only ([M])."""
import sys, re
q = int(sys.argv[1]); fq, fp = sys.argv[2], sys.argv[3]; VARS = sys.argv[4]
nv = len(VARS)
var_re = re.compile(r'([%s])(?:\^(\d+))?' % VARS)
term_re = re.compile(r'([+-]?)(\d+)?(?:/(\d+))?\*?((?:[%s](?:\^\d+)?\*?)*)$' % VARS)

def parse(s):
    out = {}
    for t in re.findall(r'[+-]?[^+-]+', s.strip()):
        m = term_re.match(t)
        assert m and m.end() == len(t), t[:80]
        sg, num, den, mon = m.groups()
        a = int(num) if num else 1
        b = int(den) if den else 1
        if sg == '-':
            a = -a
        e = [0] * nv
        for v, k in var_re.findall(mon):
            e[VARS.index(v)] += int(k) if k else 1
        e = tuple(e)
        assert e not in out
        assert b % q != 0, 'denominator divisible by q'
        out[e] = a * pow(b, -1, q) % q
    return {e: c for e, c in out.items() if c}

def key(e):  # dp: total degree, then reverse lexicographic
    return (sum(e), tuple(-x for x in reversed(e)))

def monic(p):
    lm = max(p, key=key)
    inv = pow(p[lm], -1, q)
    return lm, {e: c * inv % q for e, c in p.items()}

def elements(fn):
    s = open(fn).read()
    assert '(' not in s
    return [x for x in s.strip().split(',')]

Gp = {}
for x in elements(fp):
    lm, p = monic(parse(x))
    Gp[lm] = p
print('basis modulo', q, ':', len(Gp), 'elements', flush=True)
n = nlm = neq = 0
for x in elements(fq):
    p = parse(x)
    if not p:
        print('element', n + 1, 'vanishes modulo q'); n += 1; continue
    lm, p = monic(p)
    n += 1
    if lm in Gp:
        nlm += 1
        if Gp[lm] == p:
            neq += 1
print('file over Q:', n, 'elements; leading monomial found among the mod-q basis:', nlm,
      '; equal modulo q:', neq, '; all equal and same count:', n == nlm == neq == len(Gp))
