"""b1_cert_flint.py GBFILE R N [P]

Exact test of e(b)^R * m^N in I' = <Gr>, where Gr (file GBFILE, written by b1_interred.sing) is the
reduced Groebner basis of I' in Q[Y,c,b] for degrevlex (Singular dp), e = b1_e.txt and
m = c Y (Y-c) lc_Y(D) (lcD.txt).  With P given, everything is done modulo the prime P instead
(for dry runs on a modular basis).

Arithmetic is exact (python-flint fmpq, or nmod modulo P).  Normal forms are computed by the
division algorithm with the monic elements of Gr: the normal form of a non-standard monomial u is
-tail(g) if u = LM(g), and otherwise NF(y * NF(u/y)) for a variable y with u/y non-standard
(such a y exists because the leading monomials of a reduced basis are the minimal generators of the
leading ideal).  Every substitution replaces a monomial by a polynomial congruent to it modulo
<Gr>, so a final value 0 proves e^R m^N in <Gr>; Gr is contained in I' because b1_interred.sing
forms its elements by division by other elements of the dehomogenized basis.
"""
import sys, re, time
import flint

gbfile, R, N = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
P = int(sys.argv[4]) if len(sys.argv) > 4 else None
if P is None:
    def K(num, den=1):
        return flint.fmpq(num, den)
else:
    def K(num, den=1):
        return flint.nmod(num, P) / flint.nmod(den, P)
ZERO = K(0)
T0 = time.time()

def log(*a):
    print('%8.1f' % (time.time() - T0), *a, flush=True)

VARS = 'Ycb'
term_re = re.compile(r'([+-]?)(\d+)?(?:/(\d+))?\*?((?:[Ycb](?:\^\d+)?\*?)*)$')
var_re = re.compile(r'([Ycb])(?:\^(\d+))?')

def parse_poly(s):
    s = s.strip()
    out = {}
    for t in re.findall(r'[+-]?[^+-]+', s):
        m = term_re.match(t)
        assert m and m.end() == len(t), t[:80]
        sign, num, den, mon = m.groups()
        num = int(num) if num else 1
        den = int(den) if den else 1
        if sign == '-':
            num = -num
        e = [0, 0, 0]
        for v, k in var_re.findall(mon):
            e[VARS.index(v)] += int(k) if k else 1
        e = tuple(e)
        assert e not in out
        out[e] = K(num, den)
    return out

def dp_key(e):
    # Singular dp: higher total degree first; ties: smaller exponent of the last variable is larger
    return (sum(e), tuple(-x for x in reversed(e)))

txt = open(gbfile).read().strip()
assert '(' not in txt
G = [parse_poly(p) for p in txt.split(',')]
log('read', len(G), 'elements')
LM = []
for g in G:
    lm = max(g, key=dp_key)
    assert g[lm] == K(1), 'not monic'
    LM.append(lm)

def divides(a, b):
    return all(x <= y for x, y in zip(a, b))

def standard(e):
    return not any(divides(l, e) for l in LM)

# normal set: standard monomials (the leading ideal is zero-dimensional)
maxd = [max(l[i] for l in LM if all(l[j] == 0 for j in range(3) if j != i)) for i in range(3)]
Nset = [(a, b, c) for a in range(maxd[0]) for b in range(maxd[1]) for c in range(maxd[2]) if standard((a, b, c))]
Nset.sort(key=dp_key, reverse=True)
idx = {t: i for i, t in enumerate(Nset)}
log('normal set size', len(Nset))
LMidx = {l: i for i, l in enumerate(LM)}
# reduced basis: tails are standard
for g, l in zip(G, LM):
    for e in g:
        assert e == l or e in idx, 'basis not reduced'

memo = {}

def nf_mono(u):
    """normal form of the monomial u as a dict index -> coefficient"""
    if u in idx:
        return {idx[u]: K(1)}
    if u in memo:
        return memo[u]
    if u in LMidx:
        g = G[LMidx[u]]
        r = {idx[e]: -c for e, c in g.items() if e != u}
    else:
        for y in range(3):
            if u[y] > 0:
                w = tuple(u[i] - (i == y) for i in range(3))
                if w not in idx:
                    break
        else:
            raise AssertionError('no variable found')
        r = mul_var(y, nf_mono(w))
    memo[u] = r
    return r

def mul_var(y, v):
    """NF(x_y * f) for f in normal form given as dict index -> coefficient"""
    out = {}
    for i, c in v.items():
        t = Nset[i]
        u = tuple(t[j] + (j == y) for j in range(3))
        if u in idx:
            k = idx[u]
            out[k] = out.get(k, ZERO) + c
        else:
            for k, d in nf_mono(u).items():
                out[k] = out.get(k, ZERO) + c * d
    return {k: c for k, c in out.items() if c != 0}

def add(a, b, s):
    """a + s*b"""
    out = dict(a)
    for k, c in b.items():
        out[k] = out.get(k, ZERO) + s * c
    return {k: c for k, c in out.items() if c != 0}

def scale(v, s):
    return {k: s * c for k, c in v.items()} if s != 0 else {}

# precompute the columns of the multiplication maps
t = time.time()
for y in range(3):
    for tt in Nset:
        u = tuple(tt[j] + (j == y) for j in range(3))
        if u not in idx:
            nf_mono(u)
log('border normal forms', len(memo), 'seconds', round(time.time() - t, 1))

e = [K(int(x)) for x in open('b1_e.txt').read().split()]
lcD = parse_poly(open('lcD.txt').read().replace(' ', ''))
B, Y, C = 2, 0, 1   # variable indices

def mul_e(f):
    acc = scale(f, e[-1])
    for k in range(len(e) - 2, -1, -1):
        acc = add(mul_var(B, acc), f, e[k])
    return acc

def mul_poly(p, f):
    """NF(p*f) for a polynomial p in (Y,c,b) given as dict exponent -> coefficient: Horner in b,
    with the c- and Y-powers of f precomputed"""
    out = {}
    db = max(ex[2] for ex in p)
    cache = {(0, 0): f}
    def pw(a, cc):
        if (a, cc) not in cache:
            if cc > 0:
                cache[(a, cc)] = mul_var(C, pw(a, cc - 1))
            else:
                cache[(a, cc)] = mul_var(Y, pw(a - 1, 0))
        return cache[(a, cc)]
    acc = {}
    for j in range(db, -1, -1):
        if j < db:
            acc = mul_var(B, acc)
        for ex, c in p.items():
            if ex[2] == j:
                acc = add(acc, pw(ex[0], ex[1]), c)
    return acc

mpoly = {}
# m = c*Y*(Y-c)*lcD = (c*Y^2 - c^2*Y) * lcD
for ex, c in lcD.items():
    for (dy, dc, s) in ((2, 1, 1), (1, 2, -1)):
        k = (ex[0] + dy, ex[1] + dc, ex[2])
        mpoly[k] = mpoly.get(k, ZERO) + s * c
mpoly = {k: c for k, c in mpoly.items() if c != 0}

f = {idx[(0, 0, 0)]: K(1)}
for i in range(R):
    t = time.time(); f = mul_e(f)
    log('times e', i + 1, 'seconds', round(time.time() - t, 1), 'nonzero coords', len(f))
for i in range(N):
    t = time.time(); f = mul_poly(mpoly, f)
    log('times m', i + 1, 'seconds', round(time.time() - t, 1), 'nonzero coords', len(f))
if P is None and f:
    bits = max(max(c.p.bit_length(), c.q.bit_length()) for c in f.values())
    log('max bits of a coordinate', bits)
log('RESULT: e^%d m^%d in <Gr>:' % (R, N), len(f) == 0, 'modulus', P if P else 'none (exact over Q)')
