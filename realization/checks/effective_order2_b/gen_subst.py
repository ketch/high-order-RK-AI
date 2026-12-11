"""Substitution test of the author's generator eff2/gen_gform.py (the msolve input of NOTES2 3.1).

The generator (an unmodified copy in authorgen/, md5 compared with the workstation copy) is run over QQ
instead of GF(P) (its only use of GF is the coefficient domain of the ring), and its polynomials are
evaluated at known methods with g = beta^-1, where beta is computed by MY solver (effo.py).
Also: the job's input file s7p7d1.ms is parsed and compared, polynomial by polynomial, with the QQ
version of build(7, 7, d1, stab) reduced modulo P.
usage: python3 gen_subst.py JOBDIR METHODDIR
"""
import sys, os, glob
from fractions import Fraction as Fr
import mpmath as mp
sys.dont_write_bytecode = True
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, 'authorgen', 'eff2'))
import gen_gform
from sympy.polys.domains import QQ
from effo import Solver, rk_character, character_inverse, read_method, order, is_caterpillar, canon

JOBDIR, MDIR = sys.argv[1], sys.argv[2]
P = 2147483629
mp.mp.dps = 100

def build_QQ(s, p, **kw):
    saved = gen_gform.GF
    gen_gform.GF = lambda PP: QQ
    try:
        names, eqs, _ = gen_gform.build(s, p, **kw)
    finally:
        gen_gform.GF = saved
    return names, eqs

def terms_frac(q):
    return [(m, Fr(int(c.numerator), int(c.denominator))) for m, c in q.terms()]

# ------------------------------------------------ 1. the job input vs QQ build reduced mod P
def parse_ms(path):
    with open(path) as f:
        txt = f.read()
    lines = txt.split('\n')
    names = lines[0].strip().split(',')
    char = int(lines[1].strip())
    body = '\n'.join(lines[2:]).replace('\n', '')
    polys = []
    for ps in body.split(','):
        ps = ps.strip()
        if not ps:
            continue
        assert '(' not in ps and '-' not in ps
        d = {}
        for term in ps.split('+'):
            coef = 1
            mon = [0] * len(names)
            for fac in term.split('*'):
                if fac[0].isdigit():
                    coef = coef * int(fac)
                else:
                    if '^' in fac:
                        v, e = fac.split('^'); e = int(e)
                    else:
                        v, e = fac, 1
                    mon[names.index(v)] += e
            mon = tuple(mon)
            d[mon] = (d.get(mon, 0) + coef) % char
        polys.append(frozenset((m, c) for m, c in d.items() if c))
    return names, char, polys

def red(x):
    return x.numerator * pow(x.denominator, -1, P) % P

names_ms, char, polys_ms = parse_ms(os.path.join(JOBDIR, 's7p7d1.ms'))
names_q, eqs_q = build_QQ(7, 7, d1=True, stab=True, P=P)
assert names_ms == names_q, 'variable lists differ'
polys_q = [frozenset((m, red(c)) for m, c in terms_frac(q) if red(c)) for q in eqs_q]
ng = sum(1 for n in names_ms if n.startswith('g'))
print('s7p7d1.ms: %d variables (%d g-unknowns), characteristic %d, %d polynomials; QQ build: %d polynomials; '
      'equal as lists of polynomials mod P: %s; as sets: %s'
      % (len(names_ms), ng, char, len(polys_ms), len(polys_q), polys_ms == polys_q, set(polys_ms) == set(polys_q)))
maxcoef_q = max(max(abs(c.numerator), c.denominator) for q in eqs_q for _, c in terms_frac(q))
print('   largest numerator/denominator in the QQ system: %d (< 2^31: %s)' % (maxcoef_q, maxcoef_q < 2**31))

# ------------------------------------------------ 2. substitution at known methods
SOLV = {}
def solver(p, cat):
    if (p, cat) not in SOLV:
        SOLV[(p, cat)] = Solver(p, cat=cat)
    return SOLV[(p, cat)]

def subst(path, s_build, p, d1, lin, pert=None):
    A, b, _ = read_method(path, mp.mp.dps)
    s = len(b)
    assert s == s_build
    if pert:
        A[s - 1][s - 2] += mp.mpf(pert)
    sv = solver(p, lin)
    alpha, _ = rk_character(A, b, sv.trees)
    beta, res = sv.solve(alpha, p)
    effres = max(res[n][0] for n in res)
    bt = {t: (beta[t] if order(t) <= p - 1 else mp.mpf(0)) for t in sv.trees}
    g = character_inverse(bt, [t for t in sv.trees if order(t) <= p - 1])
    names, eqs = build_QQ(s, p, d1=d1, stab=True, lin=lin, P=P)
    c = [mp.fsum(r) for r in A]
    val = {}
    for i in range(2, s + 1):
        val['c%d' % i] = c[i - 1]
    for i in range(3, s + 1):
        for j in range(2, i):
            val['a%d_%d' % (i, j)] = A[i - 1][j - 1]
    for i in range(1, s + 1):
        val['b%d' % i] = b[i - 1]
    keep = (lambda t: is_caterpillar(t)) if lin else (lambda t: True)
    trees = [t for n in range(1, p + 1) for t in gen_gform.trees_of_order(n) if keep(t)]
    gtrees = [t for t in trees if 2 <= order(t) <= p - 1]
    if d1:
        gtrees = [t for t in gtrees if len(t) != 1]
    for k, t in enumerate(gtrees):
        assert canon(t) == t
        val['g%d' % k] = g[t]
    if d1:
        assert 'c%d' % s not in names
        cs1 = abs(c[-1] - 1)
    else:
        cs1 = None
    vals = [val[n] for n in names]
    worst = mp.mpf(0); worst_rel = mp.mpf(0)
    for q in eqs:
        tot = mp.mpf(0); mag = mp.mpf(0)
        for m, cf in terms_frac(q):
            v = mp.mpf(cf.numerator) / cf.denominator
            for x, e in zip(vals, m):
                if e:
                    v *= x ** e
            tot += v; mag += abs(v)
        worst = max(worst, abs(tot)); worst_rel = max(worst_rel, abs(tot) / mag)
    print('%-32s build(s=%d,p=%d,d1=%s,lin=%s,stab) pert=%s: %d vars (%d g), %d eqs | my eff. residual %s | '
          'max |eq| %s, max relative %s%s' % (os.path.basename(path), s, p, d1, lin, pert, len(names), len(gtrees),
                                               len(eqs), mp.nstr(effres, 3), mp.nstr(worst, 3), mp.nstr(worst_rel, 3),
                                               '' if cs1 is None else ' | |c_s - 1| %s' % mp.nstr(cs1, 3)), flush=True)

for f in sorted(glob.glob(os.path.join(MDIR, 's6_p6_eff_p6test_*.txt'))):
    subst(f, 6, 6, d1=False, lin=False)
    subst(f, 6, 6, d1=True, lin=False)
f0 = sorted(glob.glob(os.path.join(MDIR, 's6_p6_eff_p6test_*.txt')))[0]
subst(f0, 6, 6, d1=True, lin=False, pert='1e-3')
for f in sorted(glob.glob(os.path.join(MDIR, 's8_p7_eff_p7s8A_*.txt'))):
    subst(f, 8, 7, d1=True, lin=False)
    subst(f, 8, 7, d1=False, lin=False)
subst(sorted(glob.glob(os.path.join(MDIR, 's8_p7_eff_p7s8A_*.txt')))[0], 8, 7, d1=True, lin=False, pert='1e-3')
for f in sorted(glob.glob(os.path.join(MDIR, 's7_p7_eff_cat_p7s7C_*.txt')))[:3]:
    subst(f, 7, 7, d1=True, lin=True)
