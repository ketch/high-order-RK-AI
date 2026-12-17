"""Evaluate an exact tower tableau (build_exact.py pickle, entries {(i, j, k, l): Fraction} for t^i w^j s^k r^l)
at the real points of the tower and write decimal tableaux ('a i j v' / 'b i v').  Lists every real point (t a real
root of h12, w = +-sqrt(delta), s = +-sqrt(disc), r = +-sqrt(disc_r), all real).
python3 to_decimal.py TOWERFILE DIGITS OUTPREFIX"""
import sys, pickle, re
import mpmath as mp
from fractions import Fraction as Fr
F, D, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]
mp.mp.dps = D+30
P = pickle.load(open(F+'.pkl', 'rb'))
var = {}
for line in open(F):
    if line.startswith('var '):
        name = line.split()[1]; var[name] = line[len('var ')+len(name)+1:].strip()
def poly_t(expr):
    """parse '(c)*t^i + ...' into a list of Fractions"""
    co = {}
    for cf, i in re.findall(r'\(([^)]*)\)\*t\^(\d+)', expr): co[int(i)] = Fr(cf)
    n = max(co)+1; return [co.get(i, Fr(0)) for i in range(n)]
h = poly_t(var['t'])
def evp(co, x): return sum(mp.mpf(c.numerator)/c.denominator*x**i for i, c in enumerate(co))
dl = poly_t(var['w'][len('w^2 - ('):-1]); ds = poly_t(var['s'][len('s^2 - ('):-1])
def parse_sparse(expr):
    """'c*t^i*w*s*r + ...' -> dict"""
    out = {}
    for term in expr.split(' + '):
        term = term.strip()
        m = re.match(r'^(\([^)]*\)|[-0-9/]+)(\*(.*))?$', term)
        cf = Fr(m.group(1).strip('()')); mon = m.group(3) or ''
        i = j = k = l = 0
        for f in mon.split('*') if mon else []:
            if f.startswith('t'): i = int(f[2:]) if '^' in f else 1
            elif f == 'w': j = 1
            elif f == 's': k = 1
            elif f == 'r': l = 1
        out[(i, j, k, l)] = out.get((i, j, k, l), Fr(0))+cf
    return out
dr = parse_sparse(var['r'][len('r^2 - ('):-1])
def ev(dct, t, w, s, r): return sum(mp.mpf(c.numerator)/c.denominator*t**i*w**j*s**k*r**l for (i, j, k, l), c in dct.items())
roots = [mp.re(x) for x in mp.polyroots([mp.mpf(c.numerator)/c.denominator for c in h][::-1], maxsteps=800, extraprec=4*D) if abs(mp.im(x)) < mp.mpf(10)**(-D//2)]
n = 0
for t in roots:
    d1 = evp(dl, t)
    if d1 <= 0: continue
    for sw in (1, -1):
        w = sw*mp.sqrt(d1); d2 = evp(ds, t)
        if d2 <= 0: continue
        for ss in (1, -1):
            s = ss*mp.sqrt(d2); d3 = ev(dr, t, w, s, 0)
            if d3 <= 0: continue
            for sr in (1, -1):
                r = sr*mp.sqrt(d3); n += 1
                A = [[ev(x, t, w, s, r) for x in row] for row in P['A']]; b = [ev(x, t, w, s, r) for x in P['b']]
                c = [sum(row) for row in A]
                fn = '%s_%d.txt' % (OUT, n)
                with open(fn, 'w') as f:
                    f.write('# real point %d of %s: t = %s, signs (w, s, r) = (%d, %d, %d); %d digits\n' % (n, F, mp.nstr(t, 20), sw, ss, sr, D))
                    for i in range(19):
                        for j in range(i): f.write('a %d %d %s\n' % (i+1, j+1, mp.nstr(A[i][j], D)))
                    for i in range(19): f.write('b %d %s\n' % (i+1, mp.nstr(b[i], D)))
                print(fn, 't = %s' % mp.nstr(t, 8), 'nodes', ' '.join(mp.nstr(x, 4) for x in c), 'max|a| %s max|b| %s' % (mp.nstr(max(abs(x) for row in A for x in row), 4), mp.nstr(max(abs(x) for x in b), 4)), flush=True)
