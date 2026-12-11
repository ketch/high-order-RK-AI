"""chain_checks.py: text-level checks of the author's derivation chain (exact, integer arithmetic).
1. The generator text (ideal I0 = ...) in b1_gbmodp_worker.sing and b1_gb_verify3.sing is identical.
2. The three explicit generators there equal W, Ds, Es of b1_polys.txt up to a nonzero constant factor.
3. R1_Q.txt has integer coefficients (no '/')."""
import re
from fractions import Fraction
def gen_text(fn):
    s = open(fn).read()
    i = s.index('ideal I0 =') if 'ideal I0 =' in s else s.index('ideal I0=')
    j = s.index(';', i)
    return s[i:j]
a, b = gen_text('b1_gbmodp_worker.sing'), gen_text('b1_gb_verify3.sing')
print('1. generator text identical in worker and verify3:', a == b, len(a))
VARS = 'Ycb'
var_re = re.compile(r'([Ycb])(?:\^(\d+))?')
def parse(s):
    s = s.replace(' ', '').replace('\n', '')
    out = {}
    for t in re.findall(r'[+-]?[^+-]+', s):
        sg = -1 if t[0] == '-' else 1
        t = t.lstrip('+-')
        c = Fraction(1); e = [0, 0, 0]
        for f in t.split('*'):
            if f[0].isdigit():
                c *= Fraction(f)
            else:
                v, k = var_re.fullmatch(f).groups(); e[VARS.index(v)] += int(k) if k else 1
        out[tuple(e)] = out.get(tuple(e), 0) + sg * c
    return {k: v for k, v in out.items() if v}
body = a.split('=', 1)[1]
gens = [g for g in body.split(',')]
names = [g.strip() for g in gens]
P = {l.split()[0]: ''.join(l.split()[1:]) for l in open('b1_polys.txt') if l.strip()}
expl = [g for g in gens if g.strip() != 'R1']
print('   generators in I0:', len(gens), '; last is R1:', gens[-1].strip() == 'R1')
for g, name in zip(expl, ('W', 'Ds', 'Es')):
    p, r = parse(g), parse(P[name])
    k = next(iter(r)); lam = p.get(k, 0) / r[k]
    ok = lam != 0 and set(p) == set(r) and all(p[m] == lam * r[m] for m in r)
    print('2.', name, 'equals the I0 generator times', lam, ':', ok)
s = open('R1_Q.txt').read()
print('3. R1_Q.txt: no "/":', '/' not in s, '; no "(":', '(' not in s, '; terms', len(re.findall(r'[+-]?[^+-]+', s.strip())))
