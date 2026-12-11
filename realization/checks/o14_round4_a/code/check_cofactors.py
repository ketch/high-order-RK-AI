"""Own exact checker of a unit-ideal certificate sum_i c_i g_i = 1 over Q.
g_i: the eleven generators printed by ChatGPT's `a2_solver_input.py both 0 outer` (argv[1]);
c_i: cofactors written by Singular's lift (argv[2], one polynomial per line, terminated by ';').
Parsing is done here (no Singular, no sympy); products and sums with python-flint fmpq_mpoly.
"""
import sys, re, time
from fractions import Fraction
import flint

def parse(s, names):
    """Parse an expanded polynomial without parentheses into {exponent tuple: Fraction}."""
    s = s.replace(' ', '').replace('\n', '').rstrip(';').rstrip(',')
    assert '(' not in s and ')' not in s, 'parenthesis in input'
    idx = {v: i for i, v in enumerate(names)}
    out = {}
    for sign, body in re.findall(r'([+-]?)([^+-]+)', s):
        coef = Fraction(1); exps = [0]*len(names)
        for fac in body.split('*'):
            if re.fullmatch(r'\d+(/\d+)?', fac):
                coef *= Fraction(fac)
            else:
                m = re.fullmatch(r'([A-Za-z_][A-Za-z_0-9]*)(\^(\d+))?', fac)
                assert m and m.group(1) in idx, ('bad factor', fac)
                exps[idx[m.group(1)]] += int(m.group(3) or 1)
        if sign == '-': coef = -coef
        k = tuple(exps); out[k] = out.get(k, 0) + coef
    return {k: v for k, v in out.items() if v}

t0 = time.time()
lines = open(sys.argv[1]).read().split('\n')
names = lines[0].strip().split(',')
gens = [s for s in lines[2:] if s.strip()]
assert len(gens) == 11 and names == ['q2', 'q3', 'q4', 'g2', 'g3', 'g4', 'w', 'G', 'H', 'u']
cof = [c for c in open(sys.argv[2]).read().split(';') if c.strip()]
assert len(cof) == 11, len(cof)
ctx = flint.fmpq_mpoly_ctx.get(tuple(names), 'degrevlex')
def mk(d): return ctx.from_dict({k: flint.fmpq(v.numerator, v.denominator) for k, v in d.items()})
G = [mk(parse(g, names)) for g in gens]
C = [mk(parse(c, names)) for c in cof]
print('parsed; cofactor term counts', [len(c) for c in C], 'max total degree', max(c.total_degree() for c in C), '%.1fs' % (time.time()-t0), flush=True)
S = ctx.from_dict({})
for c, g in zip(C, G):
    S += c*g
print('sum c_i g_i =', S if len(S) < 5 else '%d terms' % len(S), '%.1fs' % (time.time()-t0))
print('CERTIFICATE VALID: sum c_i g_i == 1' if S == ctx.from_dict({(0,)*10: 1}) else 'CERTIFICATE INVALID')
