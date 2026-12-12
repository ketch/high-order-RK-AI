"""Section 4, second route: reduced Groebner bases modulo a prime (msolve, F4) instead of Macaulay row reduction.

Argument: the generators are (bi)homogeneous with integer coefficients after clearing denominators. If, modulo p,
no standard monomial (w.r.t. the reduced grevlex basis, whose elements are (bi)homogeneous) exists in the target
(bi)degree, then every monomial of that degree lies in the ideal mod p, so the integer Macaulay matrix of that
degree has full column rank mod p, hence over Q (README Section 4 logic). Thus no projective zero over any field
of characteristic 0.  Positive control: the relaxed systems (coefficient row t^7 of (2) dropped) must keep
standard monomials in the target degree.
Usage: python3 s4_msolve.py STATE [relaxed]   (STATE in Ia, Ib, IIa, IIb); P = 1000003
"""
import itertools, os, subprocess, sys, tempfile
import sympy as sp
import s4_mixed as S

P = 1000003
state = sys.argv[1]
relax = len(sys.argv) > 2
gens_vars = list(S.f) + ([S.u, S.v] if state == 'IIb' else [])
rows = 6 if relax else 7
M = S.M[:rows, :]
polys = []
for rr in itertools.combinations(range(rows), 5):
    polys.append(sp.Poly(sp.expand(M.extract(list(rr), list(range(5))).det()), *gens_vars, domain='QQ'))
for g in S.states()[state]:
    g = sp.Poly(g.as_expr() if isinstance(g, sp.Poly) else g, *gens_vars, domain='QQ')
    polys.append(g)

def to_ms(p):
    p = p.clear_denoms()[1].set_domain(sp.ZZ)
    terms = []
    for mon, cf in p.terms():
        cf = int(cf) % P
        if cf == 0:
            continue
        mono = '*'.join(f'{v}^{e}' for v, e in zip(gens_vars, mon) if e)
        terms.append(f'{cf}' + (f'*{mono}' if mono else ''))
    s = '+'.join(terms)
    assert '(' not in s
    return s

strs = [to_ms(p) for p in polys if not p.is_zero]
with tempfile.TemporaryDirectory() as d:
    fi, fo = os.path.join(d, 'in.ms'), os.path.join(d, 'out.ms')
    open(fi, 'w').write(','.join(str(v) for v in gens_vars) + f'\n{P}\n' + ',\n'.join(strs) + '\n')
    subprocess.run([os.environ.get('MSOLVE', 'msolve'), '-f', fi, '-o', fo, '-g', '2', '-t', '1'], check=True, capture_output=True)
    out = open(fo).read()
body = out[out.index('['):].strip().rstrip(':').strip()[1:-1]
basis = [b for b in body.replace('\n', '').split(',') if b]
LMs = []
for b in basis:
    pb = sp.Poly(sp.sympify(b.replace('^', '**')), *gens_vars, modulus=P)
    LMs.append(pb.monoms(order='grevlex')[0])
print(f'{state}{" relaxed" if relax else ""}: {len(strs)} generators, reduced GB mod {P} has {len(LMs)} elements')

def count_standard(degs):
    nf = len(S.f)
    cnt = 0
    fmons = [m for m in itertools.combinations_with_replacement(range(nf), degs[0])]
    for fm in fmons:
        ef = [0] * nf
        for i in fm:
            ef[i] += 1
        if len(degs) == 1:
            mons = [tuple(ef)]
        else:
            mons = [tuple(ef + [a, degs[1] - a]) for a in range(degs[1] + 1)]
        for mono in mons:
            if not any(all(x >= y for x, y in zip(mono, lm)) for lm in LMs):
                cnt += 1
    return cnt

target = {'Ia': (5,), 'Ib': (9,), 'IIa': (9,), 'IIb': (12, 10)}[state]
print(f'   standard monomials in (bi)degree {target}: {count_standard(target)}')
high = (20,) if len(target) == 1 else (20, 14)
print(f'   standard monomials in (bi)degree {high} (positive => projective zeros persist; control): {count_standard(high)}')
