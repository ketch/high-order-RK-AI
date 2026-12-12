"""Section 4, II-beta, second route: emptiness in P^4 x P^1 modulo a prime, chart by chart (msolve Groebner bases).

A projective zero over a number field reduces (at any prime above p) to a zero of the reduced integer generators in
P^4 x P^1 over the algebraic closure of F_p, so emptiness of all 10 affine charts (f_i = 1, and v = 1 or (u,v) = (1,0))
modulo p proves that there is no zero over any field of characteristic 0.  Generators: 21 minors + four II-beta
generators, from s4_mixed.py (own construction).  Usage: python3 s4_iib_charts.py I J  (charts I..J-1 of 0..9)
"""
import itertools, os, subprocess, sys, tempfile
import sympy as sp
import s4_mixed as S

P = int(os.environ.get('PRIME', 1000003))
gv = list(S.f) + [S.u, S.v]
RELAX = os.environ.get("RELAX") == "1"
M = S.M[:6, :] if RELAX else S.M
polys = [sp.Poly(sp.expand(M.extract(list(rr), list(range(5))).det()), *gv, domain='QQ') for rr in itertools.combinations(range(M.rows), 5)]
polys += [sp.Poly(g.as_expr(), *gv, domain='QQ') for g in S.states()['IIb']]
polys = [p.clear_denoms()[1].set_domain(sp.ZZ) for p in polys]
charts = [(i, uv) for uv in ('v=1', 'u=1,v=0') for i in range(5)]
lo, hi = int(sys.argv[1]), int(sys.argv[2])
for ci in range(lo, hi):
    i, uv = charts[ci]
    sub = {S.f[i]: 1}
    if uv == 'v=1':
        sub[S.v] = 1
    else:
        sub[S.u] = 1; sub[S.v] = 0
    free = [x for x in gv if x not in sub]
    eqs = []
    for p in polys:
        e = sp.Poly(p.as_expr().subs(sub), *free)
        terms = []
        for mon, cf in e.terms():
            cf = int(cf) % P
            if cf:
                mono = '*'.join(f'{v}^{k}' for v, k in zip(free, mon) if k)
                terms.append(f'{cf}' + (f'*{mono}' if mono else ''))
        if terms:
            eqs.append('+'.join(terms))
    with tempfile.TemporaryDirectory() as d:
        fi, fo = os.path.join(d, 'in.ms'), os.path.join(d, 'out.ms')
        open(fi, 'w').write(','.join(map(str, free)) + f'\n{P}\n' + ',\n'.join(eqs) + '\n')
        subprocess.run([os.environ.get('MSOLVE', 'msolve'), '-f', fi, '-o', fo, '-g', '2', '-t', '1'], check=True, capture_output=True)
        out = open(fo).read()
    body = out[out.index('['):].replace(' ', '').replace('\n', '')
    tag = 'relaxed ' if RELAX else ''
    print(f'{tag}chart f{i+1}=1, {uv}: {len(eqs)} equations; Groebner basis mod {P} is [1]: {body.startswith("[1]")}', flush=True)
