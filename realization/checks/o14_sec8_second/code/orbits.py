"""Build the finite-shape orbits (prop:finiteshapes) from own factor lists.

1. P_m(beta, lambda) (m = 1, 2) from the determinant of the five middle rows (own code, common.py).
2. Candidate factors a(beta):
   own:   logs/factors_m1_f2_all.json (F2 rows, m = 1), logs/factors_other.json (shape tests,
          common root, two-root eliminations; m = 1, 2), lem:v2f4 (beta - 6, -7, -8, cubic; v2f4.py);
   extra (to cover the 43 orbits of the README list, data quoted from cgpt/order14-24/checks.log):
          beta in {-5,-4,-3,-1,0,1,2} for m = 1, 2; for m = 2 also 2b^2 - 17b + 41,
          17b^3 - 400b^2 + 3097b - 7862 and the degree-14 factor (recomputed here as the gcd of the
          norms Res_lambda(gamma_j, P_2) of the reduced cofactors, see below).
   Factors forcing fbar_5 = 0 are dropped (m = 1: beta = 9..12; m = 2: beta = 10..12).
3. For each (m, a): Res_beta(a, P_m) in Z[lambda], factored; factors lambda, lambda - 1 dropped;
   each remaining irreducible H is one orbit if its multiplicity is one or a is linear.
Output: logs/orbits.json and a table on stdout.
"""
import json, sys, time
import sympy as sp
import flint
from common import fphys, moment_matrix, ROWS5, ROWS6

T0 = time.time()
def log(*a):
    print(*a, flush=True)

bs, ls = sp.symbols('b l')
ctx = flint.fmpz_mpoly_ctx.get(('b', 'l'), 'lex')
B, L = ctx.gens()

def sp2fl(e):
    P = sp.Poly(sp.expand(e), bs, ls)
    return ctx.from_dict({tuple(m): int(c) for m, c in P.terms()})

# 1. P_m
P = {}
for m in (1, 2):
    f = fphys(m, bs, ls)
    D = moment_matrix(f, ROWS5).det()
    num, den = sp.fraction(sp.together(sp.expand(D)))
    c, fac = sp2fl(num).factor()
    big = [g for g, e in fac if g.total_degree() > 1]
    assert len(big) == 1
    P[m] = big[0]
    others = [(str(g), e) for g, e in fac if g.total_degree() == 1]
    lcl = P[m].to_dict()
    log('P_%d: degrees (beta, lambda) %s, total degree %d; other factors of the determinant: %s'
        % (m, P[m].degrees(), P[m].total_degree(), others))
    # leading coefficient in lambda
    dl = P[m].degrees()[1]
    lc = [c for mon, c in lcl.items() if mon[1] == dl]
    log('   leading coefficient in lambda:', lc, '(integer)' if len(lc) == 1 else '')
    open('../logs/P%d.txt' % m, 'w').write(str(P[m]))

# degree-14 factor: gcd over j of Res_lambda(gamma_j, P_2), gamma = reduced cofactors of rows (1,1),(0,2),(1,2),(0,3)
f2 = fphys(2, bs, ls)
M = moment_matrix(f2, ROWS6)
idx = [ROWS6.index(rw) for rw in [(1, 1), (0, 2), (1, 2), (0, 3)]]
S = M.extract(idx, list(range(5)))
cof = [sp.expand((-1) ** k * S.extract(list(range(4)), [c for c in range(5) if c != k]).det()) for k in range(5)]
gam = [sp2fl(sp.fraction(sp.together(cc))[0]) for cc in cof]
content = gam[0]
for g_ in gam[1:]:
    content = content.gcd(g_)
gam = [g_ / content for g_ in gam]   # exact division
log('content of cofactors:', content.factor())
norms = [g_.resultant(P[2], 'l') for g_ in gam]
gn = norms[0]
for n_ in norms[1:]:
    gn = gn.gcd(n_)
log('gcd_j Res_lambda(gamma_j, P_2) factors:', [(str(g) if g.total_degree() < 4 else 'deg %d' % g.total_degree(), e) for g, e in gn.factor()[1]])
deg14 = [g for g, e in gn.factor()[1] if g.total_degree() == 14]

# 2. candidates
def load(fn):
    return json.load(open(fn))
own = {1: {}, 2: {}}
def add(m, s, src):
    g = sp2fl(sp.sympify(s.replace('^', '**')).subs(sp.Symbol('b'), bs))
    c, fac = g.factor()
    for h, e in fac:
        if h.degrees()[1] != 0 or h.total_degree() == 0:
            continue
        if m == 1 and any(h == B - k for k in (9, 10, 11, 12)):
            continue
        if m == 2 and any(h == B - k for k in (10, 11, 12)):
            continue
        key = str(h)
        own[m].setdefault(key, (h, set()))[1].add(src)

for k, lst in load('../logs/factors_m1_f2_all.json').items():
    if k.startswith('F2 II-alpha (minor'):
        continue          # only the gcd of the two II-alpha eliminants is a necessary condition
    for s, e in lst:
        add(1, s, 'F2:' + k)
for k, lst in load('../logs/factors_other.json').items():
    m = int(k[1])
    for s, e in lst:
        add(m, s, k)
for s in ['b - 6', 'b - 7', 'b - 8', '17*b^3 - 199*b^2 + 96*b + 3312']:
    add(2, s, 'v2f4')
ownkeys = {mm: set(own[mm].keys()) for mm in (1, 2)}
for mm in (1, 2):
    for k in (-5, -4, -3, -1, 0, 1, 2):
        add(mm, 'b - (%d)' % k, 'extra(README list)')
add(2, '2*b^2 - 17*b + 41', 'extra(README list)')
add(2, '17*b^3 - 400*b^2 + 3097*b - 7862', 'extra(README list)')
for g in deg14:
    add(2, str(g), 'extra(degree-14 cofactor norm)')
# ChatGPT's degree-14 factor (README Section 8, 'valuation two cofactor chart'), data from checks.log
DEG14 = ('12800000*b^14 - 470400000*b^13 + 5929280000*b^12 - 9871232000*b^11 - 598803966100*b^10 + 7459557019273*b^9 '
         '- 21555690648028*b^8 - 283233692796122*b^7 + 2878685654848232*b^6 - 8444002371242247*b^5 - 17723930989883200*b^4 '
         '+ 155905141154952000*b^3 - 96229229784660000*b^2 - 718190468503200000*b + 390004729329600000')
add(2, DEG14, 'extra(README list, degree 14)')

# 3. orbits
orbits = []
for mm in (1, 2):
    log('=== m = %d: %d candidate factors (%d own) ===' % (mm, len(own[mm]), len(ownkeys[mm])))
    for key, (a, srcs) in sorted(own[mm].items(), key=lambda kv: (kv[1][0].total_degree(), kv[0])):
        R = a.resultant(P[mm], 'b')
        c, fac = R.factor()
        Hs = []
        for H, e in fac:
            if H == L or H == L - 1 or H == -L or H == 1 - L:
                continue
            ok = (e == 1) or (a.total_degree() == 1)
            Hs.append((H, e, ok))
            orbits.append({'m': mm, 'a': key, 'H': str(H), 'degH': int(H.total_degree()), 'mult': int(e), 'ok': ok,
                           'sources': sorted(srcs), 'own': key in ownkeys[mm]})
        log('  a = %s (deg %d; %s): Res degree %d; orbits: %s' % (
            key if a.total_degree() <= 3 else 'deg %d' % a.total_degree(), a.total_degree(),
            ','.join(sorted(srcs))[:80], R.degrees()[1],
            [(H.total_degree(), e, 'ok' if ok else 'MULT>1') for H, e, ok in Hs]))
        log('     dropped factors:', [(str(H), e) for H, e in fac if H.total_degree() == 1 and H.degrees()[1] == 1 and (H == L or H == L - 1 or H == -L or H == 1 - L)])
json.dump(orbits, open('../logs/orbits.json', 'w'), indent=1)
for mm in (1, 2):
    oo = [o for o in orbits if o['m'] == mm]
    log('m = %d: %d orbits, total degree %d, max degree %d, all ok: %s' % (
        mm, len(oo), sum(o['degH'] for o in oo), max(o['degH'] for o in oo), all(o['ok'] for o in oo)))
log('time %.1f s' % (time.time() - T0))
