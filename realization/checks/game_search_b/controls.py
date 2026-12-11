"""Negative controls for verify_b.py: perturbed systems must be rejected.
Also: the field polynomials of the cubic-field systems (irreducible over Q, three real roots),
zero entries of eta (relevant to ordinary tableaux after joining)."""
import json, copy, sys, os, tempfile
from fractions import Fraction
import flint
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_b import check_system, parse_field, parse_elem

def run(d, tag):
    fd, p = tempfile.mkstemp(suffix='.json'); os.close(fd)
    json.dump(d, open(p, 'w'))
    r = check_system(p, want_orders=False)
    os.remove(p)
    print(tag, 'Aeta', r['Aeta_eq_Ceta'], 'adm', r['admissible'], 'dimE', r['dimE'])
    return r

base = sys.argv[1] if len(sys.argv) > 1 else 'data'
# 1. mod P: perturb A[n-1][3] and re-solve the last node so that A eta = C eta still holds
d = json.load(open(f'{base}/s7_B20.json')); P = d['P']; n = d['stages']
d2 = copy.deepcopy(d); d2['A'][n-1][3] = (d2['A'][n-1][3] + 1) % P
Ae = sum(d2['A'][n-1][j] * d2['eta'][j] for j in range(n)) % P
d2['nodes'][n-1] = Ae * pow(d2['eta'][n-1], P-2, P) % P
run(d2, 'modP s7, A[16][3]+1, node re-solved:')
# 2. mod P: perturb an early stage's row (stage 6) the same way
d3 = copy.deepcopy(d); d3['A'][6][2] = (d3['A'][6][2] + 5) % P
Ae = sum(d3['A'][6][j] * d3['eta'][j] for j in range(n)) % P
d3['nodes'][6] = Ae * pow(d3['eta'][6], P-2, P) % P
run(d3, 'modP s7, A[6][2]+5, node re-solved:')
# 3. Q: perturb q6
d = json.load(open(f'{base}/q6.json')); n = d['stages']
d4 = copy.deepcopy(d); d4['A'][n-1][2] = str(Fraction(d4['A'][n-1][2]) + 1)
Ae = sum(Fraction(d4['A'][n-1][j]) * Fraction(d4['eta'][j]) for j in range(n))
d4['c'][n-1] = str(Ae / Fraction(d4['eta'][n-1]))
run(d4, 'Q q6, A[13][2]+1, node re-solved:')
# 4. same system checked one level higher (k+1): must not be admissible with n stages and d_{k+1} small
d = json.load(open(f'{base}/s7_B20.json')); d['k'] = 8
run(d, 's7 checked at k = 8:')

# field polynomials
for f in ['qnf7.json', 'qnf8.json']:
    d = json.load(open(f'{base}/{f}'))
    g = parse_field(d['field'])
    G = flint.fmpz_poly(g)
    fac = G.factor()
    disc = (lambda a, b, c, dd: b*b*c*c - 4*a*c**3 - 4*b**3*dd - 27*a*a*dd*dd + 18*a*b*c*dd)(g[3], g[2], g[1], g[0])
    roots = flint.arb_poly([flint.arb(x) for x in g]).complex_roots() if hasattr(flint, 'arb_poly') else None
    print(f, 'g =', g, 'factor:', fac, 'disc>0:', disc > 0, 'roots:', [str(r) for r in roots] if roots else None)

# zeros of eta
for f in sorted(os.listdir(base)):
    if not f.endswith('.json') or f.startswith('policy'):
        continue
    d = json.load(open(f'{base}/{f}'))
    if 'P' in d:
        z = [i for i, e in enumerate(d['eta']) if int(e) % d['P'] == 0]
    else:
        z = [i for i, e in enumerate(d['eta']) if all(v == 0 for v in parse_elem(e, 3))]
    print('eta zeros', f, 'n =', d['stages'], 'zero positions:', z)
