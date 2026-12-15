"""Check B, order 100: stage counts and structural claims of the README, from the summary written by
build100.py select (summary_mod_1000003.json), plus an independent exact computation of psi.

Usage: python3 claims100.py SUMMARY.json
"""
import json
import sys
from collections import Counter
from math import factorial

from flint import fmpq as Q

from build100 import psi_moments, multq

S = json.load(open(sys.argv[1]))
fw, ad = S['forward'], S['adjoint']
pool = [Q(y) for y in S['pool']]
ok = True


def check(label, cond):
    global ok
    ok &= bool(cond)
    print(('OK   ' if cond else 'FAIL ') + label)


# ---- predictor
kinds = Counter(k.split(':')[0] for k in fw['kinds'])
print('forward kinds:', dict(Counter(fw['kinds'])))
check('forward: 380 stages = 1 origin + 123 seed + 7 evaluations (degree 24) + 12 preparations (degree 25) + '
      f"{kinds['pipe']} pipeline + {kinds['fill']} fill + 10 preparations (degree 48) + 10 evaluations (degree 49)",
      len(fw['kinds']) == 380 and kinds['seed'] == 123 and kinds['eval24'] == 7 and kinds['prep25'] == 12
      and kinds['prep48'] == 10 and kinds['eval49'] == 10 and kinds['origin'] == 1)
check('forward: the seed (order-50 predictor, 124 rows) has dense order 24 marks 0 and 119..123 with v >= 25',
      fw['pinfo']['marks_seed'] == [0, 119, 120, 121, 122, 123])
ev24 = [i for i, k in enumerate(fw['kinds']) if k == 'eval24']
check('forward: evaluations at (i+1)/1031, i < 7, degree 24, v = 25',
      [Q(fw['x'][i]) for i in ev24] == [Q(i + 1, 1031) for i in range(7)] and all(fw['k'][i] == 24 and fw['v'][i] == 25 for i in ev24))
check('forward: prefix (before the ten degree-48 preparations) 360 stages', fw['pinfo']['prefix'] == 360)
ev = fw['pinfo']['evals']
check('forward: last ten stages are evaluations at j/1033 (j = 1..10), degree 49, v = 50, no m-combination',
      ev == list(range(370, 380)) and [Q(fw['x'][i]) for i in ev] == [Q(j, 1033) for j in range(1, 11)]
      and all(fw['k'][i] == 49 and fw['v'][i] == 50 and fw['m'][i] == [] for i in ev))
check('forward: stage 0 is the origin with v = 66', fw['v'][0] == 66 and Q(fw['x'][0]) == 0)
check('forward: every z is a nonzero residue', all(fw['z_nonzero'][1:]))
check('forward: no coincident node in any m-support', fw['coincident'] == [])
deg48 = [i for i in range(380) if fw['k'][i] >= 48]
check('forward: every row of degree >= 48 has v >= 25 (so 2v >= k+1 for k <= 49)', all(fw['v'][i] >= 25 for i in deg48))
check('forward: all predictor rows satisfy 2v >= k+1', all(2 * v >= k + 1 for k, v in zip(fw['k'][1:], fw['v'][1:])))

# ---- correction
kinds = Counter(k.split(':')[0] for k in ad['kinds'])
print('adjoint kinds:', dict(Counter(ad['kinds'])))
check(f"adjoint: 360 stages = 1 origin + 27 warm + {kinds['pipe']} pipeline + {kinds['fill']} fill + 10 preparations + 1 base + 10 chain",
      len(ad['kinds']) == 360 and kinds['warm'] == 27 and kinds['cprep'] == 10 and kinds['cbase'] == 1 and kinds['chain'] == 10)
ci = ad['cinfo']
check('adjoint: prefix 339 stages', ci['prefix'] == 339)
chain, bottom = ci['chain'], ci['bottom']
check('adjoint: ten descending preparations 339..348, base 349, chain 350..359',
      ci['pre'][::-1] == list(range(339, 349)) and bottom == 349 and chain == list(range(350, 360)))
check('adjoint: chain nodes j/1039, degree 50 = e+1, m = (previous row, 1); base degree 49 = e',
      [Q(ad['x'][i]) for i in chain] == [Q(j, 1039) for j in range(1, 11)]
      and all(ad['k'][i] == 50 and ad['m'][i] == [i - 1] for i in chain) and ad['k'][bottom] == 49)
check('adjoint: every z is a nonzero residue (generalized form)', all(ad['z_nonzero'][1:]))
check('adjoint: no coincident node in any m-support', ad['coincident'] == [])
zeros = ad['zeros']
check('terminal row: structural zeros exactly at one-based stages 2 and 349, nodes 3/55 and 328/1009',
      [z + 1 for z in zeros] == [2, 349] and [Q(ad['x'][z]) for z in zeros] == [Q(3, 55), Q(328, 1009)])
check('terminal row: every other entry is a nonzero residue', all(ad['rho_nonzero'][j] for j in range(360) if j not in zeros))
X = [1 - Q(x) for x in ad['x']]
inpool = [s for s, x in enumerate(X) if x in pool]
check('H3: 1 - c_s is a mark exactly at the stages where the terminal row vanishes', inpool == zeros == S['pi_zero'])
check('no correction stage at node 1 (1 - c_s = 0 would be the mark 0)', all(x != 0 for x in X))

# ---- marks and nodes
check('40 distinct marks: 0, j/1033 (j<=10), 52/55, 681/1009, j/1049 (j<=27)',
      len(set(pool)) == 40 and pool == [Q(0)] + [Q(j, 1033) for j in range(1, 11)] + [Q(52, 55), Q(681, 1009)]
      + [Q(j, 1049) for j in range(1, 28)])
check('existing marks: stages 0 and 370..379', S['idx'] == [0] + list(range(370, 380)))
check('g = 40, n = 49, I = n + 1 - g = 10', 49 + 1 - len(pool) == 10)
nodes = [Q(x) for x in S['nodes']]
check('final nodes: 380 + 29 + 360 = 769', len(nodes) == 769)
print('     distinct nodes in the final tableau:', len(set(nodes)))

# ---- psi computed a second way: psi(t^i) = sum_j pi_j B(j+1, i+1), pi(s) = prod (s - y)
coef = [Q(1)]
for y in pool:
    new = [Q(0)] * (len(coef) + 1)
    for j, c in enumerate(coef):
        new[j + 1] += c
        new[j] -= y * c
    coef = new
beta = lambda a, b: Q(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))
psi2 = [sum((c * beta(j + 1, i + 1) for j, c in enumerate(coef)), Q(0)) for i in range(60)]
check('psi_10 moments (t^0..t^59) agree with an independent Beta-function computation', psi_moments(pool, 59) == psi2)
print('ALL OK' if ok else 'SOME CHECK FAILED')
