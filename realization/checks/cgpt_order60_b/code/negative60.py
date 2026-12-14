"""Negative controls for the data checks of verify60.py: each mutation must be rejected.
Usage: python3 negative60.py data60.json"""
import copy
import json
import sys

from flint import fmpq as Q

from verify60 import St, check_exact, realize, check_ring
from verify_gen import ModP

D = json.load(open(sys.argv[1]))
R = ModP(2147483647)
K = {'lower': (13, 7, False, 1), 'upper': (28, 15, False, 49), 'correction': (29, 0, True, 1)}


def run(part, recs):
    S = St(recs)
    S.linear_ok = K[part][2]
    k, vmin, lin, begin = K[part]
    check_exact(S, lin, begin)
    block = dict(D['lower_block'] if part == 'lower' else D['upper_block']) if part != 'correction' else None
    cinfo = {'sources': D['chain_sources'], 'rep': [{D['bottom']: R.one}], 'chain': D['chain']} if part == 'correction' else None
    F, G, M = realize(R, S, k, vmin, block, cinfo)
    check_ring(R, S, F, G, M, lin, begin)


def expect_fail(name, part, recs):
    try:
        run(part, recs)
    except (AssertionError, ZeroDivisionError) as e:
        print(f'{name}: rejected as expected ({type(e).__name__} {str(e)[:50]})')
        return
    raise SystemExit(f'{name}: NOT rejected -- control failed')


for part in K:
    run(part, D[part])
print('unmutated data pass in all three systems')
lo, up, co = D['lower'], D['upper'], D['correction']
i = 60
r = copy.deepcopy(up); j, w = r[i]['g'][0]; r[i]['g'][0] = [j, str(Q(w) + Q(1, 3))]
expect_fail(f'g weight of upper layer stage {i}', 'upper', r)
i = 41
r = copy.deepcopy(lo); r[i]['spec']['T'][1][3] = str(Q(r[i]['spec']['T'][1][3]) + 1)
expect_fail(f'a trial functional of lower preparation {i} changed', 'lower', r)
i = 155
r = copy.deepcopy(up); r[i]['v'] += 1
expect_fail(f'valuation bound of upper preparation {i} raised', 'upper', r)
i = 160
r = copy.deepcopy(up); r[i]['f'][3] = str(Q(r[i]['f'][3]) + Q(1, 7))
expect_fail(f'moment of upper evaluation {i} changed', 'upper', r)
i = 50
r = copy.deepcopy(up); r[i]['m'] = r[i]['m'] + [[5, '1']]
expect_fail(f'slot 5 (valuation 0) added to the m-combination of upper stage {i}', 'upper', r)
i = D['chain'][2]
r = copy.deepcopy(co); r[i]['f'][4] = str(Q(r[i]['f'][4]) * 2)
expect_fail(f'moment of correction chain stage {i}', 'correction', r)
print('all negative controls rejected')
