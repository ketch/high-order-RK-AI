"""Negative controls for the exact data checks of verify.py: each mutation must be rejected.

Usage: python3 negative_data.py predictor.json correction.json
"""
import copy
import json
import sys

from flint import fmpq as Q

from verify import Stages, check_data, assemble

pj = json.load(open(sys.argv[1]))['stages']
cj = json.load(open(sys.argv[2]))['stages']


def expect_fail(name, recs, linear, also_assemble=False):
    try:
        S = Stages(recs)
        check_data(S, linear)
        if also_assemble:
            assemble(S, check_moments=False)
    except AssertionError as e:
        print(f'{name}: rejected as expected ({str(e)[:60]})')
        return
    raise SystemExit(f'{name}: NOT rejected -- control failed')


# 1. change one weight of a g-combination (predictor stage 50)
r = copy.deepcopy(pj); j, w = r[50]['g'][0]; r[50]['g'][0] = [j, str(Q(w) + 1)]
expect_fail('g weight of predictor stage 50 changed', r, False)
# 2. change one weight of an m-combination (predictor stage 80)
r = copy.deepcopy(pj); i = next(i for i in range(80, 124) if r[i]['m'])
j, w = r[i]['m'][0]; r[i]['m'][0] = [j, str(Q(w) * 2)]
expect_fail(f'm weight of predictor stage {i} doubled', r, False)
# 3. claim a larger valuation bound than Lemma A gives (predictor stage 100)
r = copy.deepcopy(pj); i = next(i for i in range(100, 124) if r[i]['m'] and r[i]['v'] < r[i]['k'] + 1)
r[i]['v'] += 1
expect_fail(f'valuation of predictor stage {i} raised by one', r, False)
# 4. change one moment of a correction stage
r = copy.deepcopy(cj); r[60]['f'][3] = str(Q(r[60]['f'][3]) + Q(1, 7))
expect_fail('moment 3 of correction stage 60 changed', r, True)
# 5. move the node of a predictor stage onto the node of a stage in the support of its m-row
r = copy.deepcopy(pj); i = next(i for i in range(40, 124) if r[i]['m'] and r[i]['m'][0][0] > 0)
r[i]['x'] = r[r[i]['m'][0][0]]['x']
expect_fail(f'node of predictor stage {i} moved onto a node in its m-support', r, False)
print('all negative controls rejected')
