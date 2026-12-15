"""Check B, order 100: negative controls.  Each case mutates one ingredient of the rebuilt data and expects the
checks of build100.py to reject it (an assertion, a failed inversion, a missing choice), or, for a mutation that
leaves a consistent but different construction (the functional psi), the order conditions to fail.

Usage: python3 negative100.py RUNDIR SEED.json DATADIR
"""
import copy
import json
import sys
import traceback

from flint import fmpq as Q

import build100 as B
from rings import ModP

run, seedf, datadir = sys.argv[1:4]
SEED = json.load(open(seedf))['stages']
CH = json.load(open(run + '/choices.json'))
POOL = ([Q(0)] + [Q(j, 1033) for j in range(1, 11)] + [Q(52, 55), Q(681, 1009)] + [Q(j, 1049) for j in range(1, 28)])


def build(R, ch, seed=SEED, pool=POOL, stop_after=None):
    t, zeros, _ = B.correction(R, ch, pool, datadir, 10, 9)
    if stop_after == 'correction':
        return None
    s, idx, _ = B.predictor(R, ch, seed, 10, 9)
    if stop_after == 'predictor':
        return None
    A, b, nodes, _ = B.join(R, s, idx, pool, t)
    up, rs, defects = B.tableau_checks(R, A, b, nodes)
    import hashlib
    h = hashlib.sha256(repr([[int(t) for t in r] for r in A] + [[int(t) for t in b]]).encode()).hexdigest()[:16]
    return 'first nonzero bush defect at d = %d; tableau hash %s' % (next(d for d, v in enumerate(defects) if not R.isz(v)), h)


def case(name, fn):
    B.MUT.clear()
    try:
        out = fn()
        print(f'{name}: no exception; result {out}', flush=True)
    except Exception as e:
        tb = traceback.extract_tb(e.__traceback__)[-1]
        print(f'{name}: REJECTED by {type(e).__name__} {str(e)[:120]!r} at {tb.name}:{tb.lineno}', flush=True)


def replay_choices():
    return B.Choices('replay', copy.deepcopy(CH))


R = ModP(B.SEL)

# 0. positive control: the unmodified replay goes through and the first nonzero bush defect is at d = 100
case('0 unmodified (positive control)', lambda: build(R, replay_choices()))


def mut_seed_g():
    seed = copy.deepcopy(SEED)
    j, w = seed[50]['g'][0]
    seed[50]['g'][0] = [j, str(Q(w) + 1)]
    return build(R, replay_choices(), seed=seed)
case('1 seed stage 50: one g weight + 1', mut_seed_g)


def mut_seed_v():
    seed = copy.deepcopy(SEED)
    for i in range(1, len(seed)):
        d = seed[i]
        if d['m'] and d['v'] < d['k'] + 1 and d['v'] == min(seed[j]['v'] for j, _ in d['m']):
            d['v'] += 1
            print('   (valuation bound of seed stage', i, 'raised to', d['v'], ')')
            break
    return build(R, replay_choices(), seed=seed)
case('2 seed: one valuation bound raised by 1', mut_seed_v)


def mut_struct():
    B.MUT['struct'] = 40
    return build(R, replay_choices())
case('3 pipeline layer 40: one integration-by-parts coefficient doubled', mut_struct)


def mut_chain():
    B.MUT['chain_node'] = True
    return build(R, replay_choices())
case('4 first chain stage moved off its node', mut_chain)


def mut_pool():
    pool = [y if y != Q(681, 1009) else Q(682, 1009) for y in POOL]
    return build(R, replay_choices(), pool=pool)
case('5 pool: mark 681/1009 replaced by 682/1009 (H3)', mut_pool)


def mut_psi():
    B.MUT['psi'] = True
    return build(R, B.Choices('select'))
case('6 psi_10(t^3) + 1 (new choices selected; expect the order conditions to fail)', mut_psi)


def mut_choice():
    ch = copy.deepcopy(CH)
    key = next(k for k in ch if k.startswith('["prep", "forward"') and len(ch[k]) > 2)
    ch[key] = ch[key][:-1]
    print('   (dropped the last trial column of', key, ')')
    return build(R, B.Choices('replay', ch))
case('7 a recorded trial-column choice shortened', mut_choice)


def mut_cols():
    ch = copy.deepcopy(CH)
    key = next(k for k in ch if k.startswith('["basis", "forward", 47, 25') and len(ch[k][1]) < 48)
    ids, cols = ch[key]
    free = [c for c in range(48) if c not in cols]
    cols = cols[:-1] + [free[0]]
    ch[key] = [ids, cols]
    print('   (replaced the last pivot column of', key, 'by a free column', free[0], ')')
    return build(R, B.Choices('replay', ch))
case('8 a recorded pivot column replaced (expected: rejected, or the same tableau as case 0)', mut_cols)
