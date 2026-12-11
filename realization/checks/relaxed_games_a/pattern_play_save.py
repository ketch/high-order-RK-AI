"""Checker A copy of relaxed_games/pattern_play.py that also saves the successful plays (moves with functionals) to
pp_saved_<k>_<q>_<seed>.json, so that they can be replayed independently (verify_plays.py). The random calls are unchanged,
so the successes are the same as in the original run with the same arguments.

Replay the *pattern* of a saved play over another field F_q with fresh random choices.

usage: python3 pattern_play.py file_best.json index q tries seed
The pattern is the list of (order H, lowest level cut L, special?) of the stages of the saved play (special = the node is
special at level H: dim W_x(H) below its generic value).  For each stage: if special, the node is drawn from the unused
special nodes at level H (the attempt fails if there is none), else from the unused nodes that are not special at H;
the functional is random among those killing W_x(H) + U_(L-1) and not U_L, so that exactly [L, H] is cut (checked).
Prints the number of successful attempts (U_k = 0 with the same d-sequence) and the d-sequence.
"""
import sys
import json
import numpy as np
from engine import State, wmat

fn, idx, q, tries, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
Z = json.load(open(fn))
rng = np.random.default_rng(seed)
if 'plays' in Z:                      # pattern from a saved play
    k, q0 = Z['k'], Z['q']
    play = Z['plays'][idx]
    S = State(k, q0)
    pattern = []
    for x, H, nu in play:
        D = S.D()
        L = S.apply(x, H, np.array(nu, np.int64))
        pattern.append((H, L, bool(H >= 1 and x != 0 and D[H, x] < D[H, 1:].max())))
    d_target = S.d()
else:                                 # pattern from relaxed_budget.py: Z[str(idx)]['pattern']
    pattern = [tuple(p) for p in Z[str(idx)]['pattern']]
    k = pattern[0][0]
    d_target = [sum(1 for H, L, s in pattern if H < j) for j in range(k + 1)]
print('pattern (H, L, special):', pattern, ' d =', d_target, flush=True)

ok = 0
fail_at = {}
saved = []
for t in range(tries):
    S = State(k, q)
    good = True
    moves = []
    for n, (H, L, sp) in enumerate(pattern):
        if n == 0:
            nu = np.zeros(k + 1, np.int64); nu[0] = 1
            S.apply(0, k, nu); moves.append([0, k, nu.tolist()]); continue
        D = S.D()
        unused = [x for x in range(1, q) if x not in S.used]
        cand = [x for x in unused if (D[H, x] < D[H, 1:].max()) == sp and S.u[H] > D[H, x]]
        rng.shuffle(cand)
        done = False
        for x in cand[:6]:
            A = S.annihilator(H, x, L)
            if A.shape[0] == 0:
                continue
            UL = S.basis(L)
            if not np.any((UL @ A.T) % q):
                continue
            for _ in range(20):
                nu = (rng.integers(0, q, size=A.shape[0]) @ A) % q
                if np.any((UL @ nu) % q):
                    break
            T = S.copy()
            Lr = T.apply(x, H, nu)
            assert Lr == L
            S = T; done = True
            moves.append([int(x), int(H), [int(c) for c in nu]])
            break
        if not done:
            good = False
            fail_at[n + 1] = fail_at.get(n + 1, 0) + 1
            break
    if good:
        S.check_closure()
        if S.u[k] == 0 and S.d() == d_target:
            ok += 1
            saved.append(moves)
        else:
            fail_at['end'] = fail_at.get('end', 0) + 1
json.dump({'k': k, 'q': q, 'd_k': d_target[k], 'plays': saved}, open('pp_saved_%d_%d_%d.json' % (k, q, seed), 'w'))
print('q', q, 'tries', tries, 'successes', ok, ' failures by stage', sorted(fail_at.items(), key=str))
