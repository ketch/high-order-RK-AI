"""hj_check.py: recompute H_J (W + JW = W + JW + tW) with checker B's game engine for given play states.
python3 -B hj_check.py k q nplays seed "p,s,j;p,s,j;..." """
import sys, os, random
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, '..', 'relaxed_games_b'))
from geng import Game
from chk_search7 import random_play_states
k, q, npl, seed = map(int, sys.argv[1:5]); want = {tuple(map(int, t.split(','))) for t in sys.argv[5].split(';')}
g = Game(k, q, check_closure=False); rng = random.Random(seed)
for p in range(npl):
    st = random_play_states(k, q, rng)
    for s, U in enumerate(st, 1):
        for j in range(k - 1):
            if (p, s, j) in want:
                A = U[j]; JA = [g.J(w) for w in A]; TA = [g.tmx(w, 0) for w in A]
                x = len(A); q1 = g.rank(A + JA + TA)
                print('play %d s %d j %d: x %d, dim Q_1(W) %d (b %d), dim(W+JW) %d, dim(W+tW) %d, H_J %s' %
                      (p, s, j, x, q1, q1 - x, g.rank(A + JA), g.rank(A + TA), g.rank(A + JA) == q1))
    if p >= max(t[0] for t in want): break
