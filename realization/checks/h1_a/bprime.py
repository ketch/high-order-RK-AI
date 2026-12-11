"""bprime.py: in states of random distinct-node plays (checker B's generator), how often is U_(j+1) larger than Q_1(U_j)?
Prints counts of (x, b, b') with b = dim U_(j+1) - x, b' = dim Q_1(U_j) - x.  python3 -B bprime.py k q nplays seed"""
import sys, os, random
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, '..', 'relaxed_games_b'))
from geng import Game
from chk_search7 import random_play_states
k, q, npl, seed = map(int, sys.argv[1:5]); g = Game(k, q, check_closure=False); rng = random.Random(seed); cnt = {}
for p in range(npl):
    for s, U in enumerate(random_play_states(k, q, rng), 1):
        for j in range(k - 1):
            A, B = U[j], U[j + 1]
            if not A: continue
            Q1 = g.rank(A + [g.J(w) for w in A] + [g.tmx(w, 0) for w in A])
            t = (len(A), len(B) - len(A), Q1 - len(A)); cnt[t] = cnt.get(t, 0) + 1
print('(x, b, bprime): count, only b != bprime'); [print(t, cnt[t]) for t in sorted(cnt) if t[1] != t[2]]
print('states', sum(cnt.values()), 'with b != bprime', sum(v for t, v in cnt.items() if t[1] != t[2]))
