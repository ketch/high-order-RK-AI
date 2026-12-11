"""Cross-check: the author's NL() (realization/h1/h1_lemI.py) on my exact counterexamples, mod 41 and 53."""
import sys, os, ast
H1 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'h1')
RGB = os.path.join(H1, '..', 'checks', 'relaxed_games_b')
sys.path.insert(0, H1); sys.path.insert(0, RGB)
from geng import Game
from h1_lemI import NL
for fn in sys.argv[1:]:
    W = ast.literal_eval(open(fn).read())
    K = len(W[0]) - 1
    for q in (41, 53):
        g = Game(K + 1, q)
        A = [[0] + [a % q for a in row] for row in W]
        B = g.rref(A + [g.J(w) for w in A] + [g.tmx(w, 0) for w in A])
        sL, rL, RL, sN, rN, RN, nodes = NL(g, A, B)
        print(fn, 'q', q, 'x', len(A), 'b', len(B) - len(A), 'sumL', sL, 'sumN', sN, 'rank N', rN, 'rank of R on N', RN, 'Lemma I', sN == RN, 'nodes', nodes[:8])
