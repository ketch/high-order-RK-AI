# h1_primes.py: recheck chain configurations (growth14/closure2.py notation) modulo several primes:
# x, b of W1 = Q_1(W), Lemma I (sum dim N_c vs rank on W), closure dimension.  [M]
# python3 -B h1_primes.py "k;[(xi,j0,L),...]" P1 P2 ...
import sys, os
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, "..", "growth14"))
spec, primes = sys.argv[1], [int(p) for p in sys.argv[2:]]
k, chains = spec.split(";"); k = int(k); chains = eval(chains)
from h1_relax import Game, closure
import h1_lemI
for P in primes:
    sys.argv = ["closure.py", str(P)]
    for m in ("closure", "closure2"):
        sys.modules.pop(m, None)
    import closure as C
    import closure2 as C2
    D = k + 1
    W, W1 = C2.config(k, chains, D)
    g = Game(k + 3, P, check_closure=False)
    A = g.rref([[0] + list(v) + [0] * (g.k - len(v)) for v in W])
    B = g.rref(A + [g.J(w) for w in A] + [g.tmx(w, 0) for w in A])
    sL, rL, RL, sN, rN, RN, nodes = h1_lemI.NL(g, A, B)
    cl = closure(g, A, B, rounds=True)
    print("P %d k %d chains %s x %d b %d  sum dim L %d rank on W %d  sum dim N %d rank on W %d  nodes %s  closure %d/%d rounds %s"
          % (P, k, chains, len(A), len(B) - len(A), sL, RL, sN, RN, nodes, cl[0], len(B), cl[2]), flush=True)
