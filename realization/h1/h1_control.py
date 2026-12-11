# h1_control.py k q nplays ntries seed out.log
# Positive control of the closure test of h1_relax.py [M]: from states (A, B) = (U_j, U_(j+1)) of random distinct-node
# plays, try random kill paths of A and B made of moves of order j+2 at distinct nodes not used before (these are real
# moves: Lemma A(iii) of ../growth_measure/NOTES.md). Whenever one succeeds, the closure S_infinity must be all of B*.
# A failure (closure smaller) would mean an error in the closure model or its implementation; the script stops at once.
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from h1_relax import Game, hyperplane_functionals, closure, key
from chk_search7 import policy_play

def random_kill(g, A, B, j, used, rng):
    q = g.q
    used = set(used)
    nodes = []
    while len(B):
        if len(A) and len(B) - len(A) <= 1:
            return None
        cand = [x for x in range(1, q) if x not in used]
        rng.shuffle(cand)
        moved = False
        for x in cand:
            F = hyperplane_functionals(g, B, x, j)
            if not F:
                continue
            c = [rng.randrange(q) for _ in F]
            if not any(c):
                c[0] = 1
            nu = [sum(ci * f[i] for ci, f in zip(c, F)) % q for i in range(g.k + 1)]
            B, cb = g.restrict(B, nu)
            assert cb
            A, _ = g.restrict(A, nu)
            used.add(x)
            nodes.append(x)
            moved = True
            break
        if not moved:
            return None
    return nodes

if __name__ == "__main__":
    k, q, nplays, ntries, seed, out = (int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]),
                                       int(sys.argv[5]), sys.argv[6])
    rng = random.Random(seed)
    g0 = Game(k, q, check_closure=False)
    f = open(out, "x")
    nk = nt = 0
    stat = {}
    for p in range(nplays):
        g = Game(k, q, check_closure=False)
        params = (rng.uniform(0, 3), rng.uniform(-1, 2), rng.choice([0, 0.5, 2, 10, 100]))
        play = []
        policy_play(g, rng, 10 ** 6, params, play)
        g = Game(k, q, check_closure=False)
        for s, (x0, H0, nu0) in enumerate(play, 1):
            g.apply(x0, H0, nu0)
            U = g.U
            for j in range(0, k - 1):
                A, B = U[j], U[j + 1]
                a, b = len(A), len(B) - len(A)
                if a < 1 or b < 2:
                    continue
                nt += 1
                for t in range(ntries):
                    path = random_kill(g0, A, B, j, set(g.used), rng)
                    if path is not None:
                        cl, clA = closure(g0, A, B)
                        nk += 1
                        stat[(a, b - 1)] = stat.get((a, b - 1), 0) + 1
                        print("play %d s %d j %d (x,kappa)=(%d,%d) distinct-node kill path %s closure %d/%d" %
                              (p, s, j, a, b - 1, path, cl, a + b), file=f, flush=True)
                        if cl != a + b:
                            print("CONTROL FAILED", file=f, flush=True)
                            raise SystemExit("control failed")
                        break
    print("states tested %d, killed by a random distinct-node path %d (all with full closure); by (x,kappa): %s"
          % (nt, nk, sorted(stat.items())), file=f)
    f.close()
