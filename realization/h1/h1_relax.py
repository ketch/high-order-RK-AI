# h1_relax.py k q nplays capA capAB seed out.log
# For the states of random distinct-node plays (checker B's generator, ../checks/relaxed_games_b/chk_search7.py),
# and every level j with x = u_j >= 2, b = u_(j+1) - u_j >= 2, decide [M, over F_q]:
#   killA  : U_j can be killed by moves of order >= j+2 in the free-reuse relaxation (nonzero nodes, two-level game
#            of checker B, Lemma R of ../checks/relaxed_games_b/CHECK.md) -- the test of checker B;
#   killAB : U_j AND U_(j+1) can both be killed in the same relaxation (what H1 needs: 2(k+1) <= p);
#   clos   : dim of the closure S_infinity of ../growth14/NOTES.md 3.1 (all nodes of F_q, node 0 included);
#            S_infinity = B* (dim x+b) is necessary for any real continuation of order >= j+2 that kills U_(j+1);
#   closA  : rank of S_infinity restricted to U_j (= x is necessary for killing U_j alone).
# Needs geng.py, chk_search7.py, chk_h1pp.py of checker B in the directory given by RGB (default ../checks/relaxed_games_b).
import sys, os, random, time
sys.path.insert(0, os.environ.get("RGB", os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "checks", "relaxed_games_b")))
from geng import Game
from chk_search7 import random_play_states
from chk_h1pp import hyperplane_functionals, projective, key, killable

def coords(g, Bas, v):
    """coordinates of v in the basis Bas (rows, reduced echelon from g.rref), or None"""
    q = g.q
    v = [c % q for c in v]
    co = []
    for r in Bas:
        p = next(i for i, c in enumerate(r) if c)
        co.append(v[p])
        v = [(a - v[p] * b) % q for a, b in zip(v, r)]
    if any(v):
        return None
    return co

def nullspace(g, rows, n):
    q = g.q
    if not rows:
        return [[int(i == j) for j in range(n)] for i in range(n)]
    R = g.rref(rows)
    piv = [next(i for i, c in enumerate(r) if c) for r in R]
    out = []
    for f in range(n):
        if f in piv:
            continue
        v = [0] * n
        v[f] = 1
        for r, p in zip(R, piv):
            v[p] = (-r[f]) % q
        out.append(v)
    return out

def closure(g, A, B, nodes=None, rounds=False):
    """S_infinity of growth14 3.1 for W = span A, W1 = span B (functionals on B as value vectors on the basis B)."""
    q = g.q
    nodes = range(q) if nodes is None else nodes
    Bb = g.rref(B)
    n1 = len(Bb)
    Im = [coords(g, Bb, w) for w in A]
    Jm = [coords(g, Bb, g.J(w)) for w in A]
    Tm = [coords(g, Bb, g.tmx(w, 0)) for w in A]
    assert all(v is not None for v in Im + Jm + Tm), "closure property U_j + tU_j + JU_j in U_(j+1) fails"
    S = []
    hist = []
    while True:
        new = list(S)
        m = len(S)
        for c in nodes:
            rows = []
            for wi in range(len(A)):
                rows.append([(Tm[wi][r] - c * Im[wi][r]) % q for r in range(n1)] + [0] * m)
                rows.append([Jm[wi][r] for r in range(n1)] +
                            [(-sum(S[l][r] * Im[wi][r] for r in range(n1))) % q for l in range(m)])
                rows.append([0] * n1 + [sum(S[l][r] * (Jm[wi][r] + Tm[wi][r] - c * Im[wi][r]) for r in range(n1)) % q
                                        for l in range(m)])
            for v in nullspace(g, rows, n1 + m):
                new.append(v[:n1])
        R = g.rref(new) if new else []
        hist.append(len(R))
        if len(R) == len(S):
            break
        S = R
    # rank on A: values of the functionals on the elements of A
    rA = g.rank([[sum(f[r] * Im[wi][r] for r in range(n1)) % q for wi in range(len(A))] for f in S]) if S else 0
    return (len(S), rA, hist) if rounds else (len(S), rA)

def killAB(g, A, B, j, cap, memo, stats, path):
    """both A and B killed by moves of order j+2 at nonzero nodes, reuse allowed (relaxation)"""
    a, b = len(A), len(B) - len(A)
    if len(B) == 0:
        return True
    if a > 0 and b <= 1:
        return False
    kk = key(A, B)
    if kk in memo:
        return memo[kk]
    stats[0] += 1
    if stats[0] > cap:
        raise OverflowError
    q = g.q
    seen = set()
    res = False
    for x in range(1, q):
        F = hyperplane_functionals(g, B, x, j)
        if not F:
            continue
        for c in projective(len(F), q):
            nu = [sum(ci * f[i] for ci, f in zip(c, F)) % q for i in range(g.k + 1)]
            B2, cb = g.restrict(B, nu)
            assert cb
            A2, _ = g.restrict(A, nu)
            k2 = key(A2, B2)
            if k2 in seen:
                continue
            seen.add(k2)
            if killAB(g, A2, B2, j, cap, memo, stats, path):
                path.append((x, nu))
                res = True
                break
        if res:
            break
    memo[kk] = res
    return res

if __name__ == "__main__":
    k, q, nplays, capA, capAB, seed, out = (int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]),
                                            int(sys.argv[5]), int(sys.argv[6]), sys.argv[7])
    rng = random.Random(seed)
    g0 = Game(k, q, check_closure=False)
    f = open(out, "x")
    done = set()
    table = {}
    t0 = time.time()
    for p in range(nplays):
        states = random_play_states(k, q, rng)
        for s, U in enumerate(states, 1):
            for j in range(0, k - 1):
                A, B = U[j], U[j + 1]
                a, b = len(A), len(B) - len(A)
                if a < 2 or b < 2:
                    continue
                kk = (j, key(A, B))
                if kk in done:
                    continue
                done.add(kk)
                try:
                    kA = killable(g0, A, B, j, capA, {}, [0])
                except OverflowError:
                    kA = None
                path = []
                try:
                    kAB = killAB(g0, A, B, j, capAB, {}, [0], path)
                except OverflowError:
                    kAB = None
                cl, clA = closure(g0, A, B)
                xk = (a, b - 1)
                tag = (kA, kAB, cl == a + b, clA == a)
                table.setdefault(xk, {}).setdefault(tag, 0)
                table[xk][tag] += 1
                flag = ""
                if a > 2 * (b - 1) and (kA or kAB or cl == a + b):
                    flag = "  H1-RELEVANT"
                print("play %d s %d j %d (x,kappa)=(%d,%d) killA %s killAB %s closure %d/%d closA %d/%d%s%s" %
                      (p, s, j, a, b - 1, kA, kAB, cl, a + b, clA, a, flag,
                       ("  path " + str([x for x, _ in reversed(path)])) if kAB else ""), file=f, flush=True)
    print("summary k %d q %d plays %d time %.0f s" % (k, q, nplays, time.time() - t0), file=f)
    print("key: (x,kappa) -> {(killA, killAB, closure full, closure spans U_j*): count}", file=f)
    for xk in sorted(table):
        print("(x,kappa)=%s %s%s" % (xk, table[xk], "  <- x > 2 kappa" if xk[0] > 2 * xk[1] else ""), file=f)
    f.close()
