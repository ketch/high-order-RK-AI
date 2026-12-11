# chk_h1cex.py k q nplays ntries seed out.json [relaxed]
# (with 'relaxed': also report kill paths that reuse nonzero nodes, and which prefix stages those nodes belong to)
# Look for complete distinct-node plays that violate H1'' (x <= kappa) or H1 (x <= 2 kappa).
# 1. Random distinct-node play (policy of chk_search7.policy_play); for every prefix s and level j with
#    a = u_j(s) > b - 1 = kappa (b = u_(j+1) - u_j >= 2), search for a kill path of U_j made of moves of order j+2
#    at nodes that are distinct and unused by the prefix (two-level game of chk_h1pp.py, now with distinct nodes).
# 2. Apply prefix + kill path in the full engine (every move checked, distinct nodes), then try to complete the play
#    (U_k = 0) with random moves of order >= j+2 at unused nodes (ntries attempts).
# 3. Save each complete play; it must be replayed with chk_replay.py, whose H1 check reads only orders and dimensions.
import sys, json, random, math
from geng import Game
from chk_search7 import policy_play, move_classes, random_exact_nu
from chk_h1pp import hyperplane_functionals, projective, key

RELAXED = len(sys.argv) > 7 and sys.argv[7] == "relaxed"

def kill_path(g, A, B, j, used, cap, stats, memo, reuse=False):
    a, b = len(A), len(B) - len(A)
    if a == 0:
        return []
    if b <= 1:
        return None
    kk = (key(A, B), frozenset(used))
    if kk in memo:
        return None
    stats[0] += 1
    if stats[0] > cap:
        raise OverflowError
    q = g.q
    seen = set()
    for x in range(1, q):
        if x in used and not reuse:
            continue
        F = hyperplane_functionals(g, B, x, j)
        for c in projective(len(F), q):
            nu = [sum(ci * f[i] for ci, f in zip(c, F)) % q for i in range(g.k + 1)]
            B2, _ = g.restrict(B, nu)
            A2, _ = g.restrict(A, nu)
            k2 = key(A2, B2)
            if k2 in seen:
                continue
            seen.add(k2)
            p = kill_path(g, A2, B2, j, used if reuse else used | {x}, cap, stats, memo, reuse)
            if p is not None:
                return [(x, nu)] + p
    memo[kk] = None
    return None

def complete(g, j, rng):
    """random completion with orders >= j+2 at unused nodes; returns list of moves or None"""
    k, q = g.k, g.q
    moves = []
    while any(len(B) for B in g.U):
        nodes = [x for x in range(1, q) if x not in g.used]
        if not nodes:
            return None
        cls = {hl: v for hl, v in move_classes(g, nodes).items() if hl[0] >= j + 2}
        if not cls:
            return None
        keys = list(cls)
        H, L = rng.choice(keys)
        x = rng.choice(cls[(H, L)])[0]
        nu = random_exact_nu(g, x, H, L, rng)
        g.apply(x, H, nu)
        moves.append([x, H, nu])
    return moves

if __name__ == "__main__":
    k, q, nplays, ntries, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), \
        int(sys.argv[5]), sys.argv[6]
    rng = random.Random(seed)
    found = []
    ncand = nkill = 0
    for p in range(nplays):
        g = Game(k, q, check_closure=False)
        play = []
        params = (rng.uniform(0, 3), rng.uniform(-1, 2), rng.choice([0, 0.5, 2, 10, 100]))
        policy_play(g, rng, 10 ** 6, params, play)
        g = Game(k, q, check_closure=False)
        for s in range(len(play) + 1):
            if s > 0:
                g.apply(*play[s - 1])
            for j in range(0, k - 1):
                A, B = g.U[j], g.U[j + 1]
                a, b = len(A), len(B) - len(A)
                if a < 1 or b < 2 or a <= b - 1:
                    continue
                ncand += 1
                stats = [0]
                try:
                    path = kill_path(g, A, B, j, set(g.used), 5000, stats, {})
                    if RELAXED:
                        stats2 = [0]
                        rp = kill_path(g, A, B, j, set(), 5000, stats2, {}, reuse=True)
                        if rp is not None:
                            g3 = g.copy()
                            g3.check_closure = True
                            for x3, nu3 in rp:
                                g3.apply(x3, j + 2, nu3, distinct=False)
                            assert len(g3.U[j]) == 0, "relaxed path does not kill U_j"
                            print("RELAXED-VERIFIED play %d s %d j %d: path re-applied in the full engine with reuse allowed,"
                                  " U_j = 0; node of stage s = %d, path nodes %s" % (p, s, j, play[s - 1][0] if s else -1,
                                  [x3 for x3, _ in rp]), flush=True)
                            pref = [m[0] for m in play[:s]]
                            print("RELAXED play %d s %d j %d (x,kappa)=(%d,%d) killable with reuse; path nodes %s; "
                                  "prefix stages of these nodes %s; distinct-node path exists: %s" %
                                  (p, s, j, a, b - 1, [x for x, _ in rp],
                                   [pref.index(x) + 1 if x in pref else None for x, _ in rp], path is not None), flush=True)
                except OverflowError:
                    print("play %d s %d j %d capped" % (p, s, j), flush=True)
                    continue
                if path is None:
                    continue
                nkill += 1
                ok = False
                for t in range(ntries):
                    g2 = g.copy()
                    g2.check_closure = True
                    for x, nu in path:
                        g2.apply(x, j + 2, nu)
                    assert len(g2.U[j]) == 0
                    rest = complete(g2, j, rng)
                    if rest is not None:
                        full = play[:s] + [[x, j + 2, nu] for x, nu in path] + rest
                        found.append(full)
                        print("play %d s %d j %d u_j %d u_j+1 %d (x,kappa)=(%d,%d): kill path %d moves, completed at try %d,"
                              " total stages %d" % (p, s, j, a, a + b, a, b - 1, len(path), t, len(full)), flush=True)
                        ok = True
                        break
                if not ok:
                    print("play %d s %d j %d (x,kappa)=(%d,%d): killable with distinct nodes, no completion in %d tries"
                          % (p, s, j, a, b - 1, ntries), flush=True)
    print("candidates (x > kappa) %d, killable with distinct nodes %d, complete plays saved %d" %
          (ncand, nkill, len(found)), flush=True)
    with open(out, "x") as f:
        json.dump({"k": k, "q": q, "d_k": None, "plays": found}, f)
