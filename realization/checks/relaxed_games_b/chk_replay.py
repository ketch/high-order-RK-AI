# chk_replay.py plays.json [kk] -- replay stored plays with the independent engine geng.py.
# Each move of a stored play is [node, order H, nu] with nu(p) = sum_i nu[i] * (coefficient of t^i in p).
# Prints per stage: node, H, cut [L,H], slack at the node used and the generic slack at H, u after the move.
# Then: d-vector, U_k = 0, and the H1 / H1'' data on every prefix state.
# Optional kk < k: also replay the play as a play of the game at kk (functionals restricted to P_kk,
# stages of order > kk get order kk; stages that then cut nothing are dropped) and report d_kk.
import json, sys
from geng import Game

def replay(k, q, play, verbose=True):
    g = Game(k, q)
    states = [g.dims()]
    info = []
    for s, (x, H, nu) in enumerate(play, 1):
        assert len(nu) == k + 1
        sl = g.slack(x, H)
        gsl = g.generic_slack(H) if x != 0 else None
        nsp = None
        if H >= 1:
            nsp = sum(1 for y in range(1, q) if g.slack(y, H) > (gsl if gsl is not None else 0))
        L, H2 = g.apply(x, H, nu)
        u = g.dims()
        states.append(u)
        special = (gsl is not None and sl > gsl)
        info.append((s, x, H, L, sl, gsl, special, u))
        if verbose:
            print("stage %2d node %3d H %2d cut [%d,%d] slack %d generic %s #x in F_q^* with slack>generic %s %s u %s" %
                  (s, x, H, L, H, sl, gsl, nsp, "SPECIAL" if special else "", u))
    assert all(v == 0 for v in g.dims()), "U not all zero at the end"
    assert len(g.used) == len(play), "nodes not distinct"
    return g, states, info

def h1_checks(k, play, states):
    """For every prefix s and every j with j+2 <= k and all later orders >= j+2, x = u_j(s), kappa = u_(j+1)(s) - u_j(s) - 1."""
    orders = [m[1] for m in play]
    n = len(play)
    recs = []
    for s in range(n + 1):
        later = orders[s:]
        for j in range(0, k - 1):
            if all(h >= j + 2 for h in later):
                u = states[s]
                x = u[j]
                kap = u[j + 1] - u[j] - 1
                if x >= 1:
                    recs.append((s, j, x, kap))
    return recs

def restrict_play(k, kk, play):
    out = []
    for x, H, nu in play:
        out.append([x, min(H, kk), nu[:kk + 1]])
    return out

if __name__ == "__main__":
    fn = sys.argv[1]
    D = json.load(open(fn))
    k, q = D["k"], D["q"]
    print("file", fn, "k", k, "q", q, "claimed d_k", D.get("d_k"), "plays", len(D["plays"]))
    for i, play in enumerate(D["plays"]):
        print("=== play", i, "stages", len(play))
        g, states, info = replay(k, q, play)
        d = g.d()
        print("d =", d, " d_k =", d[k], " stages =", len(play), " U_k = 0: True, nodes distinct: True")
        print("special stages (stage, H):", [(s, H) for (s, x, H, L, sl, gsl, sp, u) in info if sp])
        print("pattern [L,H]:", [(L, H) for (s, x, H, L, sl, gsl, sp, u) in info])
        recs = h1_checks(k, play, states)
        viol_h1 = [r for r in recs if r[2] > 2 * r[3]]
        viol_h1pp = [r for r in recs if r[2] > r[3]]
        print("H1 states with x >= 1 (s, j, x, kappa):", recs)
        print("violations of H1 (x <= 2 kappa):", viol_h1)
        print("violations of H1'' (x <= kappa):", viol_h1pp)
        if len(sys.argv) > 2:
            kk = int(sys.argv[2])
            g2 = Game(kk, q)
            kept = 0
            for x, H, nu in restrict_play(k, kk, play):
                if all(g2.dot(nu, u) == 0 for u in g2.U[H]):
                    # cuts nothing at levels <= kk; it must also be legal-or-useless: check it kills W (else illegal)
                    for w in g2.W(x, H):
                        assert g2.dot(nu, w) == 0
                    continue
                g2.apply(x, H, nu)
                kept += 1
            assert all(v == 0 for v in g2.dims())
            print("as a play at k = %d: %d stages kept, d = %s, d_%d = %d" % (kk, kept, g2.d(), kk, g2.d()[kk]))
