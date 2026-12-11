# chk_h1pp.py k q nplays cap seed out.log [plays.json ...]   (stored plays first: all their prefix states)
# Adversarial test of H1'' (x <= kappa) in the distinct-node game over F_q.
# Prefix states: all states of random distinct-node plays (random policy). For each state and each level j with
# a = u_j >= 1 and b = u_(j+1) - u_j >= 2 (b <= 1 with a >= 1 is excluded by the proved statement), decide whether
# U_j can be killed by further moves of order >= j+2, in the relaxation where nonzero nodes may be reused
# (a superset of the distinct-node continuations).
# Reduction (proved in CHECK.md): this depends only on (A, B) = (U_j, U_(j+1)) and the two-level game
#   move: node x != 0, hyperplane K of B containing W_x cap B, W_x = J B + (t - x) B (in P_(j+2)); (A, B) -> (A cap K, K).
# H1'' says: killable implies a <= b - 1 (x <= kappa, x = a, kappa = b - 1).
# DFS with memo; prune b <= 1 (proved dead); cap on the number of states expanded per search (undecided if hit).
import sys, random, time, json
from geng import Game
from chk_search7 import random_play_states

def key(A, B):
    return (tuple(map(tuple, A)), tuple(map(tuple, B)))

def hyperplane_functionals(g, B, x, j):
    """Functionals nu on P_(j+2) killing W_x = J B + (t-x) B, whose restrictions to B are independent; s of them."""
    W = g.rref([g.J(b) for b in B] + [g.tmx(b, x) for b in B])
    Aw = g.ann_basis(W, j + 2)
    chosen, rows = [], []
    for f in Aw:
        r = [g.dot(f, b) for b in B]
        if g.rank(rows + [r]) > len(rows):
            rows.append(r)
            chosen.append(f)
    return chosen

def projective(s, q):
    # all nonzero c in F_q^s with first nonzero entry 1
    for lead in range(s):
        n = s - lead - 1
        for m in range(q ** n):
            c = [0] * lead + [1]
            for _ in range(n):
                c.append(m % q)
                m //= q
            yield c

def killable(g, A, B, j, cap, memo, stats):
    a, b = len(A), len(B) - len(A)
    if a == 0:
        return True
    if b <= 1:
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
        s = len(F)
        if s == 0:
            continue
        for c in projective(s, q):
            nu = [sum(ci * f[i] for ci, f in zip(c, F)) % q for i in range(g.k + 1)]
            B2, cb = g.restrict(B, nu)
            assert cb
            A2, ca = g.restrict(A, nu)
            k2 = key(A2, B2)
            if k2 in seen:
                continue
            seen.add(k2)
            if killable(g, A2, B2, j, cap, memo, stats):
                res = True
                break
        if res:
            break
    memo[kk] = res
    return res

if __name__ == "__main__":
    k, q, nplays, cap, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), \
        int(sys.argv[5]), sys.argv[6]
    rng = random.Random(seed)
    g0 = Game(k, q, check_closure=False)
    f = open(out, "x")
    table = {}
    done = set()
    t0 = time.time()
    sources = []
    if len(sys.argv) > 7:
        for fn in sys.argv[7:]:
            P = json.load(open(fn))
            assert P["k"] == k and P["q"] == q
            for pl in P["plays"]:
                g = Game(k, q, check_closure=False)
                st = []
                for x, H, nu in pl:
                    g.apply(x, H, nu)
                    st.append([[r[:] for r in B] for B in g.U])
                sources.append(st)
    for p in range(len(sources) + nplays):
        states = sources[p] if p < len(sources) else random_play_states(k, q, rng)
        for U in states:
            for j in range(0, k - 1):
                A, B = U[j], U[j + 1]
                a, b = len(A), len(B) - len(A)
                if a < 1 or b < 2:
                    continue
                kk = (j, key(A, B))
                if kk in done:
                    continue
                done.add(kk)
                stats = [0]
                try:
                    r = killable(g0, A, B, j, cap, {}, stats)
                    tag = "killable" if r else "not"
                except OverflowError:
                    tag = "capped"
                xk = (a, b - 1)
                table.setdefault(xk, {}).setdefault(tag, 0)
                table[xk][tag] += 1
                viol = (tag == "killable" and a > b - 1)
                print("play %d j %d u_j %d u_j+1 %d (x,kappa)=(%d,%d) %s states %d%s" %
                      (p, j, a, a + b, a, b - 1, tag, stats[0], "  H1'' VIOLATION" if viol else ""), file=f, flush=True)
    print("summary k %d q %d plays %d cap %d time %.0f s" % (k, q, nplays, cap, time.time() - t0), file=f)
    for xk in sorted(table):
        print("(x,kappa)=%s %s%s" % (xk, table[xk], "  <- x > kappa" if xk[0] > xk[1] else ""), file=f)
    f.close()
