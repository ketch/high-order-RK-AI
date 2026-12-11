# chk_pattern.py plays.json i k q tries seed T out.json
# Redraw a play of the given cut pattern [(L,H)] (taken from play i of plays.json, replayed with geng.py)
# over F_q with fresh random choices: at each stage a random unused node x for which the exact cut [L,H] is possible
# (nu kills W_x(H) + U_(L-1), not U_L), random nu. One-step lookahead: up to T candidate (x, nu) are tried and one
# is kept for which the next stage of the pattern is possible. Successful plays are saved to out.json (format of
# the stored plays: [node, H, nu]) and must then be replayed with chk_replay.py.
import json, sys, random, time
from geng import Game

def exact_cut_nus(g, x, H, L):
    S = g.W(x, H) + (g.U[L - 1] if L >= 1 else [])
    A = g.ann_basis(S, H)
    if not A:
        return None
    # some combination must not kill U_L
    if all(g.dot(a, u) == 0 for a in A for u in g.U[L]):
        return None
    return A

def random_nu(g, A, L, rng):
    q = g.q
    while True:
        c = [rng.randrange(q) for _ in A]
        nu = [sum(ci * a[i] for ci, a in zip(c, A)) % q for i in range(g.k + 1)]
        if any(g.dot(nu, u) for u in g.U[L]):
            return nu

def feasible_nodes(g, H, L):
    out = []
    for x in range(1, g.q):
        if x in g.used:
            continue
        if exact_cut_nus(g, x, H, L) is not None:
            out.append(x)
    return out

def any_feasible(g, H, L):
    for x in range(1, g.q):
        if x not in g.used and exact_cut_nus(g, x, H, L) is not None:
            return True
    return False

def attempt(pattern, k, q, rng, T):
    g = Game(k, q, check_closure=False)
    play = []
    for s, (L, H) in enumerate(pattern):
        if s == 0:
            cands = [0]
        else:
            cands = feasible_nodes(g, H, L)
            rng.shuffle(cands)
        if not cands:
            return None, s + 1
        best = None
        tries = 0
        for x in cands:
            A = exact_cut_nus(g, x, H, L)
            for _ in range(3):
                nu = random_nu(g, A, L, rng)
                g2 = g.copy()
                L2, H2 = g2.apply(x, H, nu)
                assert (L2, H2) == (L, H)
                tries += 1
                if s + 1 == len(pattern) or any_feasible(g2, pattern[s + 1][1], pattern[s + 1][0]):
                    best = (x, nu, g2)
                    break
                if best is None:
                    fallback = (x, nu, g2)
                if tries >= T:
                    break
            if best is not None or tries >= T:
                break
        if best is None:
            best = fallback
        x, nu, g = best
        play.append([x, H, nu])
    return play, None

if __name__ == "__main__":
    fn, i, k, q, tries, seed, T, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), \
        int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
    D = json.load(open(fn))
    g = Game(D["k"], D["q"])
    pattern = []
    for x, H, nu in D["plays"][i]:
        L, H = g.apply(x, H, nu)
        pattern.append((L, H))
    assert D["k"] == k
    print("pattern", pattern, flush=True)
    rng = random.Random(seed)
    good = []
    fails = {}
    t0 = time.time()
    for t in range(tries):
        play, fs = attempt(pattern, k, q, rng, T)
        if play is None:
            fails[fs] = fails.get(fs, 0) + 1
        else:
            good.append(play)
            print("success at try", t, flush=True)
    print("q", q, "tries", tries, "successes", len(good), "failures by stage", sorted(fails.items()),
          "time %.0f s" % (time.time() - t0), flush=True)
    with open(out, "x") as f:
        json.dump({"k": k, "q": q, "d_k": None, "plays": good}, f)
