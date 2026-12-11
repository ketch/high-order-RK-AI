# chk_search7.py k q target seconds seed out.json [prefix.json]
# Random-policy search for distinct-node plays at k with d_k <= target (k = 7, target 9 contradicts the proved
# distinct-node bound d_7 >= 10, so finding none is a sanity check of the engine and of the bound).
# Each play draws its own policy parameters (alpha, beta, gamma): at each state all move classes (H, L) are
# enumerated over all unused nodes (exact cut [L, H] possible: U_L not inside W_x(H) + U_(L-1)); a class is chosen
# with weight exp(alpha*H + beta*L) * (1 + gamma if only special nodes realize it); then a node of the class
# (special nodes preferred when gamma > 0) and a random functional cutting exactly [L, H].
# A play is abandoned as soon as it has target+1 stages of order < k. With prefix.json, plays start from a random
# prefix (length 1..n-1) of one of the stored plays ("continuation mode").
import sys, json, random, math, time
from geng import Game

class Ech:
    """incremental echelon form mod q"""
    def __init__(self, g):
        self.g, self.rows = g, {}
    def add(self, v):
        q, inv = self.g.q, self.g.inv
        v = [c % q for c in v]
        for p, r in self.rows.items():
            if v[p]:
                f = v[p]
                v = [(a - f * b) % q for a, b in zip(v, r)]
        for i, c in enumerate(v):
            if c:
                iv = inv[c]
                v = [(a * iv) % q for a in v]
                # keep reduced
                for p in list(self.rows):
                    r = self.rows[p]
                    if r[i]:
                        f = r[i]
                        self.rows[p] = [(a - f * b) % q for a, b in zip(r, v)]
                self.rows[i] = v
                return True
        return False

def move_classes(g, nodes):
    """dict (H, L) -> list of (x, slack); and generic slack per H (max over nodes tried, 0 if none)."""
    k = g.k
    cls = {}
    for H in range(0, k + 1):
        uH = len(g.U[H])
        if uH == 0:
            continue
        for x in nodes:
            W = g.W(x, H)
            if len(W) == uH:
                continue
            E = Ech(g)
            for w in W:
                E.add(w)
            prev = len(E.rows)
            for L in range(0, H + 1):
                for u in g.U[L]:
                    E.add(u)
                r = len(E.rows)
                if r > prev:
                    cls.setdefault((H, L), []).append((x, uH - len(W)))
                prev = r
    return cls

def random_exact_nu(g, x, H, L, rng):
    S = g.W(x, H) + (g.U[L - 1] if L >= 1 else [])
    A = g.ann_basis(S, H)
    q = g.q
    for _ in range(1000):
        c = [rng.randrange(q) for _ in A]
        nu = [sum(ci * a[i] for ci, a in zip(c, A)) % q for i in range(g.k + 1)]
        if any(g.dot(nu, u) for u in g.U[L]):
            return nu
    raise RuntimeError("no functional found")

def generic_slack(g, H, cache):
    if H not in cache:
        cache[H] = len(g.U[H]) - max(len(g.W(x, H)) for x in range(1, g.q))
    return cache[H]

def policy_play(g, rng, target, params, play):
    alpha, beta, gamma = params
    k, q = g.k, g.q
    low = sum(1 for h in g.orders if h < k)
    while any(len(B) for B in g.U):
        if not g.used:
            nodes = [0]
        else:
            nodes = [x for x in range(1, q) if x not in g.used]
        if not nodes:
            return "out_of_nodes"
        cls = move_classes(g, nodes)
        gcache = {}
        keys = list(cls)
        wts = []
        for (H, L) in keys:
            w = math.exp(alpha * H + beta * L)
            if nodes != [0] and gamma > 0:
                gs = generic_slack(g, H, gcache)
                if all(s > gs for (x, s) in cls[(H, L)]):
                    w *= (1 + gamma)
            wts.append(w)
        H, L = rng.choices(keys, weights=wts)[0]
        cand = cls[(H, L)]
        if gamma > 0 and nodes != [0]:
            gs = generic_slack(g, H, gcache)
            sp = [x for (x, s) in cand if s > gs]
            x = rng.choice(sp) if sp and rng.random() < 0.7 else rng.choice(cand)[0]
        else:
            x = rng.choice(cand)[0]
        nu = random_exact_nu(g, x, H, L, rng)
        L2, H2 = g.apply(x, H, nu)
        assert (L2, H2) == (L, H)
        play.append([x, H, nu])
        if H < k:
            low += 1
            if low > target:
                return "abandoned"
    return "complete"

def final_d(g):
    """d_j for the levels j at which it can no longer change (U_(j-1) = 0)."""
    d = g.d()
    return {j: d[j] for j in range(1, g.k + 1) if len(g.U[j - 1]) == 0}

def random_play_states(k, q, rng):
    """states (lists of bases) after each stage of one random distinct-node play (random policy as in
    policy_play, special nodes preferred in part of the plays); used by chk_h1pp.py."""
    g = Game(k, q, check_closure=False)
    params = (rng.uniform(0, 3), rng.uniform(-1, 2), rng.choice([0, 0.5, 2, 10, 100]))
    play = []
    policy_play(g, rng, 10 ** 6, params, play)
    g = Game(k, q, check_closure=False)
    states = []
    for x, H, nu in play:
        g.apply(x, H, nu)
        states.append([[r[:] for r in B] for B in g.U])
    return states

if __name__ == "__main__":
    k, q, target, seconds, seed, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), \
        int(sys.argv[5]), sys.argv[6]
    prefixes = None
    if len(sys.argv) > 7:
        P = json.load(open(sys.argv[7]))
        assert P["k"] == k and P["q"] == q
        prefixes = P["plays"]
    rng = random.Random(seed)
    t0 = time.time()
    hist = {}
    mind = {}
    best = []
    found = []
    nplay = 0
    while time.time() - t0 < seconds:
        g = Game(k, q, check_closure=(nplay % 50 == 0))
        play = []
        if prefixes:
            pp = rng.choice(prefixes)
            m = rng.randrange(1, len(pp))
            for x, H, nu in pp[:m]:
                g.apply(x, H, nu)
                play.append([x, H, nu])
        params = (rng.uniform(0, 3), rng.uniform(-1, 2), rng.choice([0, 0.5, 2, 10, 100]))
        res = policy_play(g, rng, target, params, play)
        nplay += 1
        for j, v in final_d(g).items():
            mind[j] = min(mind.get(j, 99), v)
        if res == "complete":
            dk = g.d()[k]
            hist[dk] = hist.get(dk, 0) + 1
            if dk <= target:
                found.append(play)
                print("FOUND d_k = %d play %d d = %s" % (dk, nplay, g.d()), flush=True)
        else:
            hist[res] = hist.get(res, 0) + 1
        if nplay % 200 == 0:
            print("plays %d time %.0f hist %s min final d_j %s" % (nplay, time.time() - t0, hist,
                  sorted(mind.items())), flush=True)
    print("DONE plays %d time %.0f hist %s min final d_j %s found %d" % (nplay, time.time() - t0, hist,
          sorted(mind.items()), len(found)), flush=True)
    with open(out, "x") as f:
        json.dump({"k": k, "q": q, "d_k": target, "plays": found}, f)
