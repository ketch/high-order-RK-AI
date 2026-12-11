"""Test of the observation of growth_measure NOTES Section 2: dim W_x(H) = min(u_H, 2u_(H-1) - u_(H-2)) for generic x
(W_x(H) = J U_(H-1) + (t-x) U_(H-1)), in (a) random plays of gen.Game and (b) the states along recorded beam plays.
W is computed here directly (shift matrices), not with gen.W.

usage: python3 wtest.py ORIGDIR k nplays seed [play.json ...]
"""
import sys
import json
import numpy as np

orig = sys.argv[1]
sys.path.insert(0, orig)
import gen
P = gen.P
k, nplays, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
plays = sys.argv[5:]
rng = np.random.default_rng(seed)
invs = [0] + [pow(i, P - 2, P) for i in range(1, k + 2)]


def rk(M):
    return 0 if M is None or M.shape[0] == 0 else gen.rref(M).shape[0]


def W(U, H, x):
    B = U[H - 1]
    if B.shape[0] == 0:
        return None
    JB = np.zeros_like(B)
    TB = np.zeros_like(B)
    for i in range(k):
        JB[:, i + 1] = (B[:, i] * invs[i + 1]) % P
        TB[:, i + 1] = B[:, i]
    TB = (TB - (x * B) % P) % P
    return np.vstack([JB, TB])


stats = {"cases": 0, "agree": 0, "above": 0, "below": 0, "examples": []}


def test_state(U, nodes):
    u = [b.shape[0] for b in U]
    for H in range(1, k + 1):
        if u[H] == 0:
            continue
        x = int(rng.integers(1, P))
        w = rk(W(U, H, x))
        um2 = u[H - 2] if H >= 2 else 0
        pred = min(u[H], 2 * u[H - 1] - um2)
        stats["cases"] += 1
        if w == pred:
            stats["agree"] += 1
        else:
            stats["above" if w > pred else "below"] += 1
            if len(stats["examples"]) < 10:
                stats["examples"].append({"H": H, "u": u, "dimW": w, "pred": pred})


# (a) random plays
for p in range(nplays):
    g = gen.Game(k, int(rng.integers(1 << 30)))
    while g.U[k].shape[0] > 0:
        test_state(g.U, g.nodes)
        x = int(rng.integers(1, P)) if 0 in g.nodes else 0
        Hs = [H for H in range(k + 1) if g.U[H].shape[0] > 0]
        for _ in range(50):
            H = int(rng.choice(Hs))
            L = int(rng.integers(0, H + 1))
            r = g.try_move(x, H, L)
            if r is not None:
                g.apply(x, *r)
                break
        else:
            break
ra = dict(stats)
print("random plays:", json.dumps({kk: ra[kk] for kk in ("cases", "agree", "above", "below")}), ra["examples"][:3])

# (b) recorded plays
for f in plays:
    stats.update({"cases": 0, "agree": 0, "above": 0, "below": 0, "examples": []})
    d = json.load(open(f))
    g = gen.Game(d["k"], 0)
    assert d["k"] == k
    for mv in d["moves"]:
        test_state(g.U, g.nodes)
        h = mv["h"]
        nu = np.array(mv["nus"][str(h)], dtype=np.int64)
        g.U = [gen.cut(g.U[j], nu) if j <= h else g.U[j] for j in range(k + 1)]
        g.nodes.append(mv["x"])
        g.orders.append(h)
    print(f, json.dumps({kk: stats[kk] for kk in ("cases", "agree", "above", "below")}), stats["examples"][:3])
