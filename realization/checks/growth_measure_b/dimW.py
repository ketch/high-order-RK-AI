# Checker B: test dim W_x(H) = min(u_H, 2u_{H-1} - u_{H-2}) in random play of the distinct-node game (k = 10).
import random
from engine import UGame, Q, rank
rng = random.Random(5)
k = 10
tests = bad = 0
for game in range(15):
    g = UGame(k).move(0, k, 0, rng)
    for step in range(40):
        if not g.U[k]:
            break
        for H in range(1, k + 1):
            x = rng.randrange(1, Q)
            W = g.W(x, H, 0)
            dW = rank(W, k + 1) if W else 0
            u = g.dims()
            pred = min(u[H], 2 * u[H - 1] - (u[H - 2] if H >= 2 else 0))
            tests += 1
            if dW != pred:
                bad += 1
                if bad <= 5:
                    print('mismatch', H, u, dW, pred)
        # random legal move
        opts = []
        for _ in range(20):
            H = rng.randrange(0, k + 1); L = rng.randrange(0, H + 1)
            ch = g.move(rng.randrange(1, Q), H, L, rng)
            if ch is not None:
                opts.append(ch)
                break
        if not opts:
            break
        g = opts[0]
print('tests', tests, 'mismatches', bad)
