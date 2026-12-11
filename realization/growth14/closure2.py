"""closure2.py: as closure.py, with the wider family of chains E_n(xi), n in Z: E_n = I_n (n >= 0, n-fold integral, then value at xi),
E_(-i) = i-th derivative at xi. E_n o J = E_(n+1), E_n o t = xi E_n - n E_(n+1) [P], so every chain of consecutive indices is closed.
A chain (xi, j0, L): level k+1 rows E_j, j0 <= j < j0+L; level k rows E_j, j0 <= j <= j0+L. xi = 0 allowed (only n <= -1 nonzero).
python3 -B closure2.py P k0 k1 xmin nchmax   prints the largest killable x for each b (and each line with x >= xmin)."""
import sys, itertools
sys.argv += [] 
import closure as C
P = C.P
def E(n, xi, D):
    if n >= 0: return C.I(n, xi, D)
    i = -n; out = []
    for m in range(1, D + 1):     # d^i/dt^i t^m at xi = m!/(m-i)! xi^(m-i)
        if m < i: out.append(0); continue
        c = 1
        for q in range(m - i + 1, m + 1): c = c * q % P
        out.append(c * pow(xi, m - i, P) % P)
    return out
def config(k, chains, D):
    om = [E(j, xi, D) for xi, j0, L in chains for j in range(j0, j0 + L)]
    z = [E(j, xi, D) for xi, j0, L in chains for j in range(j0, j0 + L + 1)]
    return C.kernel_space(z, k, D), C.kernel_space(om, k + 1, D)
if __name__ == '__main__':
    k0, k1, xmin, nchmax = map(int, sys.argv[2:6])
    nodes = list(range(P)); best = {}; seen = set()
    XI = (0, 3, 7, 11); JR = int(sys.argv[7]) if len(sys.argv) > 7 else 3; LR = int(sys.argv[8]) if len(sys.argv) > 8 else 6
    for k in range(k0, k1 + 1):
        D = k + 1
        for nch in range(int(sys.argv[6]) if len(sys.argv) > 6 else 1, nchmax + 1):
            for xis in itertools.combinations(XI, nch):
                for js in itertools.product(range(-JR, JR + 1), repeat=nch):
                    if any(xi == 0 and j0 >= 0 for xi, j0 in zip(xis, js)): continue
                    for Ls in itertools.product(range(0, LR), repeat=nch):
                        chains = list(zip(xis, js, Ls))
                        W, W1 = config(k, chains, D)
                        x, b = len(W), len(W1) - len(W)
                        if x < xmin or b < 2 or b > 4 or C.has_monomial(W, D): continue
                        key = (k, tuple(map(tuple, W)), tuple(map(tuple, W1)))
                        if key in seen: continue
                        seen.add(key)
                        cd = C.closure_dim(W, W1, D, nodes)
                        if cd is None: continue
                        kill = cd == len(W1)
                        if kill: best[b] = max(best.get(b, 0), x)
                        if kill or x >= xmin + 1: print(k, chains, 'x=%d b=%d closure=%d' % (x, b, cd), 'KILLABLE' if kill else '', flush=True)
    print('largest killable x by b:', best)
