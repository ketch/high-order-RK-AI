"""closure3.py: second family for the closure test of closure.py, b = 3.  W0 = kernel in V_k of one or two chains (closure2.py),
W = W0 cut by one more functional h (E_n(xi') for n in -2..3, xi' in {0,2,5,13}, or a random functional), and W1 = Q_1(W0) when
dim Q_1(W0) - dim W = 3, otherwise W1 = Q_1(W) + (as many elements of Q_1(W0) as needed); only b = 3 is kept.
A configuration counts as killable only if it is killable modulo both primes P1, P2 (closure.py found artifacts modulo single primes).
python3 -B closure3.py P1 P2 k0 k1 xmin"""
import sys, itertools, random, importlib
P1, P2, k0, k1, xmin = map(int, sys.argv[1:6])
def load(P):
    sys.argv = ['x', str(P)]
    import closure as C, closure2 as C2
    C = importlib.reload(C); C2 = importlib.reload(C2); return C, C2
mods = {P: load(P) for P in (P1, P2)}
def span_add(C, B, vs):
    out = list(B)
    for v in vs:
        if C.rank(out + [v]) > C.rank(out) if out else any(v): out.append(v)
    return out
def run(P, k, chains, h):
    C, C2 = mods[P]; D = k + 2
    W0, _ = C2.config(k, chains, D)
    hv = C2.E(h[0], h[1], D) if h[0] != 'rand' else [random.Random(h[1] * 1000 + k).randrange(P) for _ in range(D)]
    W = [w for w in C.nullspace([[sum(a * b for a, b in zip(hv, w)) % P for w in W0]], len(W0))] if W0 else []
    W = [[sum(c * w[i] for c, w in zip(v, W0)) % P for i in range(D)] for v in W]
    if not W or C.has_monomial(W, D): return None
    Q0 = span_add(C, [], W0 + [C.Jop(w, D) for w in W0] + [C.Top(w, D) for w in W0])
    QW = span_add(C, [], W + [C.Jop(w, D) for w in W] + [C.Top(w, D) for w in W])
    x = len(W); W1 = list(QW)
    for v in Q0:
        if len(W1) >= x + 3: break
        W1 = span_add(C, W1, [v])
    if len(W1) != x + 3: return None
    return x, C.closure_dim(W, W1, D, list(range(P)))
if __name__ == '__main__':
    best = 0
    for k in range(k0, k1 + 1):
        for nch in (1, 2):
            for xis in itertools.combinations((0, 3, 7), nch):
                for js in itertools.product(range(-2, 3), repeat=nch):
                    if any(xi == 0 and j0 >= 0 for xi, j0 in zip(xis, js)): continue
                    for Ls in itertools.product(range(0, 4), repeat=nch):
                        chains = list(zip(xis, js, Ls))
                        if k - sum(Ls) - nch - 1 < xmin: continue
                        for h in [(n, xi) for n in range(-2, 4) for xi in (0, 2, 5, 13) if not (xi == 0 and n >= 0)] + [('rand', 1), ('rand', 2)]:
                            r1 = run(P1, k, chains, h)
                            if r1 is None or r1[0] < xmin: continue
                            kill1 = r1[1] == r1[0] + 3
                            kill2 = False
                            if kill1:
                                r2 = run(P2, k, chains, h); kill2 = r2 is not None and r2[1] == r2[0] + 3
                            if kill1 and kill2: best = max(best, r1[0])
                            print(k, chains, h, 'x=%d closure=%d' % r1, 'KILLABLE(both)' if kill1 and kill2 else ('killable mod P1 only' if kill1 else ''), flush=True)
    print('largest x killable modulo both primes (b = 3):', best)
