# h1_lemI.py: test of Lemma I (NOTES.md Section 4) modulo a prime.
#   W = U_j, W1 = Q_1(W) = W + JW + tW (dim x + b).  For a node c:
#   L_c = {l in W1*: l(Jw) = 0, l((t-c)w) = 0 for w in W}                       (level 1 of the closure)
#   N_c = {h in W1*: h((t-c)w) = 0 for w in W, h(J .) = l on W for some l in L_c}  (level 2)
#   Lemma I: if x >= 2b - 1, the restrictions to W of N_c (all c) are independent: sum_c dim N_c = rank of
#   all N_c restricted to W.  (Then the closure stops at level 2 and W cannot be killed.)
# Modes:
#   python3 -B h1_lemI.py play k q nplays seed           states of random distinct-node plays (checker B's generator)
#   python3 -B h1_lemI.py chains P k0 k1 nchmax          spaces of growth14/closure2.py (chains E_n(xi), xi in 0,3,7,11)
import sys, os, itertools, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from h1_relax import Game, coords, nullspace, closure, key

def NL(g, A, B):
    """returns (sum dim L_c, rank of all L_c, rank on W of all L_c, sum dim N_c, rank of all N_c, rank on W of all N_c,
    list of nodes with L_c != 0)"""
    q = g.q
    Bb = g.rref(B); n1 = len(Bb); x = len(A)
    Im = [coords(g, Bb, w) for w in A]; Jm = [coords(g, Bb, g.J(w)) for w in A]; Tm = [coords(g, Bb, g.tmx(w, 0)) for w in A]
    assert all(v is not None for v in Im + Jm + Tm)
    sumN = sumL = 0; allN = []; allL = []; nodes = []
    for c in range(q):
        rows = []
        for wi in range(x):
            rows.append([(Tm[wi][r] - c * Im[wi][r]) % q for r in range(n1)])
            rows.append([Jm[wi][r] for r in range(n1)])
        L = nullspace(g, rows, n1)
        if not L:
            continue
        nodes.append(c)
        m = len(L); rows = []
        for wi in range(x):
            rows.append([(Tm[wi][r] - c * Im[wi][r]) % q for r in range(n1)] + [0] * m)
            rows.append([Jm[wi][r] for r in range(n1)] + [(-sum(L[l][r] * Im[wi][r] for r in range(n1))) % q for l in range(m)])
        N = g.rref([v[:n1] for v in nullspace(g, rows, n1 + m)])
        sumL += len(L); allL += L; sumN += len(N); allN += N
    Rm = lambda F: [[sum(f[r] * Im[wi][r] for r in range(n1)) % q for wi in range(x)] for f in F]
    rk = lambda F: g.rank(F) if F else 0
    return sumL, rk(allL), rk(Rm(allL)), sumN, rk(allN), rk(Rm(allN)), nodes

def check(g, A, cnt, tag, verbose):
    B = g.rref(A + [g.J(w) for w in A] + [g.tmx(w, 0) for w in A])
    a, b = len(A), len(B) - len(A)
    if b < 2:
        return
    sL, rL, RL, sN, rN, RN, nodes = NL(g, A, B)
    holds = sN == RN
    cl = closure(g, A, B)[0] if a >= 2 * b - 1 else None
    t = (b, a >= 2 * b - 1, holds, None if cl is None else cl == a + b)
    cnt[t] = cnt.get(t, 0) + 1
    if a >= 2 * b - 1 and (not holds or cl == a + b):
        print("VIOLATION", tag, (a, b), "L:", sL, rL, RL, "N:", sN, rN, RN, "closure", cl, flush=True)
    elif verbose:
        print(tag, (a, b), "L:", sL, rL, RL, "N:", sN, rN, RN, "nodes", nodes, flush=True)

if __name__ == "__main__":
    mode = sys.argv[1]
    cnt = {}
    if mode == "play":
        from chk_search7 import random_play_states
        k, q, npl, seed = map(int, sys.argv[2:6])
        rng = random.Random(seed); g = Game(k, q, check_closure=False)
        done = set()
        for p in range(npl):
            for s, U in enumerate(random_play_states(k, q, rng), 1):
                for j in range(k - 1):
                    A = U[j]
                    if not A or (j, key(A, [])) in done:
                        continue
                    done.add((j, key(A, [])))
                    check(g, A, cnt, "play %d s %d j %d" % (p, s, j), False)
    elif mode == "chains":
        P = int(sys.argv[2]); k0, k1, nchmax = map(int, sys.argv[3:6])
        here = os.path.dirname(os.path.abspath(__file__))
        sys.path.insert(0, os.path.join(here, "..", "growth14"))
        saved = sys.argv; sys.argv = ["closure.py", str(P)]
        import closure as C
        import closure2 as C2
        sys.argv = saved
        seen = set()
        for k in range(k0, k1 + 1):
            D = k + 1
            g = Game(k + 3, P, check_closure=False)
            conv = lambda v: [0] + list(v) + [0] * (g.k - len(v))
            for nch in range(1, nchmax + 1):
                for xis in itertools.combinations((0, 3, 7, 11), nch):
                    for js in itertools.product(range(-2, 4), repeat=nch):
                        if any(xi == 0 and j0 >= 0 for xi, j0 in zip(xis, js)):
                            continue
                        for Ls in itertools.product(range(0, 4), repeat=nch):
                            ch = list(zip(xis, js, Ls))
                            W, W1 = C2.config(k, ch, D)
                            if not W or C.has_monomial(W, D):
                                continue
                            A = g.rref([conv(w) for w in W])
                            kk = key(A, [])
                            if kk in seen:
                                continue
                            seen.add(kk)
                            check(g, A, cnt, "k %d chains %s" % (k, ch), False)
    print("key (b, x >= 2b-1, Lemma I holds, killable [only computed if x >= 2b-1]): count")
    for t in sorted(cnt, key=str):
        print(t, cnt[t])
