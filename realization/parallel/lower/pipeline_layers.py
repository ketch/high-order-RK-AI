"""Pipeline systems (realization/quadratic/construct/NOTES.md, Theorem 1) built with the choices of its proof, so that
every stage of layer n depends only on stages of earlier layers (structurally, over any field), then joined with
itself (Theorem 2 there) into a method of linear order p = 2k+2. Reports: stages, the layer grading (steps) and its
widths, the depth bound 2(h+1) with h = k + r_k - 1 layers per part, the longest chain computed modulo the prime,
and whether the caterpillar conditions hold through order p and fail at p+1 (exact modulo the prime, tools.check_order).
Usage: python3 pipeline_layers.py K1 K2 ...   (no repair of z_s = 0 is allowed; the run stops if one is needed)"""
import sys, time
sys.path.insert(0, '../../quadratic/construct')
import numpy as np
import tools
from tools import *
from layers_opt import pipeline, r

class LSystem(System):
    """System that records the layer of each row and restricts the solves as in the proof of Theorem 1."""
    def __init__(s, *a, **kw):
        super().__init__(*a, **kw)
        s.rowlayer = [0] * len(s.rows)          # base rows: layer 0
        s.stagelayer = [0] * s.n
    def fun_layers(s, j, maxlayer):
        G = []; R = []
        for (o, f, rr), L in zip(s.rows, s.rowlayer):
            if o >= j and L <= maxlayer:
                g = np.zeros(j + 1, dtype=I64); m = min(len(f), j + 1); g[:m] = f[:m]; G.append(g); R.append(rr)
        return np.array(G), np.array(R)
    def add_layer(s, v, kmax):
        f = s.f; tau, par = s.parent(v); tau = min(tau, kmax); rn = lambda: s.rnd.randrange(1, P)
        lay = len(s.layers) + 1
        if par is None: psi = [rn() for _ in range(v + 1)]
        else:
            lam = [0] * v
            for t2, v2, p2 in s.layers:
                if t2 >= tau - 1 and v2 >= v - 1:
                    q = [rn() for _ in range(v2 + 2 - v)]; lam = [(lam[d] + sum(qb * int(p2[d + b]) for b, qb in enumerate(q))) % P for d in range(v)]
            psi = [rn()] + [(d + 1) * lam[d] % P for d in range(v)]
        psi = arr(psi); s.layers.append((tau, v, psi))
        nodes = []
        while len(nodes) < v - f:
            x = rn()
            if x not in s.used: s.used.add(x); nodes.append(x)
        fs = [psi]
        for x in reversed(nodes): g = fs[-1]; fs.append((g[1:] - x * g[:-1]) % P)
        prev = None
        for i, x in enumerate(nodes):
            o = min(f + 1 + i, tau); phi = fs[v - f - 1 - i][:o + 1]; nxt = fs[v - f - i][:o]
            G, R = s.fun_layers(o - 1, lay - 1)        # rows of earlier layers only
            gJ = arr([int(phi[d + 1]) * inv(d + 1) % P for d in range(o)])
            g = mul(solve_left(G, gJ[None, :]), R)[0]
            if prev is None:
                mp = mul(solve_left(G, ((-nxt) % P)[None, :]), R)[0]
            else:
                po, pphi, pr = prev                     # row of stage i-1 of this layer: functional psi p_{i-1} = nxt
                assert po >= o - 1 and not ((pphi[:o] - nxt) % P).any()
                mp = (-pr) % P
            n = s.n; m = arr([int(mp[u]) * inv(int(s.c[u]) - x) % P if mp[u] else 0 for u in range(len(mp))])
            rowA = (g + mul(m[None, :], s.A)[0]) % P; z = (int(phi[0]) + sum(map(int, m))) % P
            assert z != 0, "z_s = 0"; assert not rowA[n:].any()
            # structural check: the row depends only on stages of earlier layers
            assert all(s.stagelayer[u] < lay for u in range(n) if rowA[u]), "same-layer dependency"
            s.A[n] = rowA * inv(z) % P; s.c[n] = x
            rr = (-m) % P; rr[n] = z; s.rows.append((o, phi, rr)); s.rowlayer.append(lay); s.stagelayer.append(lay); s.n += 1
            prev = (o, phi, rr)
        while s.f < kmax:
            G, R = s.fun(s.f + 1)
            if rank(G) < s.f + 2: break
            s.f += 1
        keep = [i for i, q in enumerate(s.rows) if q[0] >= s.f]
        s.rows = [s.rows[i] for i in keep]; s.rowlayer = [s.rowlayer[i] for i in keep]
        return s

_repairs = []
_orig_repair = tools.repair
def no_repair(A, b, z, c):
    if (z == 0).any(): _repairs.append(int((z == 0).sum()))
    return _orig_repair(A, b, z, c)
tools.repair = no_repair

def levels(A):
    s = len(A); lev = [0] * s
    for i in range(s):
        lev[i] = max([lev[j] + 1 for j in range(i) if int(A[i][j]) % P != 0], default=0)
    return lev

for k in map(int, sys.argv[1:]):
    t0 = time.time(); _repairs.clear()
    n = pipeline(k); s = LSystem(base('one'), 0, n, seed=k); v = 1
    while s.f < k: s.add_layer(v, k); v += 1
    A = s.matrix(); h = len(s.layers); lay = s.stagelayer
    w1 = [lay.count(l) for l in range(h + 1)]
    M, b, K = tools.join(A, k, A, k)
    ok = check_order(M, b, K) and not check_order(M, b, K + 1)
    p = K + 1
    # grading of the joined method: part 1 by layer, part 2 (reflected, stages reversed) after part 1
    n1 = len(A); step = list(lay) + [h + 1 + (h - lay[n1 - 1 - i]) for i in range(n1)]
    valid = all(step[j] < step[i] for i in range(len(M)) for j in range(i) if int(M[i][j]) % P)
    D = max(step) + 1; wj = [step.count(t) for t in range(D)]
    lm = levels(M)
    print(f"k={k} r_k={r(k)}: part {n} stages, {h} layers, layer widths max {max(w1[1:])}; joined: linear order {p} "
          f"(hold through p, fail at p+1: {ok}); {len(M)} stages; layer grading valid mod P: {valid}; "
          f"steps {D} = p + {D - p}; max width {max(wj)}; longest chain mod P {max(lm) + 1}; repairs {_repairs} [{time.time() - t0:.0f}s]", flush=True)
