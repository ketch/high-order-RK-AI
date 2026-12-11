"""Sample transitions of the distinct-node U-game over F_q (engine.py).

usage: python3 sample.py k q mode n seed out.npz
  mode 'rand': n random plays (random legal moves; the policy parameters vary from play to play:
               preference for special nodes, for high or low orders, for extending a stage to its highest order)
  mode 'beam': n beam searches of width 16 (key: cost so far, then sum of u), all generated children recorded
For every transition (state S -> S') the record holds
  u (k+1), Dmax, Dmin, Dminu, nspec (k+1 each, index H = 1..k; see below), H, L, s, spec, ext, and the same for S'.
  (blocks: u, Dmax, Dmin, Dminu, nspec, v, vv; v[j] = dim Delta(U_j), vv[j] = dim Delta(Delta(U_j)),
   Delta(U) = {g in P_(j-1) : g, Jg and tg in U})
  Dmax[H]  = max over x != 0 of dim W_x(H)   (generic value)
  Dmin[H]  = min over x != 0 of dim W_x(H)   (all x in F_q^*)
  Dminu[H] = min over unused x != 0
  nspec[H] = number of unused x != 0 with dim W_x(H) < Dmax[H]
  s = u_H - dim W_x(H) at the node used (>= 1), spec = 1 if that node is special (dim W_x(H) < Dmax[H]),
  then the slack u_j - dim W_x(j) at the node used for j = 0..k, and flags (node special at level j), j = 0..k;
  ext = 1 if the stage could have been extended to a higher order but was not (non-maximal stage).
Plays end when U_k = 0. The d-sequence of each finished play is stored as well.
"""
import sys
import time
import numpy as np
from engine import State
from delta import dim_delta

k, q, mode, n, seed, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rng = np.random.default_rng(seed)


def inv_of(S):
    D = S.D()
    k = S.k
    unused = [x for x in range(1, S.q) if x not in S.used]
    Dmax = np.zeros(k + 1, np.int64); Dmin = np.zeros(k + 1, np.int64)
    Dminu = np.zeros(k + 1, np.int64); nsp = np.zeros(k + 1, np.int64)
    for H in range(1, k + 1):
        Dmax[H] = D[H, 1:].max(); Dmin[H] = D[H, 1:].min()
        Dminu[H] = D[H, unused].min() if unused else Dmax[H]
        nsp[H] = sum(1 for x in unused if D[H, x] < Dmax[H])
        # proved bounds (F2), (F3) of NOTES.md, fail fast
        um2 = S.u[H - 2] if H >= 2 else 0
        assert D[H, :].max() <= 2 * S.u[H - 1] - um2
        if S.u[H - 1] > 0:
            assert D[H, 1:].min() >= S.u[H - 1] + 1
        assert D[H, :].max() <= S.u[H]
    v = np.array([dim_delta(S, j, 1) for j in range(k + 1)], np.int64)
    vv = np.array([dim_delta(S, j, 2) for j in range(k + 1)], np.int64)
    for j in range(1, k + 1):        # (F5): U_{j-1} is inside Delta(U_j); generic T_x contains J Delta(U_{H-1})
        assert v[j] >= S.u[j - 1]
        if j >= 1 and S.u[j - 1] > 0:
            assert 2 * S.u[j - 1] - Dmax[j] >= v[j - 1]
    return np.concatenate([S.u, Dmax, Dmin, Dminu, nsp, v, vv])


def random_nu(S, x, H, L):
    A = S.annihilator(H, x, L)
    if A.shape[0] == 0:
        return None
    UH = S.basis(H)
    if not np.any((UH @ A.T) % S.q):
        return None
    while True:
        c = rng.integers(0, S.q, size=A.shape[0])
        nu = (c @ A) % S.q
        if np.any((UH @ nu) % S.q):
            return nu


def extend(S, x, H, nu, p_ext):
    """greedy random extension of a stage to higher orders; returns (top order, top functional, ext flag)."""
    q = S.q
    h, top = H, nu
    while h < S.k:
        # K = U_h cap ker(top); need nu1 on P_{h+1} killing W_x(h+1) and K, not killing U_h
        Uh = S.basis(h)
        vals = (Uh @ top) % q
        i = int(np.nonzero(vals)[0][0])
        Krows = [(Uh[a] - vals[a] * pow(int(vals[i]), q - 2, q) * Uh[i]) % q for a in range(Uh.shape[0]) if a != i]
        A = S.annihilator(h + 1, x, 0)
        if Krows:
            Km = np.array(Krows, dtype=np.int64)
            sub = (Km @ A.T) % q              # conditions on coefficients
            from engine import nullspace_mod
            N = nullspace_mod(sub.astype(np.int64), A.shape[0], q)
            A = (N @ A) % q
        if A.shape[0] == 0 or not np.any((Uh @ A.T) % q):
            return h, top, 0
        if rng.random() > p_ext:
            return h, top, 1
        while True:
            c = rng.integers(0, q, size=A.shape[0])
            nu1 = (c @ A) % q
            if np.any((Uh @ nu1) % q):
                break
        h, top = h + 1, nu1
    return h, top, 0


def legal_pairs(S):
    D = S.D()
    return [(x, H) for H in range(1, S.k + 1) for x in range(1, S.q)
            if x not in S.used and S.u[H] > D[H, x]]


def do_move(S, x, H, p_ext):
    """random L, random nu, random extension; returns (new state, record tail) or None."""
    Ls = list(range(H + 1))
    rng.shuffle(Ls)
    for L in Ls:
        nu = random_nu(S, x, H, L)
        if nu is not None:
            break
    else:
        return None
    D = S.D()
    h, top, ext = extend(S, x, H, nu, p_ext)
    s = int(S.u[h] - D[h, x]); spec = int(D[h, x] < D[h, 1:].max())
    T = S.copy()
    T_top[0] = top
    Lr = T.apply(x, h, top)
    for j in range(Lr, h + 1):          # every level that drops must have slack >= 1 at the node used
        assert S.u[j] - D[j, x] >= 1
    sl = S.u - D[:, x]                  # slack at the node used, all levels
    sp = (D[:, x] < D[:, 1:].max(axis=1)).astype(np.int64)
    return T, (h, Lr, s, spec, ext) + tuple(sl) + tuple(sp)


def first_state():
    S = State(k, q)
    nu = np.zeros(k + 1, np.int64); nu[0] = 1          # node 0, functional ev_0, order k (forced)
    S.apply(0, k, nu)
    S.check_closure()
    return S


recs, dseqs, plays = [], [], []
T_top = [None]
t0 = time.time()
if mode == 'rand':
    for play in range(n):
        p_spec = rng.choice([0.0, 0.3, 0.7, 0.95]); hexp = rng.choice([-2.0, 0.0, 1.0, 3.0]); p_ext = rng.choice([0.5, 0.9, 1.0])
        S = first_state()
        moves = [(0, k, [1] + [0] * k)]
        while S.u[k] > 0:
            P = legal_pairs(S)
            if not P:       # only when the nodes of F_q are used up (checked below)
                assert len(S.used) >= S.q - 2 * k, "no legal move although nodes remain"
                break
            D = S.D()
            sp = [(x, H) for x, H in P if D[H, x] < D[H, 1:].max()]
            pool = sp if (sp and rng.random() < p_spec) else P
            w = np.array([(H + 1.0) ** hexp for x, H in pool]); w /= w.sum()
            x, H = pool[rng.choice(len(pool), p=w)]
            r = do_move(S, x, H, p_ext)
            if r is None:
                continue
            T, tail = r
            moves.append((int(T.used[-1]), int(T.orders[-1]), [int(c) for c in T_top[0]]))
            T.check_closure()
            recs.append(np.concatenate([inv_of(S), np.array(tail), inv_of(T)]))
            S = T
        if S.u[k] == 0:
            dseqs.append(S.d())
            plays.append(moves)
elif mode == 'beam':
    B = 16
    for run in range(n):
        beam = [first_state()]
        best = None
        while beam:
            kids = []
            for S in beam:
                P = legal_pairs(S)
                D = S.D()
                by_H = {}
                for x, H in P:
                    by_H.setdefault(H, []).append(x)
                for H, xs in by_H.items():
                    sp = [x for x in xs if D[H, x] < D[H, 1:].max()]
                    gen = [x for x in xs if x not in sp]
                    cand = sp[:3] + ([gen[rng.integers(len(gen))]] if gen else [])
                    for x in cand:
                        for rep in range(2):
                            r = do_move(S, x, H, 1.0)
                            if r is None:
                                continue
                            T, tail = r
                            recs.append(np.concatenate([inv_of(S), np.array(tail), inv_of(T)]))
                            kids.append(T)
            done = [T for T in kids if T.u[k] == 0]
            for T in done:
                if best is None or T.d()[k] < best.d()[k]:
                    best = T
            kids = [T for T in kids if T.u[k] > 0 and (best is None or T.d()[k] < best.d()[k])]
            kids.sort(key=lambda T: (T.d()[k] + 0.5 * T.u.sum() / (k + 1) + 1e-6 * rng.random()))
            beam = kids[:B]
        dseqs.append(best.d())
        print('beam run', run, 'best d', best.d(), 'stages', len(best.orders), flush=True)
else:
    raise SystemExit('mode?')
R = np.array(recs, dtype=np.int64)
dl = max(len(d) for d in dseqs)
np.savez_compressed(out, R=R, d=np.array(dseqs), k=k, q=q, nb=7, ntail=5 + 2 * (k + 1))
print('k', k, 'q', q, mode, 'transitions', R.shape, 'time %.1f s' % (time.time() - t0))
ds = np.array(dseqs)
if plays:
    import json
    m = ds[:, -1].min()
    best = [pl for pl, dd in zip(plays, dseqs) if dd[-1] == m]
    json.dump({'k': k, 'q': q, 'd_k': int(m), 'plays': best[:50]}, open(out.replace('.npz', '_best.json'), 'w'))
    import os
    if os.environ.get('SAVE_ALL'):
        json.dump({'k': k, 'q': q, 'd_k': None, 'plays': plays}, open(out.replace('.npz', '_all.json'), 'w'))
    print('saved', min(len(best), 50), 'plays with d_k =', m, 'to', out.replace('.npz', '_best.json'))
print('min d_k over plays', ds[:, -1].min(), ' best d-sequence', ds[ds[:, -1].argmin()].tolist())
