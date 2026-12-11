"""structure.py (check B, Section 4 of dirk/order18_30/NOTES.md) [M]. Own code (endmod.py).

For random type-O ends over F_P in general position (orders 2,3,4,5,5,6,6,7,7,8,8 at the stages 2..12):
 - U_k(m) = polynomials f in T_k (f(0) = 0, deg <= k) killed by R_k(m) = rows on the stages 2..m orthogonal to F_k;
   dim U_6(m) for m = 10..13, and whether U_7(12) = Q_1(v0) = <v0, t v0, J v0>, U_8(12) = Q_2(v0) =
   <v0, t v0, t^2 v0, J v0, t J v0, J^2 v0>, U_9(12) = T_9, where U_6(12) = <v0>;
 - the v0 model: nodes y for which a nonzero f in T_9^* has f(Jw) = 0 and f(tw) = y f(w) for all w in Q_2(v0);
 - stage 13: all pairs (a_13, c_13) for which "order >= 9" is solvable, and those for which the words still span;
   for accepted stages 13, the same for stage 14;
 - one accepted chain continued to 20 stages (orders >= 9), with d_1..d_9 recomputed from scratch.
Explicit control (mode 'explicit'): all a_ii = 0, orders 1,2,3,4,4,5,5,6,6,7,7 at 2..12, then >= 8: how far do ends get.
Usage: python3 structure.py P SEED0 NSEEDS TLIMIT_PER_END mode(dirk|explicit) OUTJSON
"""
import sys, os, json, random, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from endmod import *

def Fbasis(e, k, m):
    """rows: a basis of F_k restricted to the stages 1..m (echelon form)"""
    P = e.F.P; inv = e.F.inv
    Ej = np.concatenate([e.E[l][:, :m] for l in range(k + 1)], axis=0)
    Pj = np.concatenate([e.W.poly[l] for l in range(k + 1)], axis=0)
    Kp = kernel(Pj.T, P, inv)
    X = np.round(Ej.T.astype(float) @ Kp.astype(float)).astype(np.int64) % P
    R, piv = rref(X.T, P, inv)
    return R, piv

def Rrows(e, k, m):
    """basis (rows, length m, zero at stage 1) of the rows on the stages 2..m orthogonal to F_k"""
    P = e.F.P; inv = e.F.inv
    Fb, _ = Fbasis(e, k, m)
    if Fb.shape[0] == 0:
        Kr = np.eye(m - 1, dtype=np.int64)
    else:
        Kr = kernel(Fb[:, 1:m], P, inv)
    R = np.zeros((Kr.shape[1], m), dtype=np.int64); R[:, 1:] = Kr.T
    return R

def Uspace(e, k, m):
    """U_k(m): basis (columns) of the f in T_k (coefficients of t^1..t^k) killed by R_k(m)"""
    P = e.F.P; inv = e.F.inv
    R = Rrows(e, k, m)
    V = np.array([[pow(int(e.c[i]), l, P) for l in range(1, k + 1)] for i in range(m)], dtype=np.int64)
    Act = (R @ V) % P
    if Act.shape[0] == 0: return np.eye(k, dtype=np.int64)
    return kernel(Act, P, inv)

def J(w, P, inv):
    """w: coefficients of t^1..t^K (index 0 = t^1); returns coefficients of J w, length K+1"""
    out = np.zeros(len(w) + 1, dtype=np.int64)
    for i in range(len(w)): out[i + 1] = w[i] * inv[(i + 2) % P] % P
    return out
def T(w):
    out = np.zeros(len(w) + 1, dtype=np.int64); out[1:] = w; return out
def pad(w, K): o = np.zeros(K, dtype=np.int64); o[:len(w)] = w; return o

def span_eq(B1, B2, P, inv):
    """B1, B2: lists of vectors (same length): equal spans?"""
    r1 = rank(np.array(B1) % P, P, inv); r2 = rank(np.array(B2) % P, P, inv); r12 = rank(np.array(list(B1) + list(B2)) % P, P, inv)
    return r1 == r2 == r12, r1, r2

def model_nodes(Q2, P, inv):
    """Q2: basis of Q_2(v0) as vectors of length 9 (t^1..t^9, degree <= 8). Nodes y with a nonzero f."""
    out = {}
    for y in range(P):
        rows = []
        for w in Q2:
            w8 = w[:8]
            rows.append(pad(J(w8, P, inv), 9)); rows.append((pad(T(w8), 9) - y * pad(w8, 9)) % P)
        M = np.array(rows) % P
        nul = 9 - rank(M, P, inv)
        if nul > 0: out[y] = nul
    return out

def all_pairs(e, target, rng, diag0=False, keep=None):
    """for every pair (a, y): solvable? spans (for one random solution)? returns lists and the extensions"""
    F = e.F; P = F.P
    Kt = e.kernel_j(target)
    kz = []
    for (k, g) in (keep or []):
        z = keep_vector(e, k, g)
        if z is None: return [], []
        kz.append((k, z))
    solv = []; acc = []
    for ka in range(P):
        if diag0 and ka: continue
        for y in range(P):
            fm = e.forms(ka, y)
            G = np.round(np.concatenate(fm[:target + 1]).T.astype(float) @ Kt.astype(float)).astype(np.int64) % P
            for (k, z) in kz:
                h = np.round(np.concatenate(fm[:k + 1]).T.astype(float) @ z.astype(float)).astype(np.int64) % P
                G = np.concatenate([G, h[:, None]], axis=1)
            u, dim = solve_affine(G, P, F.inv, rng)
            if u is None: continue
            solv.append((ka, y, dim))
            e2 = e.copy(); e2.add_stage(ka, y, u)
            if e2.spans() == e2.n: acc.append((ka, y, dim, e2))
    return solv, acc

def analyze12(e, rng, log):
    P = e.F.P; inv = e.F.inv
    res = {}
    res['dimU6'] = {m: int(Uspace(e, 6, m).shape[1]) for m in (10, 11, 12)}
    U6 = Uspace(e, 6, 12)
    res['dimU7_12'] = int(Uspace(e, 7, 12).shape[1]); res['dimU8_12'] = int(Uspace(e, 8, 12).shape[1]); res['dimU9_12'] = int(Uspace(e, 9, 12).shape[1])
    U11 = Uspace(e, 6, 11)
    res['U6_11_eq_U6_12'] = bool(span_eq(list(U11.T), list(U6.T), P, inv)[0]) if U11.shape[1] and U6.shape[1] else None
    if U6.shape[1] == 1:
        v0 = U6[:, 0]
        Q1 = [pad(v0, 7), pad(T(v0), 7), pad(J(v0, P, inv), 7)]
        Jv = J(v0, P, inv); Tv = T(v0)
        Q2 = [pad(v0, 8), pad(Tv, 8), pad(T(Tv), 8), pad(Jv, 8), pad(T(Jv), 8), pad(J(Jv, P, inv), 8)]
        U7 = Uspace(e, 7, 12); U8 = Uspace(e, 8, 12)
        res['U7_eq_Q1'], res['dimQ1'], _ = [bool(x) if i == 0 else int(x) for i, x in enumerate(span_eq(Q1, list(U7.T), P, inv))]
        res['U8_eq_Q2'], res['dimQ2'], _ = [bool(x) if i == 0 else int(x) for i, x in enumerate(span_eq(Q2, list(U8.T), P, inv))]
        res['v0'] = v0.tolist()
        res['model_nodes'] = {int(k): int(v) for k, v in model_nodes([pad(w, 9) for w in Q2], P, inv).items()}
        # negative control of the model: the same with a random v (not from the end)
        vr = np.array([rng.randrange(P) for _ in range(6)], dtype=np.int64)
        Jr = J(vr, P, inv); Tr = T(vr)
        Q2r = [pad(vr, 9), pad(Tr, 9), pad(T(Tr), 9), pad(Jr, 9), pad(T(Jr), 9), pad(J(Jr, P, inv), 9)]
        res['model_nodes_random_v'] = {int(k): int(v) for k, v in model_nodes(Q2r, P, inv).items()}
    return res


def faithful(e, k, m):
    """R_k(m) acts injectively on T_k (no nonzero row combination acts as 0)"""
    P = e.F.P; inv = e.F.inv
    R = Rrows(e, k, m)
    if R.shape[0] == 0: return True
    V = np.array([[pow(int(e.c[i]), l, P) for l in range(1, k + 1)] for i in range(m)], dtype=np.int64)
    return rank((R @ V) % P, P, inv) == R.shape[0]

def extend_dfs(e, target, ntarget, rng, budget, filt=None, diag0=False, keep_fn=None):
    """depth-first search over all accepted pairs (one random solution each); returns (deepest end, nodes used)"""
    best = [e]; used = [0]
    def rec(cur):
        if cur.n > best[0].n: best[0] = cur
        if cur.n >= ntarget or used[0] >= budget: return cur.n >= ntarget
        used[0] += 1
        _, acc = all_pairs(cur, target, rng, diag0=diag0, keep=(keep_fn(cur) if keep_fn else None))
        rng.shuffle(acc)
        for (a, y, d, nxt) in acc:
            if filt is not None and not filt(nxt): continue
            if rec(nxt): return True
            if used[0] >= budget: return False
        return False
    rec(e)
    return best[0], used[0]

def chain_info(cur, explicit):
    pv = dims_from_scratch(cur)
    K = 8 if explicit else 9
    return {'reached': cur.n, 'd': {k: len(v) for k, v in pv.items()}, 'orders': stage_orders(pv, cur.n),
            'diag': [int(cur.A[i, i]) for i in range(cur.n)], 'c': cur.c.tolist(), 'A': cur.A.tolist(),
            'dimU_K-1': [int(Uspace(cur, K - 1, m).shape[1]) for m in range(12, cur.n + 1)],
            'dimU_K': [int(Uspace(cur, K, m).shape[1]) for m in range(12, cur.n + 1)]}

def truncate(e, m):
    d = {'P': e.F.P, 'A': e.A[:m, :m].tolist(), 'c': e.c[:m].tolist()}
    return load_end(d)

def main():
    """Usage: python3 structure.py P SEED0 NSEEDS TLIMIT mode(dirk|explicit) filter(0|1) OUTJSON
    Builds ends with 14 stages (orders head + two stages of order >= K; K = 9 DIRK, 8 explicit), by random
    depth-first search, optionally with the faithfulness filter on every prefix; then analyzes the 12- and
    13-stage truncations and searches (depth-first, all pairs, budget BUDGET nodes) for 20-stage extensions."""
    P, seed0, nseeds, tl, mode, usefilt, outfn = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6] == '1', sys.argv[7]
    explicit = (mode == 'explicit')
    if explicit: head = [1, 2, 3, 4, 4, 5, 5, 6, 6, 7, 7]; K = 8
    else: head = [2, 3, 4, 5, 5, 6, 6, 7, 7, 8, 8]; K = 9
    mK1 = 17 if explicit else 18
    def filt(x):
        m = x.n
        if m <= mK1 and not faithful(x, K - 1, m): return False
        if m <= 20 and not faithful(x, K, m): return False
        return True
    fl = filt if usefilt else None
    K9c = [0, 1, -44, 616, -4004, 14014, -28028, 32032, -19448, 4862]
    usev0 = os.environ.get('V0', '0') == '1'; usek9 = os.environ.get('K9', '0') == '1'
    def keep_fn(x):
        out = []
        if usev0 and x.n == 11 and not explicit:
            U = Uspace(x, 6, 11)
            if U.shape[1] == 1: out.append((6, [0] + U[:, 0].tolist() + [0] * (LMAX - 6)))
        if usek9 and x.n >= 12 and not explicit: out.append((9, K9c))
        return out
    budget = int(os.environ.get('BUDGET', '40'))
    for seed in range(seed0, seed0 + nseeds):
        rng = random.Random(1000 * seed + P)
        t0 = time.time()
        e14, deepest = build(P, head + [-K, -K], seed * 7919 + P, tl, diag0=explicit, filt=fl, keep_fn=keep_fn)
        rec = {'P': P, 'seed': seed, 'mode': mode, 'filter': usefilt, 'v0': usev0, 'K9': usek9, 'reached14': e14 is not None, 'tbuild': round(time.time() - t0, 1)}
        if e14 is None:
            rec['deepest_stage'] = deepest + 1
            with open(outfn, 'a') as f: f.write(json.dumps(rec) + '\n')
            print(json.dumps(rec)); sys.stdout.flush(); continue
        piv = dims_from_scratch(e14)
        rec['d14'] = {k: len(v) for k, v in piv.items()}; rec['orders14'] = stage_orders(piv, e14.n)
        rec['A14'] = e14.A.tolist(); rec['c14'] = e14.c.tolist()
        rec['diag14'] = [int(e14.A[i, i]) for i in range(14)]
        e12 = truncate(e14, 12); e13 = truncate(e14, 13)
        if not explicit:
            rec.update(analyze12(e12, rng, None))
            rec['dimU6_13'] = int(Uspace(e13, 6, 13).shape[1])
            rec['dimU_k_m'] = {k: [int(Uspace(e14, k, m).shape[1]) for m in range(8, 15)] for k in range(5, 10)}
        rec['actual_13_14'] = [(int(e14.A[12, 12]), int(e14.c[12])), (int(e14.A[13, 13]), int(e14.c[13]))]
        solv, acc = all_pairs(e12, K, rng, diag0=explicit, keep=keep_fn(e12))
        rec['st13_solvable'] = len(solv); rec['st13_accepted'] = [(a, y, d) for (a, y, d, _) in acc]
        solv14, acc14 = all_pairs(e13, K, rng, diag0=explicit, keep=keep_fn(e13))
        if usek9:   # control: the same stage 14 without K9
            s0, a0 = all_pairs(e13, K, rng, diag0=explicit, keep=None)
            rec['st14_accepted_withoutK9'] = [(a, y, d) for (a, y, d, _) in a0]
        rec['st14_solvable'] = len(solv14); rec['st14_accepted'] = [(a, y, d) for (a, y, d, _) in acc14]
        for name, ff in (('chain20', None), ('chain20_faithful', filt)):
            t1 = time.time()
            if ff is not None and not ff(e14):
                rec[name] = {'reached': 14, 'note': 'the 14-stage end fails the filter'}; continue
            cur, used = extend_dfs(e14, K, 20, rng, budget, filt=ff, diag0=explicit, keep_fn=keep_fn)
            rec[name] = chain_info(cur, explicit); rec[name]['nodes'] = used; rec[name]['time'] = round(time.time() - t1, 1)
        rec['ttotal'] = round(time.time() - t0, 1)
        with open(outfn, 'a') as f: f.write(json.dumps(rec) + '\n')
        short = {k: v for k, v in rec.items() if k not in ('A14', 'c14')}
        for nm in ('chain20', 'chain20_faithful'):
            if nm in short: short[nm] = {k: v for k, v in short[nm].items() if k not in ('A', 'c')}
        print(json.dumps(short)); sys.stdout.flush()

if __name__ == '__main__':
    main()
