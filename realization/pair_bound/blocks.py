"""Per-level event sequences and exact blocks of a one-end system (game play) modulo P.

Input: a play JSON of the game code (keys k, P, NU, orders; e.g. ../constants_diag/res2/wm40.json,
../game_search/res/*.json). NU[s] = moments nu_s(t^i), i = 0..K, of the functional of the new row of stage s;
orders[s] = h_s = order of stage s (capped at K). Stage 0 (node 0, nu = ev_0) is the stage "o" of [S2]
(it kills the constants); it is excluded from the events, so U_j starts as T_j = {f in P_j : f(0) = 0}.

At level k (notation of ../superlinear/step_two/NOTES.md, Section 1, and ../growth13/NOTES.md, Section 0):
  U_j(s) = annihilator in P_j of {nu_r|P_j : r <= s, h_r >= j};  x = dim U_k, kappa = dim U_(k+1) - x - 1.
  stage s with h_s < k: invisible; h_s = k: alpha (free), new if it cuts U_k, else old;
  h_s = k+1: beta, h_s >= k+2: rho; new if it cuts U_k, down if it cuts U_(k+1) only, else nothing.
  X != 0 from the first old alpha or down stage on ([S2] 3(c)).
  block = maximal run without alpha and down stages; exact block = also without beta.
  length of a block = number of new stages in it.
Checks done for every level (fail fast): U_k(n) = 0 (admissibility), number of new stages = k,
L1 (exact block: q <= 2 kappa + 1, and <= 2 kappa while X = 0), Lemma 2 (kappa = 0 block: q <= 1),
(a) no new stage before the first alpha, kappa >= 0 while U_k != 0.
"""
import json
import sys


def levels_cut(NU, h, P, K):
    """cut[s][j] = True if stage s (h_s >= j) enlarges the span of functionals restricted to P_j."""
    n = len(h)
    cut = [[False] * (K + 1) for _ in range(n)]
    for j in range(K + 1):
        piv = {}  # pivot column -> reduced row (list of ints, length j+1), pivot entry 1
        for s in range(n):
            if h[s] < j:
                continue
            v = [int(a) % P for a in NU[s][:j + 1]]
            for c in range(j + 1):
                if v[c] and c in piv:
                    f = v[c]
                    r = piv[c]
                    for i in range(c, j + 1):
                        if r[i]:
                            v[i] = (v[i] - f * r[i]) % P
            nz = [c for c in range(j + 1) if v[c]]
            if nz:
                c0 = nz[0]
                inv = pow(v[c0], P - 2, P)
                v = [(a * inv) % P for a in v]
                # keep fully reduced: eliminate c0 from other rows
                for c, r in piv.items():
                    if r[c0]:
                        f = r[c0]
                        piv[c] = [(r[i] - f * v[i]) % P for i in range(j + 1)]
                piv[c0] = v
                cut[s][j] = True
    return cut


def level_events(cut, h, K, k, start=1):
    """Event list at level k (k+1 <= K). Returns dict with events, blocks, checks."""
    n = len(h)
    x = k          # dim U_k after stage 0 (T_k)
    u1 = k + 1     # dim U_(k+1)
    # stage 0 is assumed to cut every level (kills constants); verify
    for j in (k, k + 1):
        if not cut[0][j]:
            raise RuntimeError(f"stage 0 does not cut level {j}")
    ev = []
    X = 0
    seen_alpha = False
    for s in range(start, n):
        if h[s] < k:
            continue
        typ = 'A' if h[s] == k else ('B' if h[s] == k + 1 else 'r')
        ck = cut[s][k]
        ck1 = cut[s][k + 1] if h[s] >= k + 1 else False
        if typ == 'A':
            eff = '+' if ck else 'o'
            if ck:
                x -= 1
            else:
                X = 1
            seen_alpha = True
        else:
            if ck:
                if not ck1:
                    raise RuntimeError(f"stage {s} cuts U_{k} but not U_{k+1}")
                eff = '+'
                x -= 1
                u1 -= 1
            elif ck1:
                eff = 'd'
                u1 -= 1
                X = 1
            else:
                eff = '0'
        kap = u1 - x - 1
        if eff in '+d' and not seen_alpha:
            raise RuntimeError(f"level {k}: stage {s} acts before the first alpha")
        if x > 0 and kap < 0:
            raise RuntimeError(f"level {k}: kappa < 0 with U_k != 0 at stage {s}")
        ev.append((s, typ, eff, kap, X, x))
    if x != 0:
        raise RuntimeError(f"level {k}: U_k not killed (x = {x})")
    nnew = sum(1 for e in ev if e[2] == '+')
    if nnew != k:
        raise RuntimeError(f"level {k}: {nnew} new stages, expected {k}")
    # blocks
    exact, gen = [], []
    cur_e, cur_g = None, None

    def close(cur, lst):
        if cur is not None and cur['q'] > 0:
            lst.append(cur)

    for (s, typ, eff, kap, Xs, xs) in ev:
        sep_g = (typ == 'A') or (eff == 'd')
        sep_e = sep_g or (typ == 'B')
        if sep_g:
            close(cur_g, gen)
            cur_g = None
        if sep_e:
            close(cur_e, exact)
            cur_e = None
        if typ == 'A' or eff == 'd':
            continue
        if typ == 'B':
            # a beta belongs to the general block (it is not a separator there)
            if cur_g is None:
                cur_g = dict(start=s, kappa=kap, X=Xs, q=0, nb=0)
            if eff == '+':
                cur_g['q'] += 1
            cur_g['nb'] += 1
            continue
        # rho
        if cur_e is None:
            cur_e = dict(start=s, kappa=kap, X=Xs, q=0, stages=[])
        if cur_g is None:
            cur_g = dict(start=s, kappa=kap, X=Xs, q=0, nb=0)
        if eff == '+':
            cur_e['q'] += 1
            cur_e['stages'].append(s)
            cur_g['q'] += 1
    close(cur_e, exact)
    close(cur_g, gen)
    Xat = {e[0]: e[4] for e in ev}
    for b in exact:
        b['Xend'] = Xat[b['stages'][-1]]
    for b in exact:
        lim = 2 * b['kappa'] + (0 if b['X'] == 0 else 1)
        if b['q'] > lim:
            raise RuntimeError(f"level {k}: L1 violated {b}")
    for b in gen:
        if b['kappa'] == 0 and b['q'] > 1:
            raise RuntimeError(f"level {k}: Lemma 2 violated {b}")
    g = sum(1 for s in range(start, n) if h[s] == k)
    hh = sum(1 for s in range(start, n) if h[s] == k + 1)
    return dict(k=k, g=g, h=hh, events=ev, exact=exact, gen=gen,
                kmax=max(e[3] for e in ev))


def evstring(ev):
    out = []
    for (s, typ, eff, kap, Xs, xs) in ev:
        if eff == '0':
            continue
        out.append(f"{typ}{eff}")
    # compress runs
    res, prev, cnt = [], None, 0
    for t in out:
        if t == prev:
            cnt += 1
        else:
            if prev is not None:
                res.append(prev + (f"x{cnt}" if cnt > 1 else ""))
            prev, cnt = t, 1
    if prev is not None:
        res.append(prev + (f"x{cnt}" if cnt > 1 else ""))
    return " ".join(res)


def analyze(path, verbose=False):
    import fromsys
    d, K, A, c, eta = fromsys.load(path)
    cut, hc, final = fromsys.analyze_system(A, c, eta, K)
    h = [int(a) for a in d['orders']]
    if hc != h:
        raise RuntimeError("recomputed orders differ from stored orders")
    if any(final):
        raise RuntimeError("not admissible at K")
    cut = [[bool(v) for v in row] for row in cut]
    d['_nodes'] = [int(v) for v in c]
    if 'NU' in d:   # cross-check with the stored functionals
        cut2 = levels_cut(d['NU'], h, int(d['P']), K)
        if cut2 != cut:
            raise RuntimeError("cut levels from NU differ from those of (A, C, eta)")
    out = []
    for k in range(2, K - 1):
        r = level_events(cut, h, K, k)
        out.append(r)
    return d, out


def main():
    path = sys.argv[1]
    verbose = len(sys.argv) > 2
    d, res = analyze(path, verbose)
    print(f"# {path}: K = {d['k']}, stages = {len(d['orders'])}")
    print("# k g h kmax | exact blocks (kappa:q, * = X!=0) | longest exact q/(2kappa) for kappa>=2")
    for r in res:
        bl = " ".join(f"{b['kappa']}:{b['q']}{'*' if b['X'] else ''}" for b in r['exact'])
        print(f"{r['k']:3d} {r['g']:2d} {r['h']:2d} {r['kmax']:2d} | {bl}")
        if verbose:
            print("     ", evstring(r['events']))


if __name__ == '__main__':
    main()
