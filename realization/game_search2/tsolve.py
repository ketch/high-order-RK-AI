"""Template solver: rebuild the play of a record finish end in the modular game, with lookahead moves.

usage: python tsolve.py play.json k nstages seed [out.json] [maxla]

play.json from play.py (orders h, node classes cls, dims u after each stage). Stage s of the template has
order h_s (capped at k), node class cls_s and useful levels [L_s, h_s] (from the record's dims u); it is added
as a single stage (or a chain for consecutive stages of a new class with orders H, H+1, ...) with the
restriction Lc = L_s (env.State.chain_space: the functional annihilates U_(Lc-1)). Node: earlier node for a
repeated class; otherwise the special node (unique root of the rank-drop locus) or a fresh random node.
A candidate is accepted only if the dims u_0..u_k after it equal the record's.

When no candidate fits at step i1, a lookahead (la.param_scan) is tried: for i0 = i1-1, ..., i1-maxla and the
node or the functional (on a line) of step i0 as a parameter lam, the obstruction delta(lam) of step i1 (rank of
its augmented constraint matrix at its node) is reconstructed as a rational function modulo P, and the steps
i0..i1-1 are replayed at the roots of its numerator. Depth-first, first success wins.
"""
import sys, json, time
import numpy as np
from env import State, P, verify
from la import apply_choice, rat_reconstruct, _eval_poly
from env2 import constraint_rows
from linalg import rank, det, matmul, pgcd, _pdiv, roots
from tplay import moves_from_template


def useful_levels(u_before, u_after):
    lv = [j for j in range(len(u_after)) if u_after[j] < u_before[j]]
    return lv


def build_moves(pl, k, n):
    mv, hh = moves_from_template(pl['h'], pl['cls'], n, k)
    us = [inf['u'][:k + 1] for inf in pl['info'] if 'u' in inf]
    out = []
    for (typ, c, m, H, stg) in mv:
        ub = us[stg[0] - 1]
        ua = us[stg[-1]]
        lv = useful_levels(us[stg[0] - 1], us[stg[0]])
        Lc = min(lv) if lv and m == 1 else 0
        out.append(dict(typ=typ, cls=c, m=m, H=H, stages=stg, Lc=Lc, target=list(ua)))
    return out


def node_of(S, mvd, nodes, kind, rng):
    if kind == 'rep':
        return nodes[mvd['cls']]
    if kind == 'spec':
        ys = S.special_nodes(mvd['m'], mvd['H'])
        return ys[0] if len(ys) == 1 else None
    return int(rng.integers(2, P))


def candidates(S, mvd, nodes, rng, nsamp=2):
    kinds = ['rep'] if mvd['typ'] == 'rep' else ['spec', 'fresh', 'fresh']
    m, H = mvd['m'], mvd['H']
    for kind in kinds:
        if kind == 'spec':
            ys = S.special_nodes(m, H)
        elif kind == 'rep':
            ys = [nodes[mvd['cls']]]
        else:
            ys = [int(rng.integers(2, P))]
        for y in ys:
            for Lc in sorted(set([mvd['Lc'], 0])):
                f = S.chain_space(y, m, H, Lc).shape[0]
                if f == 0:
                    continue
                for _ in range(nsamp):
                    ch = dict(kind=kind if not (kind == 'spec' and len(ys) > 1) else 'fixed', y=y, cls=mvd['cls'], m=m, H=H, Lc=Lc,
                              coef=[int(v) for v in rng.integers(1, P, size=f)],
                              coef1=[int(v) for v in rng.integers(1, P, size=f)])
                    if ch['kind'] == 'fixed':
                        ch['kind'] = 'fresh'          # a fixed value (one of several special roots)
                    T, yv = apply_choice(S, ch, nodes)
                    if T is not None and list(T.dims()) == mvd['target']:
                        yield T, yv, ch


def obstruction_value(T, mvd, nodes, LRr, rng):
    """det of the projected augmented constraint matrix of move mvd at its node (special: unique root)."""
    m, H, Lc = mvd['m'], mvd['H'], mvd['Lc']
    if mvd['typ'] == 'rep':
        y = nodes[mvd['cls']]
    else:
        ys = T.special_nodes(m, H)
        if len(ys) != 1:
            return None, LRr
        y = ys[0]
    X = constraint_rows(T, y, m, H, Lc if m == 1 else 0, False)
    if X.shape[0] == 0:
        return None, LRr
    if LRr is None:
        r = rank(X.copy())
        LRr = (rng.integers(0, P, size=(r, X.shape[0])).astype(np.int64),
               rng.integers(0, P, size=(X.shape[1], r)).astype(np.int64))
    Lm, Rm = LRr
    if Lm.shape[1] != X.shape[0] or Lm.shape[0] == 0:
        return None, LRr
    return det(matmul(matmul(Lm, X), Rm)), LRr


def scan(states, nodes_l, choices, i0, param, mvd, rng, deg):
    LRr = None
    xs, ys = [], []
    tries = 0
    while len(xs) < 2 * deg + 4 and tries < 6 * deg + 40:
        tries += 1
        lam = int(rng.integers(2, P))
        S, nodes = states[i0], dict(nodes_l[i0])
        ok = True
        for i in range(i0, len(choices)):
            T, y = apply_choice(S, choices[i], nodes, lam if i == i0 else None, param if i == i0 else None)
            if T is None:
                ok = False; break
            nodes[choices[i]['cls']] = y
            S = T
        if not ok:
            continue
        v, LRr = obstruction_value(S, mvd, nodes, LRr, rng)
        if v is None:
            continue
        xs.append(lam); ys.append(v)
        if len(xs) == 8 and all(y == 0 for y in ys):
            return None, []
    if len(xs) < 2 * deg + 4:
        return None, []
    rr = rat_reconstruct(xs[:-2], ys[:-2], deg, deg)
    if rr is None:
        return None, []
    n, d = rr
    for x, y in zip(xs[-2:], ys[-2:]):
        if (y * _eval_poly(d, x) - _eval_poly(n, x)) % P:
            return "deg", []
    g = pgcd(n, d)
    if g.shape[0] > 1:
        n = _pdiv(n, g); d = _pdiv(d, g)
    return (n.shape[0] - 1, d.shape[0] - 1), roots(n, rng)


class Solver:
    def __init__(self, mvs, k, rng, maxla=3, degs=(8, 16, 32), tmax=3000):
        self.mvs, self.k, self.rng, self.maxla, self.degs = mvs, k, rng, maxla, degs
        self.t0 = time.time(); self.tmax = tmax
        self.best = 0

    def run(self, S0, nodes0):
        return self.dfs([S0], [dict(nodes0)], [])

    def dfs(self, states, nodes_l, choices):
        i1 = len(choices)
        if time.time() - self.t0 > self.tmax:
            return None
        if i1 == len(self.mvs):
            return states, choices
        if i1 > self.best:
            self.best = i1
            print(f"  reached step {i1} ({time.time()-self.t0:.0f}s)", flush=True)
        mvd = self.mvs[i1]
        S, nodes = states[-1], nodes_l[-1]
        tried = 0
        for T, y, ch in candidates(S, mvd, nodes, self.rng):
            tried += 1
            nd = dict(nodes); nd[mvd['cls']] = y
            r = self.dfs(states + [T], nodes_l + [nd], choices + [ch])
            if r is not None:
                return r
            if tried >= 2:
                break
        if tried:
            return None
        # lookahead
        print(f"  step {i1} {(mvd['typ'], mvd['m'], mvd['H'], mvd['Lc'])}: no direct move; lookahead", flush=True)
        for i0 in range(i1 - 1, max(-1, i1 - 1 - self.maxla), -1):
            for param in ('node', 'func'):
                ch0 = choices[i0]
                if param == 'node' and ch0['kind'] != 'fresh':
                    continue
                if param == 'func' and len(ch0['coef']) < 2:
                    continue
                res = None
                for deg in self.degs:
                    res, rts = scan(states, nodes_l, choices, i0, param, mvd, self.rng, deg)
                    if res != "deg":
                        break
                print(f"    param {param} at step {i0}: {res}, {len(rts)} roots", flush=True)
                for lam in rts:
                    S2, nodes2 = states[i0], dict(nodes_l[i0])
                    st2, nl2, ch2 = list(states[:i0 + 1]), list(nodes_l[:i0 + 1]), list(choices[:i0])
                    ok = True
                    for i in range(i0, i1):
                        ch = dict(choices[i])
                        if i == i0:
                            if param == 'node':
                                ch['kind'] = 'fresh'; ch['y'] = lam
                            else:
                                ch['coef'] = [int(v) for v in (np.array(ch['coef']) + lam * np.array(ch['coef1'])) % P]
                        T, y = apply_choice(S2, ch, nodes2)
                        if T is None or list(T.dims()) != self.mvs[i]['target']:
                            ok = False; break
                        if ch['kind'] == 'spec':
                            ch = dict(ch); ch['kind'] = 'spec'
                        nodes2 = dict(nodes2); nodes2[ch['cls']] = y
                        S2 = T; st2.append(T); nl2.append(nodes2); ch2.append(ch)
                    if not ok:
                        continue
                    r = self.dfs(st2, nl2, ch2) if any(True for _ in [0]) else None
                    if r is not None:
                        return r
        return None


def main():
    a = sys.argv
    pl = json.load(open(a[1]))
    k, n, seed = int(a[2]), int(a[3]), int(a[4])
    out = a[5] if len(a) > 5 and a[5] != '-' else None
    maxla = int(a[6]) if len(a) > 6 else 3
    rng = np.random.default_rng(seed)
    mvs = build_moves(pl, k, n)
    print(f"template {a[1]} k={k} stages={n}")
    for i, mvd in enumerate(mvs):
        print(f"  move {i}: {mvd['typ']} cls {mvd['cls']} m={mvd['m']} H={mvd['H']} Lc={mvd['Lc']} stages {mvd['stages']} target {mvd['target']}")
    S0 = State(k, rng)
    sol = Solver(mvs, k, rng, maxla=maxla).run(S0, {pl['cls'][0]: 0})
    if sol is None:
        print("no solution", flush=True)
        return
    states, choices = sol
    T = states[-1]
    dimE, adm, aeta = verify(T)
    print(f"SOLVED k {k} stages {T.n} done {T.done()} verify dimE {dimE} admissible {adm} Aeta=Ceta {aeta}")
    print("d", T.d()); print("orders", T.h)
    print("moves", [(c['kind'], c['m'], c['H'], c['Lc']) for c in choices])
    if out:
        json.dump({"k": k, "stages": T.n, "d": T.d(), "orders": T.h, "nodes": [int(x) for x in T.c],
                   "log": [list(x) for x in T.log], "choices": choices, "args": a[1:],
                   "verify": [int(dimE), bool(adm), bool(aeta)],
                   "NU": T.NU.tolist(), "A": T.A.tolist(), "eta": T.eta.tolist(), "P": P}, open(out, "w"))


if __name__ == "__main__":
    main()
