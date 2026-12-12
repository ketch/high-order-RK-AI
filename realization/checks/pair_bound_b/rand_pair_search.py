"""rand_pair_search.py (check B of pair_bound): search for a chain pair that is rho-new at >= 2 common levels (a positive
control for the rank part of Lemma 2 / Corollary 3, and a test of how restrictive the author's plays are).

Builds random plays with the author's construction code (pair_bound/env.py, State.chain with m = 1, fresh random nodes,
generic functionals), choosing the order of each new stage at random among the feasible ones (policy 'rand') or with a
bias to low orders ('low'), so that more levels stay alive than in near-optimal or greedy plays.  After every stage, chain
pairs (env.State.chain(y, 2, H), fresh y and, with --special, the special nodes) of every order H are tried; for each the
levels at which both stages are new (cut U_j) are computed from the dimensions of U_j before and after each stage.
Two adjacent stages that are both new rho stages at level j lie in one exact block at level j (no separator between
them), so "rho-new at a common level" = "in one exact block" for the inserted pair.
Hits (>= MINLEV common rho levels) are completed by the greedy (highest feasible order first) and dumped as JSON for an
independent analysis by pair_data.py.

usage: python3 -B rand_pair_search.py K SEED NPLAYS OUTDIR [MINLEV=2] [policy=rand|low] [--special]
"""
import sys
import os
import json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../pair_bound'))
from env import State, P  # noqa: E402


def udims(S, K):
    return [S.U(j).shape[0] for j in range(K + 1)]


def cut_after(S0, S1, K):
    """levels j at which the last stage of S1 (S1 = S0 + one stage) cuts U_j"""
    d0, d1 = udims(S0, K), udims(S1, K)
    return [j for j in range(1, K + 1) if d1[j] < d0[j]]


def complete(S, rng):
    while not S.done():
        for H in range(S.k, 0, -1):
            T = S.chain(int(rng.integers(2, P)), 1, H)
            if T is not None:
                S = T
                break
        else:
            raise RuntimeError('stuck')
    return S


def dump(T, path, s1, s2, meta):
    d = dict(k=T.k, P=P, A=[[int(v) for v in row] for row in T.A], nodes=[int(v) % P for v in T.c],
             eta=[int(v) for v in T.eta], orders=[int(v) for v in T.h], NU=[[int(v) for v in row] for row in T.NU],
             inserted=[s1, s2], meta=meta)
    with open(path, 'x') as fh:
        json.dump(d, fh)


def main():
    K, seed, nplays, outdir = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    rest = [x for x in sys.argv[5:] if not x.startswith('--')]
    MINLEV = int(rest[0]) if rest else 2
    policy = rest[1] if len(rest) > 1 else 'rand'
    special = '--special' in sys.argv
    os.makedirs(outdir, exist_ok=True)
    rng = np.random.default_rng(seed)
    hist = {}
    hits = 0
    tried = 0
    s1_rho = 0
    for play in range(nplays):
        S = State(K, rng)
        steps = 0
        while not S.done() and steps < 20 * K * K:
            steps += 1
            # try chain pairs at this state
            for H in range(2, K):
                ys = [int(rng.integers(2, P))]
                if special:
                    try:
                        ys += [int(v) for v in S.special_nodes(2, H)]
                    except Exception:
                        pass
                for y in ys:
                    T = S.chain(y, 2, H)
                    if T is None:
                        continue
                    tried += 1
                    # rebuild the two intermediate states from T's stored data to get the cut levels of each stage
                    s1, s2 = T.n - 2, T.n - 1
                    A1 = S.copy()
                    h1, h2 = T.h[s1], T.h[s2]
                    if A1.add_stage(y, h1, T.NU[s1][:h1 + 1].copy(), extend=False) is None:
                        raise RuntimeError('replay of s1 failed')
                    c1 = cut_after(S, A1, K)
                    A2 = A1.copy()
                    if A2.add_stage(y, h2, T.NU[s2][:h2 + 1].copy(), extend=False) is None:
                        raise RuntimeError('replay of s2 failed')
                    c2 = cut_after(A1, A2, K)
                    r1 = [j for j in c1 if j <= h1 - 2]
                    r2 = [j for j in c2 if j <= h2 - 2]
                    if r1:
                        s1_rho += 1
                    common = sorted(set(r1) & set(r2))
                    hist[len(common)] = hist.get(len(common), 0) + 1
                    if len(common) >= MINLEV:
                        hits += 1
                        u = udims(S, K)
                        print(f'HIT play {play} step {steps} n={S.n} H={H} orders ({h1},{h2}) cut1 {c1} cut2 {c2} common rho {common} u {u}', flush=True)
                        try:
                            Tc = complete(A2, rng)
                        except RuntimeError as ex:
                            print('  completion failed', ex, flush=True)
                            continue
                        out = os.path.join(outdir, f'hit_K{K}_s{seed}_p{play}_st{steps}_H{H}.json')
                        dump(Tc, out, s1, s2, dict(K=K, seed=seed, play=play, step=steps, H=H, common_rho=common, cut1=c1, cut2=c2))
                        print('  dumped', out, 'n =', Tc.n, flush=True)
            # next stage of the play
            feas = []
            for H in range(1, K + 1):
                T = S.chain(int(rng.integers(2, P)), 1, H)
                if T is not None:
                    feas.append(T)
            if not feas:
                raise RuntimeError('no feasible stage')
            if policy == 'low':
                w = np.array([1.0 / (1 + i) for i in range(len(feas))])
                S = feas[rng.choice(len(feas), p=w / w.sum())]
            else:
                S = feas[int(rng.integers(len(feas)))]
        print(f'play {play}: n = {S.n}, done = {S.done()}', flush=True)
    print(f'K={K} seed={seed} plays={nplays} policy={policy} special={special}: pairs tried {tried}, s1 rho-new somewhere {s1_rho}, '
          f'histogram of common rho levels {dict(sorted(hist.items()))}, hits {hits}')


if __name__ == '__main__':
    main()
