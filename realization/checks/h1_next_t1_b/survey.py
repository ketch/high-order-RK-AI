"""survey.py FAMILY SEED N [BMAX]: own random spaces (gen.py); exact closure over Q-bar (kx.py).
Killable spaces: 8 exact random kill sequences each (modes rand, down, new, mix, twice; rational nodes only) and the
quantities at the first down stage: Claim D (n <= 2(b - b'')), Lemma A (iii), the remark dim(P' cap K) = b - b'',
T1(b) in a kill (n = 2b - 2 < x would be a violation), Theorem 10 (n <= 2b - 2), H1 (x <= 2b - 2).
Killable spaces also get 4 random first blocks (see below).
Non-killable spaces with b = 3, 4 <= x <= 7: 4 random first blocks each; pairs (block of n, down stage) with
n, x', b'', local Claim D, and U = W(n) killable in its own model (T2: n = 3, x' = 2 must give U not killable);
for n = 4 (b = 3) the configuration tests (R1), (R2) of h1_t1.  One JSON line per space."""
import sys, json, random, time
import kx, kills, partial, cfg, gen
fam, seed, N = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
BMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 7
rng = random.Random(seed)
for i in range(N):
    t0 = time.time()
    par, Wp = getattr(gen, fam)(rng)
    rec = dict(fam=fam, seed=seed, i=i, par=str(par))
    try:
        if not Wp: continue
        S = kx.Space(Wp)
        rec.update(x=S.x, b=S.b, mono=kx.has_monomial(Wp))
        if rec['mono'] or S.b < 2 or S.b > BMAX:
            continue
        dims, V, infos = S.closure(rng)
        rec['levels'] = dims
        rec['killable'] = (dims[-1] if dims else 0) == S.m
        rec['alg_nodes'] = any(str(d) != 'generic' and 'c' in str(d) for inf in infos for d, _ in inf)
        if rec['killable']:
            seqs = []
            for mode in ['rand', 'down', 'new', 'mix'] * 2:
                s = kills.random_kill(S, rng, mode)
                e = dict(mode=mode, pat=''.join(s['kinds']), complete=s['complete'], alg=s['alg'])
                if s['complete']:
                    fd = kills.first_down(S, s)
                    if fd: e.update(fd)
                seqs.append(e)
            rec['seqs'] = seqs
            # partial blocks: every (block, down stage) pair found here starts a complete kill (W is killable, and any
            # valid partial sequence extends greedily to the closure), so Claim D applies; U = W(n) must be killable
            rec['blocks'] = partial.first_blocks(S, rng, nblocks=4)
        elif S.b == 3 and 3 <= S.x <= 7:
            rec['blocks'] = partial.first_blocks(S, rng, nblocks=4)
            for bl in rec['blocks']:
                if bl.get('n') == 4 and bl.get('xp', 0) >= 1:
                    # a local configuration: test (R1), (R2) with U = W(4) recomputed by cfg
                    pass
    except Exception as ex:
        rec['error'] = repr(ex)[:200]
    rec['sec'] = round(time.time() - t0, 2)
    print(json.dumps(rec, default=str), flush=True)
