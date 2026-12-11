"""partial.py: random first blocks (new stages only, R injective) in any space, and for every prefix length n whether
a down stage can follow (some node with a stage functional f, history in M_n, f not in M_n, R f in R(M_n)).
Own code (check B).  Reports (n, x', b'', killability of U = W(n) in its own closure model) for each such pair."""
import random
import kx, kills


def first_blocks(S, rng, nblocks=4, check_kill=True):
    out = []
    for _ in range(nblocks):
        M = []
        while True:
            opts, alg, Mb = kills.options(S, M, rng)
            n = len(M)
            # down stage possible after this prefix?
            if n >= 1 and n < S.x:
                for c, kind, Fs in opts:
                    Dp = kills.down_part(S, Fs, M)
                    if Dp and not kx.contains(Mb, Dp, S.m):
                        U = S.kernel_W(M)
                        xp, bpp = kx.gap_of(U)
                        rec = dict(n=n, node=str(c), xp=xp, bpp=bpp, D_local=(n <= 2 * (S.b - bpp)), alg=alg)
                        if check_kill:
                            SU = kx.Space(U)
                            dims, V, infos = SU.closure(rng)
                            rec['U_killable'] = (dims[-1] if dims else 0) == SU.m
                            rec['U_levels'] = dims
                        if S.b == 3 and n == 4:
                            import cfg
                            rec['cfg'] = cfg.r1_r2(S, U, rng, closure=False)
                        out.append(rec)
                        break
            # extend the block by a new stage
            newopts = []
            for c, kind, Fs in opts:
                Dp = kills.down_part(S, Fs, M)
                if len(Dp) < len(Fs):
                    newopts.append((c, Fs))
            if not newopts or n >= S.x:
                out.append(dict(block_end=n, alg=alg))
                break
            c, Fs = rng.choice(newopts)
            for _ in range(10):
                f = kills.rand_comb(Fs, rng)
                if S.Rrank(M + [f]) == n + 1:
                    break
            else:
                raise RuntimeError('no new element')
            M.append(f)
    return out
