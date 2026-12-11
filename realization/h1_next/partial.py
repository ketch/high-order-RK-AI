"""partial.py: is the bound "n <= 2(b - b2)" at the first down stage a local fact (first block + one down stage), or does it
need the rest of the kill?

For spaces W of a family (killable or not), modulo p with all nodes of F_p: build random first blocks f_1..f_n (stage
functionals that cut W, 'cut' mode of kills.py, partial sequences).  For every prefix length n >= 1 with W(n) != 0 test
whether a *down* stage functional exists: a stage functional f at some node c with history in M_n, f not in M_n, and
f|W in R(M_n).  If it exists, record (b, x, n, x' = dim W(n), b2 = gap of Q_1(W(n)), whether W(n) is killable).
A record with n > 2(b - b2) shows that the bound is not local.
usage: python3 -B partial.py FAMILY P KMIN KMAX NSPACES SEED NSEQ [bmin]"""
import sys, os, random, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *
from families import GENS
import kills

def down_exists(ms, F, nodes):
    """nodes c at which a down stage functional with history in colspace(F) exists"""
    p, m = ms.p, ms.m; out = []
    rM = rank_p(F, p)
    RM = (ms.CW @ F) % p
    for c in nodes:
        Nn = ms.stage(c, F)
        if Nn.shape[1] == 0: continue
        Fp = Nn[:m] % p
        # elements v of the stage space with R v in R(M):  CW Fp z - RM y = 0
        Z = null_p(np.hstack([(ms.CW @ Fp) % p, (-RM) % p]), p)
        if Z.shape[1] == 0: continue
        V = (Fp @ Z[:Fp.shape[1]]) % p
        if rank_p(np.hstack([F, V]), p) > rM: out.append(c)
    return out

def main():
    fam, p, k0, k1, nsp, seed, nseq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
    bmin = int(sys.argv[8]) if len(sys.argv) > 8 else 3
    rng = random.Random(seed); gen = GENS[fam]; seen = set(); nspaces = 0; tries = 0
    while nspaces < nsp and tries < 50 * nsp:
        tries += 1
        k = rng.randrange(k0, k1 + 1)
        rows, desc = gen(rng, k)
        if not rows: continue
        try: S = Space(rows)
        except Exception: continue
        if S.x < 2 or S.b < bmin: continue
        key = tuple(tuple(r) for r in S.W)
        if key in seen: continue
        seen.add(key)
        try: ms = ModSpace(S, p)
        except ZeroDivisionError: continue
        if not ms.good or S.D >= p or S.has_monomial(): continue
        nspaces += 1
        Wp = polys_mod_p(S, p)
        recs = []; nblk = []
        for s in range(nseq):
            F, cs, Y = kills.random_kill(ms, rng, 'cut', partial=True)
            Rm = (ms.CW @ F) % p; n = 0
            while n < F.shape[1] and rank_p(Rm[:, :n + 1], p) == n + 1: n += 1
            nblk.append(n)
            for nn in range(1, min(n, S.x - 1) + 1):
                cdown = down_exists(ms, F[:, :nn], range(p))
                if not cdown: continue
                A = null_p(Rm[:, :nn].T, p, S.x)
                P = PolySpaceP((A.T @ Wp) % p, p)
                Sc, lev = P.closure()
                recs.append(dict(n=nn, xp=P.x, b2=P.b, kill_n=bool(Sc.shape[1] == P.m), nodes=[int(c) for c in cs[:nn]], cdown=cdown[:6],
                                 local_ok=bool(nn <= 2 * (S.b - P.b))))
                if not recs[-1]['local_ok']: recs[-1]['F'] = F[:, :nn].T.tolist(); recs[-1]['Y'] = [list(map(int, y)) for y in Y[:nn]]
        rec = dict(desc=str(desc), k=k, x=S.x, b=S.b, recs=recs, nblk=nblk)
        if any(not r['local_ok'] for r in recs): rec['rows'] = [[str(a) for a in w] for w in S.W]
        print(json.dumps(rec), flush=True)
    print('# spaces', nspaces, 'tries', tries, flush=True)

if __name__ == '__main__':
    main()
