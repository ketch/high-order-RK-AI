"""downs.py: kill sequences with a down stage before W is killed, and the quantities at the first down stage.

Uses core.py, families.py, kills.py (copied from ../checks/h1_lemmaIprime_a, unchanged).  Modulo a prime p, all nodes
of F_p.  For each killable space of a family: NSEQ random kill sequences (modes rand/cut/nocut in turn).  For each
sequence with n < x (n = length of the first block, R injective on M_n; stage n+1 is the first down stage):
  x' = dim W(n), b2 = gap of (W(n), Q_1(W(n))), lam = dim(M_n cap Lambda), r = rank of a on M_n,
  delta = dim(JW cap Q_1(W(n))) - x',  dPK = dim(P cap K) with P = Q_1(W(n))^perp (should be b - b2),
  claimD: n <= 2(b - b2);  lamD: lam <= b - b2.
usage: python3 -B downs.py FAMILY P KMIN KMAX NSPACES SEED NSEQ [bmin]"""
import sys, os, random, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *
from families import GENS
import kills

def down_analysis(ms, F, cs, Y):
    p, m, x, b = ms.p, ms.m, ms.x, ms.b
    a = np.zeros((m, m), dtype=np.int64)
    for i, y in enumerate(Y): a[:len(y), i] = y
    Rm = (ms.CW @ F) % p; Sm = (ms.CJ @ F) % p
    n = 0
    while n < m and rank_p(Rm[:, :n + 1], p) == n + 1: n += 1
    lam = n - rank_p(Sm[:, :n], p) if n else 0
    r = rank_p(a[:, :n], p) if n else 0
    out = dict(n=n, lam=lam, r=r, nodes=[int(c) for c in cs])
    if n == x: return out
    A = null_p(Rm[:, :n].T, p, x) if n else np.eye(x, dtype=np.int64)
    Wn = (A.T @ ms.Wpolys) % p
    P = PolySpaceP(Wn, p)
    D = ms.Bpolys.shape[1]
    Q1 = P.B % p
    assert not np.any(Q1[:, D:]); Q1 = Q1[:, :D]
    piv = ms.S.piv
    coQ = Q1[:, piv] % p                                           # coordinates of Q_1(W(n)) in W1
    assert not np.any((coQ @ ms.Bpolys - Q1) % p)
    xp, b2 = P.x, P.b
    delta = ms.x + Q1.shape[0] - rank_p(np.vstack([ms.CJ, coQ]), p) - xp
    Pperp = null_p(coQ, p, m)                                      # functionals vanishing on Q_1(W(n))
    dPK = Pperp.shape[1] - rank_p((ms.CW @ Pperp) % p, p)
    # is f_(n+1) in P?  (it must be)
    inP = not np.any((coQ @ F[:, n:n + 1]) % p)
    def od(M):
        nz=[np.nonzero(r % p)[0] for r in M]
        return int(min(z[0] for z in nz)), int(max(z[-1] for z in nz))
    o, d = od(ms.Wpolys); on, dn = od(Wn)
    out.update(o=o, d=d, on=on, dn=dn)
    out.update(xp=xp, b2=b2, delta=int(delta), dPK=int(dPK), fnext_in_P=bool(inP),
               claimD=bool(n <= 2 * (b - b2)), lamD=bool(lam <= b - b2), mono_n=bool(P.has_monomial()))
    return out

def main():
    fam, p, k0, k1, nsp, seed, nseq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
    bmin = int(sys.argv[8]) if len(sys.argv) > 8 else 2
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
        if not ms.good or S.D >= p: continue
        if S.has_monomial(): continue
        nspaces += 1
        Scl, lev = ms.closure()
        if Scl.shape[1] < ms.m: continue
        ms.Wpolys = polys_mod_p(S, p); ms.Bpolys = np.array([[red(a, p) for a in Bi] for Bi in S.B], dtype=np.int64)
        recs = []
        for s in range(nseq):
            ks = kills.random_kill(ms, rng, ['nocut', 'rand', 'nocut', 'cut'][s % 4])
            F, cs, Y = ks
            recs.append(down_analysis(ms, F, cs, Y))
        print(json.dumps(dict(desc=str(desc), k=k, x=S.x, b=S.b, rows=[[str(a) for a in w] for w in S.W], seqs=recs)), flush=True)
    print('# spaces', nspaces, 'tries', tries, flush=True)

if __name__ == '__main__':
    main()
