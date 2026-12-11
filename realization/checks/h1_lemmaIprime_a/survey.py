"""survey.py: tests of Lemma 2, Lemma 9, Proposition 1, Theorem 10 and Theorem 11 of h1_lemmaIprime/NOTES.md on my own
families of spaces (families.py), modulo a prime p (all nodes of F_p).  For killable spaces: random kill sequences
(kills.py) with all checks, and the restriction test.  Negative controls: monomial spaces; Lemma 9 without its hypotheses;
the relaxed model without condition (c) (history in G_c).
usage: python3 -B survey.py FAMILY P KMIN KMAX NSPACES SEED NSEQ [relax] > log"""
import sys, os, random, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *
from families import GENS
import kills

def lemma9_test(ms):
    """returns (hyp_injective, hyp_spanned, exists_f) ; exists_f: some f in E_0 with S f = R f_0"""
    p, m = ms.p, ms.m
    Lam = ms.Lam()
    inj = rank_p((ms.CW @ Lam) % p, p) == Lam.shape[1]
    Ls = [ms.L(c) for c in range(p)]
    span = colspace_p(np.hstack(Ls), p) if any(L.shape[1] for L in Ls) else np.zeros((m, 0), dtype=np.int64)
    spanned = span.shape[1] == Lam.shape[1]
    rhs = (ms.CW @ ms.f0.reshape(-1, 1)) % p
    A = np.vstack([np.hstack([ms.CT, np.zeros((ms.x, 1), dtype=np.int64)]), np.hstack([ms.CJ, (-rhs) % p])]) % p
    N = null_p(A, p, m + 1)
    exists = bool(N.shape[1]) and bool(np.any(N[m] % p))
    return inj, spanned, exists, [L.shape[1] for L in Ls]

def prop1_test(ms):
    p, m = ms.p, ms.m
    Ns = {c: ms.N(c) for c in range(p)}
    Ns = {c: N for c, N in Ns.items() if N.shape[1]}
    if not Ns: return dict(H=True, incl=True, nodes=0)
    RN = [colspace_p((ms.CW @ N) % p, p) for N in Ns.values()]
    sumdim = sum(r.shape[1] for r in RN); dimsum = rank_p(np.hstack(RN), p)
    H = sumdim == dimsum
    S2 = colspace_p(np.hstack(list(Ns.values())), p)
    S2K = intersect_p(S2, ms.K(), p)
    incl = not np.any((ms.CT @ S2K) % p) if S2K.shape[1] else True
    return dict(H=H, incl=incl, nodes=len(Ns), sumdimRN=sumdim, dimsumRN=dimsum, S2=S2.shape[1], S2K=S2K.shape[1])

def main():
    fam, p, k0, k1, nsp, seed, nseq = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
    relax = 'relax' in sys.argv[8:]
    rng = random.Random(seed); gen = GENS[fam]; seen = set()
    stats = dict(spaces=0, bad_prime=0, mono=0)
    tries = 0
    while stats['spaces'] < nsp and tries < 50 * nsp:
        tries += 1
        k = rng.randrange(k0, k1 + 1)
        rows, desc = gen(rng, k)
        if not rows or len(rows) < 1: continue
        try: S = Space(rows)
        except Exception as e: continue
        if S.x < 1 or S.b < 2: continue
        key = tuple(tuple(r) for r in S.W)
        if key in seen: continue
        seen.add(key)
        try: ms = ModSpace(S, p)
        except ZeroDivisionError: stats['bad_prime'] += 1; continue
        if not ms.good or S.D >= p: stats['bad_prime'] += 1; continue
        stats['spaces'] += 1
        mono = S.has_monomial()
        inj, spanned, exists, dimsL = lemma9_test(ms)
        maxL = max(dimsL); nnodes = sum(1 for d in dimsL if d)
        dimL0 = dimsL[0]
        pr = prop1_test(ms)
        Scl, lev = ms.closure()
        killable = Scl.shape[1] == ms.m
        rec = dict(desc=str(desc), k=k, x=S.x, b=S.b, mono=mono, maxL=maxL, nnodes=nnodes, dimL0=dimL0,
                   L9hyp=bool(inj and spanned), L9inj=bool(inj), f_exists=exists, H=pr['H'], S2K_in_H=pr['incl'],
                   levels=lev, killable=killable, WJW=S.dim_WJW() - S.x, WtW=S.dim_WtW() - S.x)
        # checks (flags: True = statement violated)
        viol = []
        if not mono and maxL > S.b - 1: viol.append('Lemma2(i)')
        if not mono and dimL0 == S.b - 1 and S.x >= 2 and exists: viol.append('Lemma2(ii)')
        if inj and spanned and exists: viol.append('Lemma9')
        if pr['H'] != pr['incl']: viol.append('Prop1(i)')
        if pr['H'] and (len(lev) > 2 or killable): viol.append('Prop1(ii)')
        if killable and S.x > S.b * (S.b - 1): viol.append('Thm11')
        if killable and not mono and S.x > 2 * S.b - 2: rec['H1m_violation'] = True
        if killable and nseq:
            ns = []; ok = True
            for s in range(nseq):
                ks = kills.random_kill(ms, rng, ['rand', 'cut', 'nocut'][s % 3])
                F, cs, Y = ks
                ms.Wpolys = polys_mod_p(S, p); ms.Bpolys = np.array([[red(a, p) for a in Bi] for Bi in S.B], dtype=np.int64)
                o = kills.analyze(ms, F, cs, Y, restrict=(s < 2))
                okk = o['K1'] and o['K2'] and o['K3'] and o['Z0'] and o['a2'] and o['com'] and o['L4'] and o['L5'] and o['T10'] and o.get('next_in_L', True)
                for rr in o.get('restr', []):
                    okk &= rr['incl'] and rr['killable'] and 1 <= rr['bi'] <= rr['gapW1i']
                    if rr['i'] == o['n'] + 1:
                        okk &= 2 <= rr['bi'] <= S.b - 1 or (mono and 1 <= rr['bi'] <= S.b - 1)
                        okk &= S.x - o['n'] <= rr['bi'] * (rr['bi'] - 1) and rr['xi'] == S.x - o['n']
                        rec.setdefault('downs', []).append((o['n'], rr['xi'], rr['bi']))
                ns.append((o['n'], o['lam'], o['r'])); ok &= okk
            rec['kill_seqs'] = ns
            if not ok: viol.append('killseq')
        if not killable and nseq:                      # negative control for Theorem 10: partial sequences (no kill)
            best = 0
            for s in range(nseq):
                F, cs, Y = kills.random_kill(ms, rng, 'cut', partial=True)
                Rm = (ms.CW @ F) % p; n = 0
                while n < F.shape[1] and rank_p(Rm[:, :n + 1], p) == n + 1: n += 1
                best = max(best, n)
            rec['partial_block'] = best
        if relax:
            Sr, levr = ms.closure(relax_c=True)
            rec['relaxed_killable'] = Sr.shape[1] == ms.m
        rec['viol'] = viol
        print(json.dumps(rec), flush=True)
    print('# stats', json.dumps(stats), 'tries', tries, flush=True)

if __name__ == '__main__':
    main()
