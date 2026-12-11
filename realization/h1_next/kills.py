"""kills.py: random kill sequences in the closure model (modulo p) and tests of Lemmas 3, 4, 5, Theorem 10, and of the
restriction step used in Lemma 7 and Theorem 11 of h1_lemmaIprime/NOTES.md.

A kill sequence is f_1, ..., f_m (m = x + b), a basis of W1*, each f_i a stage functional at a node c_i with history g_i in
span(f_1..f_(i-1)).  Unlike the author's kill_ops.py (greedy, prefers cutting functionals, level by level), the sequences here
choose a random useful node at each step (mode 'rand') or prefer functionals that cut W (mode 'cut'), and a random element.
Theorem 10 is a statement about every kill sequence, so random sequences test it more widely.

Checks for each sequence:
 (K1) R gamma = T, (K2) R a = S, (K3) R Z = 0, Z = a^2 + gamma a - a gamma           (Lemma 3)
 first block M_n (n = largest with R injective on M_n): Z = 0, a^2 = 0, a gamma = gamma a, f_i in N_(c_i), a f_i in L_(c_i)
   (Lemma 4); n = lam + r, r <= lam, lam <= dim(W + JW) - x (Lemma 5); n <= 2b - 2 (Theorem 10)
 stage n+1: its history lies in L_(c_(n+1)) (computation in the proof of Theorem 10, valid in every kill)
 restriction (Lemma 7, Theorem 11): for every i with W(i) != 0: Q_1(W(i)) is in W1(i), the gap b_i of (W(i), Q_1(W(i)))
   satisfies 1 <= b_i <= dim W1(i) - dim W(i), and (W(i), Q_1(W(i))) is killable (closure computed directly).
   At i = n + 1: 2 <= b'' <= b - 1 and x - n <= b''(b'' - 1).
usage: python3 -B kills.py P NSEQ MODE SEED [restrict] FILE ...     (FILE: coefficient rows as in ../h1_b/ex/)"""
import sys, ast, os, random
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from core import *

def random_kill(ms, rng, mode='rand', nodes=None, partial=False):
    p, m = ms.p, ms.m
    nodes = list(range(p)) if nodes is None else list(nodes)
    F = np.zeros((m, 0), dtype=np.int64); cs = []; Y = []
    while F.shape[1] < m:
        order = nodes[:]; rng.shuffle(order); choice = None
        rM = rank_p((ms.CW @ F) % p, p) if F.shape[1] else 0
        for c in order:
            Nn = ms.stage(c, F)
            if Nn.shape[1] == 0: continue
            if rank_p(np.hstack([F, Nn[:m]]), p) == F.shape[1]: continue
            cut = rank_p((ms.CW @ np.hstack([F, Nn[:m]])) % p, p) > rM
            for _ in range(50):
                v = (Nn @ np.array([rng.randrange(p) for _ in range(Nn.shape[1])], dtype=np.int64)) % p
                if rank_p(np.hstack([F, v[:m, None]]), p) > F.shape[1]: break
            else: raise RuntimeError('no random element outside M')
            vcut = rank_p((ms.CW @ np.hstack([F, v[:m, None]])) % p, p) > rM
            if mode == 'nocut' and Nn.shape[1] > 1 and vcut:       # look for an element of this node's space that does not cut W
                Kc = null_p(np.hstack([(ms.CW @ Nn[:m]) % p, (-(ms.CW @ F)) % p]), p)[:Nn.shape[1]]   # elements with f|W in R(M)
                for j in range(Kc.shape[1]):
                    v2 = (Nn @ Kc[:, j]) % p
                    if rank_p(np.hstack([F, v2[:m, None]]), p) > F.shape[1] and rank_p((ms.CW @ np.hstack([F, v2[:m, None]])) % p, p) == rM:
                        v, vcut = v2, False; break
            if mode == 'cut' and cut and not vcut: continue          # take another node (rare)
            if choice is None or (mode == 'cut' and vcut and not choice[2]) or (mode == 'nocut' and choice[2] and not vcut): choice = (c, v, vcut)
            if mode == 'rand' or (mode == 'cut' and vcut) or (mode == 'nocut' and not vcut): break
        if choice is None: return (F, cs, Y) if partial else None
        c, v, _ = choice
        F = np.hstack([F, v[:m, None]]) % p; cs.append(c); Y.append(v[m:])
    return F, cs, Y

def contained(A, B, p):
    """colspace(A) in colspace(B)"""
    if A.shape[1] == 0: return True
    return rank_p(np.hstack([B, A]), p) == rank_p(B, p) if B.shape[1] else not np.any(A % p)

def analyze(ms, F, cs, Y, restrict=False):
    p, m, x, b = ms.p, ms.m, ms.x, ms.b
    a = np.zeros((m, m), dtype=np.int64)
    for i, y in enumerate(Y): a[:len(y), i] = y
    assert not np.any(np.tril(a)), 'a not strictly triangular'
    g = np.diag(np.array(cs, dtype=np.int64)) % p
    Rm = (ms.CW @ F) % p; Sm = (ms.CJ @ F) % p; Tm = (ms.CT @ F) % p
    Z = (a @ a + g @ a - a @ g) % p
    out = {}
    out['K1'] = not np.any((Rm @ g - Tm) % p); out['K2'] = not np.any((Rm @ a - Sm) % p); out['K3'] = not np.any((Rm @ Z) % p)
    n = 0
    while n < m and rank_p(Rm[:, :n + 1], p) == n + 1: n += 1
    out['n'] = n
    out['Z0'] = not np.any(Z[:, :n]); out['a2'] = not np.any(((a @ a) % p)[:, :n]); out['com'] = not np.any(((a @ g - g @ a) % p)[:, :n])
    lam = n - rank_p(Sm[:, :n], p) if n else 0
    r = rank_p(a[:, :n], p) if n else 0
    out['lam'], out['r'] = lam, r
    out['L5'] = (n == lam + r) and r <= lam and lam <= ms.S.dim_WJW() - x if hasattr(ms, 'S') else (n == lam + r and r <= lam)
    # Lemma 4: f_i in N_(c_i), a f_i in L_(c_i) for i <= n
    ok4 = True
    for i in range(n):
        Nc = ms.N(cs[i]); Lc = ms.L(cs[i])
        ok4 &= contained(F[:, i:i + 1], Nc, p) and contained((F @ a[:, i:i + 1]) % p, Lc, p)
    out['L4'] = ok4
    out['T10'] = n <= 2 * b - 2
    if n < m:                                        # stage n+1: history in L_c
        gvec = (F @ a[:, n:n + 1]) % p
        out['next_in_L'] = contained(gvec, ms.L(cs[n]), p)
        out['next_hist0'] = not np.any(gvec)
    if restrict:
        out['restr'] = restriction_test(ms, F, n)
    return out

def restriction_test(ms, F, n):
    """for every i: W(i) = {w in W: f_l(w) = 0, l <= i}; checks of the restriction step (Lemma 7, Theorem 11)"""
    p, m, x = ms.p, ms.m, ms.x
    Wp = ms.Wpolys                                   # x by D polynomial rows mod p (basis of W, same order as CW rows)
    Bp = ms.Bpolys; piv = ms.S.piv
    res = []
    for i in range(m):
        Rm = (ms.CW @ F[:, :i]) % p                  # x by i: f_l(w_j)
        A = null_p(Rm.T, p, x) if i else np.eye(x, dtype=np.int64)   # coefficient vectors of W(i)
        if A.shape[1] == 0: break
        Wi = (A.T @ Wp) % p
        P = PolySpaceP(Wi, p)
        dW1i = m - i
        # Q_1(W(i)) in W1(i): f_l vanish on Q_1(W(i)) for l <= i.  coordinates of u in W1 = u at the pivot columns of W1
        Q1 = P.B                                     # basis of Q_1(W(i)) as polynomials (length D(i) = D)
        D = Bp.shape[1]
        assert not np.any(Q1[:, D:] % p); Q1 = Q1[:, :D]
        co = Q1[:, piv] % p
        assert not np.any((co @ Bp - Q1) % p), 'Q_1(W(i)) not in W1'
        inc = not np.any((co @ F[:, :i]) % p) if i else True
        S, lev = P.closure()
        killable = S.shape[1] == P.m
        res.append(dict(i=i, xi=P.x, bi=P.b, gapW1i=dW1i - P.x, incl=inc, killable=killable, mono=P.has_monomial()))
    return res

def setup(fn, p):
    Sx = Space(ast.literal_eval(open(fn).read())); ms = ModSpace(Sx, p)
    ms.Wpolys = polys_mod_p(Sx, p)
    D = ms.Wpolys.shape[1]
    ms.Bpolys = np.array([[red(a, p) for a in Bi] for Bi in Sx.B], dtype=np.int64)
    assert ms.Bpolys.shape[1] == D
    return Sx, ms

if __name__ == '__main__':
    p, nseq, mode, seed = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    args = sys.argv[5:]; restrict = False
    if args and args[0] == 'restrict': restrict = True; args = args[1:]
    rng = random.Random(seed)
    for fn in args:
        Sx, ms = setup(fn, p)
        if not ms.good: print(os.path.basename(fn), 'bad prime', p); continue
        tally = {}; allok = True
        for s in range(nseq):
            ks = random_kill(ms, rng, mode)
            if ks is None: print(os.path.basename(fn), 'not killable mod', p); break
            F, cs, Y = ks
            o = analyze(ms, F, cs, Y, restrict and s < 3)
            ok = o['K1'] and o['K2'] and o['K3'] and o['Z0'] and o['a2'] and o['com'] and o['L4'] and o['L5'] and o['T10'] and o.get('next_in_L', True)
            if restrict and 'restr' in o:
                n = o['n']
                for rr in o['restr']:
                    ok &= rr['incl'] and rr['killable'] and 1 <= rr['bi'] <= rr['gapW1i']
                    if rr['i'] == n + 1:
                        ok &= 2 <= rr['bi'] <= Sx.b - 1 and Sx.x - n <= rr['bi'] * (rr['bi'] - 1) and rr['xi'] == Sx.x - n
                if s == 0: print('   restriction states (i, x_i, b_i, dim W1(i) - x_i, killable):',
                                 [(rr['i'], rr['xi'], rr['bi'], rr['gapW1i'], rr['killable']) for rr in o['restr']])
            key = (o['n'], o['lam'], o['r'], o.get('next_hist0'))
            tally[key] = tally.get(key, 0) + 1
            if not ok: allok = False; print('FAIL', os.path.basename(fn), cs, o)
        print('%s p=%d x=%d b=%d mode=%s seqs=%d | (n, lam, r, next history 0): counts %s | all checks %s' % (
            os.path.basename(fn), p, Sx.x, Sx.b, mode, nseq, sorted(tally.items()), 'OK' if allok else 'FAIL'), flush=True)
