"""kill_ops.py: test of Lemmas 3-5 and Theorem 10 of NOTES.md on killable spaces, modulo a prime.
Builds a stage basis f_1, ..., f_m greedily (each f_i a stage functional at a node c_i with a history g_i in the span of the
earlier ones; functionals that cut W are preferred, so that the first block is as long as this greedy choice allows), the
maps a (a f_i = g_i) and gamma (gamma f_i = c_i f_i), and checks: (K1) R gamma = T, (K2) R a = S, (K3) R Z = 0;
on the first block M_n (R injective): Z = 0, a^2 = 0, a gamma = gamma a, n = dim(M_n cap Lambda) + rank a, n <= 2b - 2.
usage: python3 -B kill_ops.py P BASISFILE ..."""
import sys, os, ast
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'checks', 'h1_b'))
from lemi import *

def solve_coords(M, v, p):
    """coordinates al with M al = v (columns of M independent), or None"""
    A = np.hstack([M, v.reshape(-1, 1)]) % p
    N = null_p(A, p, A.shape[1])
    if N.shape[1] == 0: return None
    z = N[:, 0]; assert z[-1] % p != 0
    return (-z[:-1] * pow(int(z[-1]), p - 2, p)) % p

def run(W, p):
    inv = invariants_q(W); ms = good_prime(W, inv, p)
    x, b, n = ms.x, ms.b, ms.n; m = n
    M = np.zeros((n, 0), dtype=np.int64); nodes = []; hist = []     # hist[i]: coordinates of g_i in f_1..f_(i-1)
    while M.shape[1] < m:
        best = None
        for c in range(p):
            i = M.shape[1]
            top = np.hstack([ms.Ec(c), np.zeros((x, i), dtype=np.int64)])
            mid = np.hstack([ms.MJ, (-(ms.MW @ M)) % p])
            bot = np.hstack([np.zeros((x, n), dtype=np.int64), ((ms.MJ + ms.Mt - c * ms.MW) @ M) % p])
            Nn = null_p(np.vstack([top, mid, bot]) % p, p, n + i)
            for j in range(Nn.shape[1]):
                f = Nn[:n, j]; al = Nn[n:, j]
                if rank_p(np.hstack([M, f.reshape(-1, 1)]), p) == i: continue          # f in M
                cuts = rank_p((ms.MW @ np.hstack([M, f.reshape(-1, 1)])) % p, p) > rank_p((ms.MW @ M) % p, p) if i else rank_p((ms.MW @ f.reshape(-1, 1)) % p, p) > 0
                if best is None or (cuts and not best[3]): best = (c, f, al, cuts)
            if best is not None and best[3]: break
        if best is None: return None
        c, f, al, cuts = best
        M = np.hstack([M, f.reshape(-1, 1)]) % p; nodes.append(c); hist.append(al)
    # operators in the basis f_i: a e_i = hist[i] (padded), gamma = diag(nodes)
    a = np.zeros((m, m), dtype=np.int64)
    for i, al in enumerate(hist): a[:len(al), i] = al
    g = np.diag(nodes) % p
    Rm = (ms.MW @ M) % p; Sm = (ms.MJ @ M) % p; Tm = (ms.Mt @ M) % p     # R, S, T on the basis f_i (x by m)
    Z = (a @ a + g @ a - a @ g) % p
    K1 = not np.any((Rm @ g - Tm) % p); K2 = not np.any((Rm @ a - Sm) % p); K3 = not np.any((Rm @ Z) % p)
    nb = 0
    while nb < m and rank_p(Rm[:, :nb + 1], p) == nb + 1: nb += 1
    Zb = not np.any(Z[:, :nb]); a2 = not np.any(((a @ a) % p)[:, :nb]); com = not np.any(((a @ g - g @ a) % p)[:, :nb])
    lam = nb - rank_p(Sm[:, :nb], p) if nb else 0        # M_n cap Lambda = kernel of S on M_n
    r = rank_p(a[:, :nb], p) if nb else 0
    return dict(x=x, b=b, nodes=nodes, K=(K1, K2, K3), nblock=nb, Z0=Zb, a2=a2, com=com, lam=lam, r=r)

if __name__ == '__main__':
    p = int(sys.argv[1])
    for fn in sys.argv[2:]:
        W = ast.literal_eval(open(fn).read()); r = run(W, p)
        if r is None: print(os.path.basename(fn), 'not killable modulo', p); continue
        ok = all(r['K']) and r['Z0'] and r['a2'] and r['com'] and r['nblock'] == r['lam'] + r['r'] and r['nblock'] <= 2 * r['b'] - 2
        print('%s p=%d x=%d b=%d nodes of the stages %s | (K1,K2,K3)=%s | first block n=%d (2b-2=%d), lam=%d, r=%d, Z=0:%s a^2=0:%s commute:%s | %s' % (
            os.path.basename(fn), p, r['x'], r['b'], r['nodes'], r['K'], r['nblock'], 2 * r['b'] - 2, r['lam'], r['r'], r['Z0'], r['a2'], r['com'], 'OK' if ok else 'FAIL'))
