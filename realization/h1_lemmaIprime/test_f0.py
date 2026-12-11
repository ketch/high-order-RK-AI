"""test_f0.py: Lemma 2 (ii) and Lemma 9 of NOTES.md modulo a prime.  f_0 = coefficient of t^o on W1, o = lowest order in W.
Lemma 2 (ii): if dim L_0 = b - 1 and x >= 2 (no monomial in W), there is no f in E_0 with S f = R f_0.
Lemma 9: if R is injective on Lambda (H_J) and Lambda is spanned by the L_c (sum of dim L_c = b), there is no such f.
Also reports how often such an f exists when neither hypothesis holds (then the lemmas say nothing).
usage: python3 -B test_f0.py FAMILY KMIN KMAX NSPACES SEED P"""
import sys, os, random
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'checks', 'h1_b'))
import run_fam as RF
from lemi import *
import hom

def f0_test(W, p):
    inv = invariants_q(W); ms = good_prime(W, inv, p)
    if ms is None: return None
    Wp = np.array([[int(a) % p for a in r] for r in W], dtype=np.int64); D = Wp.shape[1]
    Jm = np.zeros((D, D), dtype=np.int64); Tm = np.zeros((D, D), dtype=np.int64)
    for m in range(D - 1): Jm[m, m + 1] = pow(m + 2, p - 2, p); Tm[m, m + 1] = 1
    B, pv = rref_p(np.vstack([Wp, (Wp @ Jm) % p, (Wp @ Tm) % p]), p)      # the basis of W1 that ModSpace uses
    o = min(j for j in range(D) if np.any(Wp[:, j]))                       # lowest order (index of t^(o+1))
    f0 = B[:, o].reshape(-1, 1) % p                                        # values of f_0 on the basis of W1
    L0 = ms.Lc(0)
    assert rank_p(np.hstack([L0, f0]), p) == L0.shape[1], 'f_0 not in L_0'
    F = ms.stage_funcs(0, f0)                                              # {f in E_0: Sf in <R f_0>}; contains L_0
    sL = sum(ms.Lc(c).shape[1] for c in range(p))
    return inv['x'], inv['b'], L0.shape[1], F.shape[1] - L0.shape[1], bool(inv['HJ']) and sL == inv['b']

fam, kmin, kmax, nsp, seed, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = random.Random(seed); seen = set(); n = 0; st = {}
while n < nsp:
    for W, d in hom.gen(fam, rng.randint(kmin, kmax), rng):
        if not W: continue
        key = RF.key_of(W)
        if key in seen: continue
        seen.add(key)
        inv = invariants_q(W)
        if inv['b'] < 2 or inv['x'] < 2 or inv['mono']: continue
        r = f0_test(W, p)
        if r is None: continue
        n += 1; x, b, l0, extra, h9 = r
        key = ('dim L_0 = b-1' if l0 == b - 1 else 'dim L_0 < b-1', 'Lemma 9 applies' if h9 else 'Lemma 9 does not apply', 'f exists' if extra else 'no f')
        st[key] = st.get(key, 0) + 1
        if (l0 == b - 1 or h9) and extra: print('VIOLATION', x, b, d, W)
print(fam, 'p =', p, 'spaces', n, sorted(st.items()))
