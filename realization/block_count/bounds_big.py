"""bounds_big.py: stage lower bounds for large p from the event model of ../growth13 (via count_big.py, exact state reduction of
count13.make) with the same combination as ../growth13/bounds13.py:
  N(g,h) = min(count table, count10.N1, count10.N2);  ok(k,g,h): not (2,2) for k >= 8, not (2,3) for k >= 13, min(k,p-k) <= N(g,h),
  k+1 <= (g+h)^2 + 3(g+h) + 1 (Theorem 1 of ../superlinear/PROOF.md); floors d_9 >= 14, d_10 >= 17 (p >= 20).
Differences from bounds13.py (all checked by controls below):
  * the count table covers 2 <= g, h <= HT (bounds13: g + h <= 12); pairs outside the table are allowed by the count (only Theorem 1
    applies to them), which can only weaken the bound;
  * increments range over 2..GMAX (bounds13: 2..12, a restriction that is not valid for large p);
  * the minimization is exact: sets of values up to degree 10 (where the floors act), then the least value per last increment.
    Since k <= q, min(k, p-k) = k, so one pass gives d_K for all K and all p >= 2K.
usage: python3 -B bounds_big.py SCEN HT KMAX OUT.json [GMAX [BINARY]]   (SCEN in SCENARIOS; with BINARY = ./count_big the table is the triangle g + h <= HT)"""
import sys, json, time, threading
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent/'growth10')); sys.path.insert(0, str(HERE.parent/'growth13'))
import count_big
INF = 10**9
SCENARIOS = {
    'thm1only': None,                                                                  # control: Theorem 1 and growth >= 2 only (no count, no floors)
    'stored':   dict(caps={(2, True): 6, (3, True): 12}),                              # (0) rules behind figures/lower_bounds.txt
    'stored12': dict(caps={(2, True): 6, (3, True): 12}),                              # (0) as coded in bounds13: table only for g+h <= 12
    'none':     dict(),                                                               # rules of FINDINGS 173 (before the caps of FINDINGS 205)
    'thm11':    dict(capfn=lambda k: k*(k + 1)),                                      # (a) Theorem 11 for every kappa
    'H1':       dict(capfn=lambda k: 2*k),                                            # (b) H1 for every kappa
    'capk':     dict(capfn=lambda k: k),                                              # (c) x <= kappa (idealized)
    'cap0':     dict(capfn=lambda k: 0),                                              # (c0) no new stage once F_(k+2) is exhausted (extreme)
    'capkF':    dict(capfnF=lambda k, nb: k),                                         # (d) x <= kappa already when no alpha is left (beta may come)
    'cap0F':    dict(capfnF=lambda k, nb: 0),                                         # (d0) extreme of (d)
    'blkhalf':  dict(),                                                               # illustration (C++ only): exact blocks of at most kappa + 1 instead of 2 kappa + 1 (NOT proved)
}
def ntable(scen, HT, binary=None):
    """count table: rectangle 2 <= g, h <= HT (Python count_big), or, if binary is given, the triangle g + h <= HT from the C++ port"""
    import count10 as c
    kw = SCENARIOS[scen] if not scen.startswith('bud') else dict()   # budR: C++ only (block_count, Lemma D)
    if scen.startswith('bud') and binary is None: raise ValueError('budR needs the C++ binary')
    T = np.full((HT + 1, HT + 1), INF, dtype=np.int64)
    if kw is None: return T
    if binary is not None and scen != 'stored12':
        import subprocess
        out = subprocess.run([binary, scen, str(HT)], capture_output=True, text=True, check=True).stdout.split('\n')
        for l in out:
            if l.strip():
                g, h, v = map(int, l.split())
                if g >= 2 and h >= 2: T[g, h] = min(v, c.N1(g, h), c.N2(g, h))
        return T
    f = count_big.make(**kw)
    hmax = HT if scen != 'stored12' else 10
    for g in range(2, hmax + 1):
        for h in range(2, hmax + 1):
            if scen == 'stored12' and g + h > 12: continue
            T[g, h] = min(f(g, h), c.N1(g, h), c.N2(g, h))
    return T
def dp(T, start, KMAX, floors, GMAX, special=True, thm1=True):
    """least d_K for K = 5..KMAX, sequences g_5, g_6, ... >= 2 starting from d_5 = start; returns dict K -> least d_K and the path data"""
    HT = T.shape[0] - 1; G = np.arange(GMAX + 1)
    Nm = np.full((GMAX + 1, GMAX + 1), INF, dtype=np.int64); Nm[:HT + 1, :HT + 1] = T
    S = G[:, None] + G[None, :]; th = S*S + 3*S + 1
    valid = np.zeros((GMAX + 1, GMAX + 1), bool); valid[2:, 2:] = True
    out = {5: start}
    # exact phase with sets (degrees 6..10)
    cur = {g: {start + g} for g in range(2, GMAX + 1) if start + g >= floors.get(6, 0)}
    out[6] = min(min(v) for v in cur.values()); k = 5
    def okk(k, g, h):
        if special and g == 2 and ((h == 2 and k >= 8) or (h == 3 and k >= 13)): return False
        return k <= Nm[g, h] and (not thm1 or k + 1 <= th[g, h])
    while k + 2 <= 10 and k + 2 <= KMAX:
        new = {}
        for g, D in cur.items():
            for h in range(2, GMAX + 1):
                if not okk(k, g, h): continue
                for d in D:
                    if d + h >= floors.get(k + 2, 0): new.setdefault(h, set()).add(d + h)
        cur = new; out[k + 2] = min(min(v) for v in cur.values()); k += 1
    best = np.full(GMAX + 1, INF, dtype=np.int64)
    for g, D in cur.items(): best[g] = min(D)
    k0 = k; back = []; edge = 0
    while k + 2 <= KMAX:
        mask = valid & (Nm >= k)
        if thm1: mask &= (th >= k + 1)
        if special and k >= 8: mask[2, 2] = False
        if special and k >= 13: mask[2, 3] = False
        M = np.where(mask, best[:, None], INF)
        mn = M.min(axis=0); gi = M.argmin(axis=0)
        nb = mn + G; nb[mn >= INF] = INF; nb[:2] = INF
        best = nb; out[k + 2] = int(best.min()); back.append(gi)
        if best[GMAX] < INF and best[GMAX] - GMAX <= best.min() + 4*GMAX: edge = max(edge, k + 2)
        k += 1
    # optimal path for d_KMAX: increments g_k for k = k0 .. KMAX-1
    h = int(best.argmin()); path = [h]
    for gi in reversed(back): h = int(gi[h]); path.append(h)
    path = path[::-1]          # path[i] = g_(k0+i), i.e. the increment from degree k0+i to k0+i+1
    return out, dict(k0=k0, path=path, edge=edge)
def stage_bounds(D5, D7, PMAX):
    R = {}
    for p in range(20, PMAX + 1):
        q = p//2; a = q + 1 + D5[q]
        R[p] = a + D5[q - 1] if p % 2 == 0 else a + min(1 + D5[q], D7[q])
    return R
def main():
    scen, HT, KMAX, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    GMAX = int(sys.argv[5]) if len(sys.argv) > 5 and int(sys.argv[5]) > 0 else 4*int(KMAX**0.5) + 20
    binary = sys.argv[6] if len(sys.argv) > 6 else None
    t0 = time.time(); T = ntable(scen, HT, binary); t1 = time.time()
    fl = {9: 14, 10: 17} if scen != 'thm1only' else {}
    sp = scen != 'thm1only'
    D5, A5 = dp(T, 5, KMAX, fl, GMAX, special=sp); D7, _ = dp(T, 7, KMAX, fl, GMAX, special=sp)
    R = stage_bounds(D5, D7, 2*KMAX)
    # where does the least sequence for d_KMAX sit relative to the table and to GMAX?  (path reconstruction by recomputation)
    used = max(A5['path'])
    json.dump(dict(scen=scen, HT=HT, KMAX=KMAX, GMAX=GMAX, T=T.tolist(), D5=D5, D7=D7, R=R, path5=A5, t_table=t1 - t0, t_dp=time.time() - t1), open(out, 'w'))
    print(scen, 'HT', HT, 'KMAX', KMAX, 'GMAX', GMAX, 'table %.1fs dp %.1fs' % (t1 - t0, time.time() - t1), 'largest increment on the path to d_KMAX', used,
          'largest degree with a near-optimal value at GMAX (0 = none)', A5['edge'], flush=True)
if __name__ == '__main__':
    threading.stack_size(1 << 30); th = threading.Thread(target=main); th.start(); th.join()
