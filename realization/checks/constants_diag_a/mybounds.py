"""mybounds.py (check A): own minimization of the stage bound from a count table, written independently of
../../constants_diag/bounds_big.py, with the conditions of ../../growth13/bounds13.py:
  pair (g_k, g_(k+1)) = (g, h) allowed at degree k iff  g, h >= 2;  k <= N(g,h) (k <= q, so min(k, p-k) = k);
  k + 1 <= (g+h)^2 + 3(g+h) + 1 (Theorem 1 of superlinear/PROOF.md);  not (2,2) for k >= 8;  not (2,3) for k >= 13;
  floors d_9 >= 14, d_10 >= 17 (p >= 20);  d_5 = 5 (and 7 for the odd-order term);
  S_lb(p) = q + 1 + d_q + d_(q-1) (p = 2q), q + 1 + d_q + min(1 + d_q, d'_q) (p = 2q+1, d' from d_5 = 7).
N(g,h) = min(C++ count table, count10.N1, count10.N2) for g + h <= S, infinite otherwise.
Increments range over 2..GMAX with GMAX = 100.  This is exact for K <= 2500, S = 80: if a sequence has an increment > 100,
replacing it by 100 keeps every condition (pairs containing 100 have g + h > 80, so the count allows them; (102)^2 > 2500 for
Theorem 1; the special rules concern g = 2 only; the floors hold because an increment of 100 alone exceeds them) and lowers d.
usage: python3 -B mybounds.py BINARY SCEN S KMAX OUT.json     (SCEN as in count_big.cpp; 'stored12' = stored with the table cut at g+h <= 12)"""
import sys, json, subprocess, time
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT/'realization/growth10'))
import count10 as c
INF = 10**9

def table(binary, scen, S):
    cut = 12 if scen == 'stored12' else S
    sc = 'stored' if scen == 'stored12' else scen
    out = subprocess.run([binary, sc, str(cut)], capture_output=True, text=True, check=True).stdout
    T = {}
    for l in out.split('\n'):
        if l.strip():
            g, h, v = map(int, l.split())
            if g >= 2 and h >= 2: T[(g, h)] = min(v, c.N1(g, h), c.N2(g, h))
    return T

def least(T, start, KMAX, GMAX=100):
    """D[K] = least d_K for 5 <= K <= KMAX"""
    fl = {9: 14, 10: 17}
    def ok(k, g, h):
        if g == 2 and ((h == 2 and k >= 8) or (h == 3 and k >= 13)): return False
        if k > T.get((g, h), INF): return False
        return k + 1 <= (g + h)**2 + 3*(g + h) + 1
    D = {5: start}
    # state at degree K: dict last increment g_(K-1) -> set of d_K (sets up to degree 10, least value afterwards)
    cur = {g: {start + g} for g in range(2, GMAX + 1)}
    D[6] = min(min(v) for v in cur.values())
    for K in range(7, KMAX + 1):
        k = K - 2           # the pair (g_k, g_(k+1)) = (g_(K-2), g_(K-1)) is checked at degree k
        new = {}
        for g, ds in cur.items():
            for h in range(2, GMAX + 1):
                if not ok(k, g, h): continue
                for d in ds:
                    e = d + h
                    if e < fl.get(K, 0): continue
                    if K <= 10: new.setdefault(h, set()).add(e)
                    else:
                        if e < new.get(h, INF): new[h] = e
        cur = new if K <= 10 else {h: {e} for h, e in new.items()}
        D[K] = min(min(v) for v in cur.values())
    return D

if __name__ == '__main__':
    binary, scen, S, KMAX, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    t0 = time.time(); T = table(binary, scen, S); t1 = time.time()
    D5 = least(T, 5, KMAX); D7 = least(T, 7, KMAX); t2 = time.time()
    R = {}
    for p in range(20, 2*KMAX + 1):
        q = p//2
        R[p] = q + 1 + D5[q] + (D5[q - 1] if p % 2 == 0 else min(1 + D5[q], D7[q]))
    json.dump(dict(scen=scen, S=S, KMAX=KMAX, R=R, D5=D5), open(out, 'w'))
    print(scen, 'S', S, 'KMAX', KMAX, 'table %.1fs, dp %.1fs' % (t1 - t0, t2 - t1), 'R at 100, 265, 266, 300, 500, 1000:',
          [R.get(p) for p in (100, 265, 266, 300, 500, 1000)], flush=True)
