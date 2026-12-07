"""Joined methods of the table. Usage: python3 table.py p1 p2 ...   Pairs (e,e') are those of check_table.log.
Closure test with A and b only; order p and failure at p+1; for p <= 12 also every word separately."""
import sys, random, time, re
from core import *
from systems import SEQ
pairs = {}
for l in open(os.path.join(HERE, "..", "..", "quadratic", "construct", "check_table.log")):
    m = re.match(r"order (\d+): (\d+) stages = \d+\+\d+ \(e=(\d+), e'=(\d+)\)", l); pairs[int(m[1])] = (int(m[2]), int(m[3]), int(m[4]))
def words(A, b, L):
    """number of violated conditions for each word length 0..L, every word separately"""
    c = A.sum(1) % P; X = np.ones((1, len(A)), np.int64); q = np.ones(1, np.int64); out = []
    for j in range(L + 1):
        out.append(int(((mm(X, b[:, None])[:, 0] - q * IV[j + 1]) % P != 0).sum()))
        X, q = np.vstack([mm(X, A.T), X * c % P]), np.concatenate([q * IV[j + 1] % P, q])
    return out
def make(p, seed=5):
    n, e, e2 = pairs[p]; rnd = random.Random(seed * 1000 + p); best = None
    for k1 in (f"{e}", f"{e}b"):
        for k2 in (f"{e2}", f"{e2}b"):
            if SEQ[k1][0] + SEQ[k2][0] != n: continue
            S1 = build_seq(SEQ[k1], e, rnd).full(); S2 = build_seq(SEQ[k2], e2, rnd).full()
            try: return (k1, k2) + join_repaired(S1, e, S2, e2, rnd)
            except AssertionError as ex: 
                if "need a coincidence" not in str(ex): raise
                best = ex
    raise best or ValueError("no pair with this count")
if __name__ == "__main__":
    for p in [int(x) for x in sys.argv[1:]]:
        t = time.time(); k1, k2, A, b, info = make(p); n = len(A); assert n == pairs[p][0]
        o = order(A, b, p + 1); w = f"; violated words by length: {words(A, b, p)}" if p <= 12 else ""
        print(f"p={p}: {n} stages (systems {k1},{k2}; {info}), order {o}, fails at {p+1}: {o == p}{w} [{time.time()-t:.1f}s]", flush=True); assert o == p
