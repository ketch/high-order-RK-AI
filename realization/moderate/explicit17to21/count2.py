"""Heuristic count for second parts that start with the end I alpha (11 stages; u_5 = 0, u_6 = 3, u_7 = 6, u_j = j for j >= 8; parameter D, and the scale d).
A free stage of order j has u_j - 2u_{j-1} + u_{j-2} parameters (one_more/order16/NOTES.md, Section 2), and the first stage of order 7 has one more (J v0 = om).
First part: front K, F0 stages, g marks (0 included), mp free parameters (scale, marks). w = u_e before the chain; chain of I = K+2-g stages of order e+1, w <= I.
The chain has I nodes and w + w(w+1)/2 equations. Theorem E needs e <= K+1.   python3 count2.py [least number of parameters per stage]"""
import itertools, sys
FIRST = {7: (18, 4, 1), 8: (22, 5, 1), 9: (26, 5, 4), 10: (30, 6, 1), 11: (36, 6, 1)}
KNOWN = {17: 37, 18: 41, 19: 45, 20: 49, 21: 54, 22: 58, 23: 62, 24: 67, 25: 74, 26: 79}
def count(K, seq):
    F0, g, mp = FIRST[K]; e = max(seq); I = K+2-g; u = [0]*6 + [3, 6] + list(range(8, 20)); tr = []
    for k, j in enumerate(seq):
        tr.append(u[j]-2*u[j-1]+u[j-2]+(k == 0 and j == 7))
        for i in range(1, j+1): u[i] = max(0, u[i]-1)
    w = u[e]
    if w > I or any(u[:e]): return None
    return dict(p=K+e+3, stages=F0+I+11+len(seq), K=K, e=e, R0=11+len(seq), seq=seq, I=I, w=w, surplus=2+mp+sum(tr)+I-w-w*(w+1)//2, tr=tr)
if __name__ == '__main__':
    best = {}; least = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    for K in FIRST:
        for e in range(7, K+2):
            p = K+e+3
            for c in itertools.product(*[range(0, 7)]*(e-6)):
                if not c[-1]: continue
                r = count(K, sum(([7+i]*k for i, k in enumerate(c)), []))
                if r and r['stages'] < KNOWN.get(p, 0) and r['surplus'] >= -1 and min(r['tr']) >= least: best.setdefault(p, []).append(r)
    for p in sorted(best):
        print("order", p, "known", KNOWN[p])
        for r in sorted(best[p], key=lambda r: (r['stages'], -r['surplus']))[:5]: print("   stages %d surplus %d  K %d e %d R0 %d w %d chain %d orders after the opening %s parameters %s" % tuple(r[k] for k in ('stages', 'surplus', 'K', 'e', 'R0', 'w', 'I', 'seq', 'tr')))
