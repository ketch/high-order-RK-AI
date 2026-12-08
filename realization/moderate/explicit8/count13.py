"""Counts [H] for second parts after the 15-stage openings (u_7, u_8, u_9 = 2, 5, 8, u_j = j for j >= 10): stage sequences with given e, R0, I.
Surplus = parameters of the stages before the chain + 2 (d, a) + I - (w + w(w+1)/2 - l(l+1)/2), as in count12.py of ../explicit6.
Visible surplus: without x_1 and without the hidden node of each triple. A triple is a change of level with u_(H-2) = 2 before the last stage of order H-1.
When level H begins, f = u_(H-2) and p = u_H - 2u_(H-1) + u_(H-2) parameters. Allowed: p >= 1; p = 0 with f <= 1 (triple), or with f = 2 and H >= 12, H < e (three special nodes; lev12.py). p = 0 is excluded for f = 2, H = 10 (rep64b.py) and f >= 3. python3 count13.py"""
def run(e, R0, I):
    out = []
    def rec(u, n, s, o, ps, tr):
        if n == 0:
            w, l = u[e], u[e-1]
            if 1 <= w <= I-1 and u[e-2] == 0 and l <= 1: S = s+2+I-(w+w*(w+1)//2-l*(l+1)//2); out.append((S, S-tr-1, w, l, o, ps))
            return
        if max(u[e-1]-1, 0) > n: return
        for j in range(o[-1] if o else 8, min(e, o[-1]+1 if o else 8)+1):
            p = u[j]-2*u[j-1]+u[j-2]; new = bool(o) and j > o[-1]
            if u[j] == 0 or p < 0 or new and p == 0 and (u[j-2] > 2 or u[j-2] == 2 and not 12 <= j < e): continue
            rec([max(0, x-1) if i <= j else x for i, x in enumerate(u)], n-1, s+p, o+(j,), ps+(p,), tr+(new and u[j-2] == 1))
    rec([0]*7+[2, 5, 8]+list(range(10, e+3)), R0-15, 0, (), (), 0); return sorted(out, reverse=True)
X1 = {10: 26, 11: 31, 12: 37, 13: 42, 14: 48}; II = {10: 6, 11: 7, 12: 7, 13: 8, 14: 8}; KNOWN = dict(zip(range(23, 33), (61, 65, 71, 76, 83, 89, 96, 102, 109, 116)))
if __name__ == '__main__':
    for e, R0, I in ((11, 29, 6), (12, 34, 7), (13, 40, 8), (13, 39, 7), (13, 39, 8), (14, 46, 8), (14, 45, 8), (15, 53, 8), (15, 52, 8), (15, 51, 8)):
        for x in run(e, R0, I)[:3]: print("e %d R0 %d I %d: surplus %d visible %d w %d l %d" % ((e, R0, I)+x[:4]), ' '.join('%d^%d' % (j, x[4].count(j)) for j in sorted(set(x[4]))), x[5])
    for p in range(23, 33):
        for K in range(10, 15):
            e = p-3-K
            if not 10 <= e <= K+1: continue
            for n in range(KNOWN[p]-1, KNOWN[p]-6, -1):
                for S, V, w, l, o, ps in run(e, n-X1[K]-K, II[K])[:2]:
                    print("order %d with %d: K %d e %d R0 %d surplus %d visible %d w %d l %d orders %s" % (p, n, K, e, n-X1[K]-K, S, V, w, l, ' '.join('%d^%d' % (j, o.count(j)) for j in sorted(set(o)))))
