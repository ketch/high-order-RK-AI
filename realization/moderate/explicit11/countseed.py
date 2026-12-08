"""Counts [H] for second parts that begin with a SEED of order q (M(q) stages and the endpoint; u_j = 2j-1-q for q/2 < j <= q, u_j = j for j > q) and may contain triples (T at a free level, t at the top level).
Stage of order H: p = u_H - 2u_(H-1) + u_(H-2) parameters. At the beginning of a level p = 0 is allowed with u_(H-2) = 1 (triple). Before the last stage g of order H-1 of the triple: dim F = 2, dim S = u_(H-1)+1, dim Z = u_H, A = Z-S, R = S-2.
A contains f'(0) and f'(1) (if H-1 <= q), and <f'(0), f'(1)> is invariant under multiplication by s, so a functional n outside of it is needed: {n in A: zn in A on R} has dimension 2A-R (A <= R) and must be > 2.
Surplus and visible surplus as in count13.py of ../explicit8. python3 countseed.py"""
M = {8: 11, 9: 13, 10: 15, 11: 17, 12: 19, 13: 22, 14: 25, 15: 28, 16: 31}
def start(q, e): return [0 if 2*j <= q else 2*j-1-q if j <= q else j for j in range(e+3)]
def run(q, e, R0, I):
    out = []
    def rec(u, n, s, o, ps, tr):
        if n == 0:
            w, l = u[e], u[e-1]
            if 1 <= w <= I-1 and u[e-2] == 0 and l == 0: S = s+2+I-(w+w*(w+1)//2); out.append((S, S-tr-1, w, tr, o, ps))
            return
        if max(u[e-1]-1, 0) > n: return
        j0 = min(j for j in range(e+1) if u[j] > 0) if not o else 0
        for j in range(o[-1] if o else j0+1, min(e, o[-1]+1 if o else j0+1)+1):
            p = u[j]-2*u[j-1]+u[j-2]; new = bool(o) and j > o[-1]
            if u[j] == 0 or p < 0: continue
            t = new and u[j-2] == 1
            if p == 0 and not t: 
                if not (not new and o and ps[-1] == 0 and len(o) > 1 and o.count(j) == 1): continue
            if new and u[j-2] > 0:
                if not t: continue
                A, R = u[j]-u[j-1]-1, u[j-1]-1
                if A <= R and 2*A-R <= 2: continue
            rec([max(0, x-1) if i <= j else x for i, x in enumerate(u)], n-1, s+p, o+(j,), ps+(p,), tr+t)
    rec(start(q, e), R0-M[q]-1, 0, (), (), 0); return sorted(set(out), reverse=True)
if __name__ == '__main__':
    for e, I in ((10, 6), (11, 6), (11, 7), (12, 7), (12, 8), (13, 7), (13, 8), (14, 8), (15, 8)):
        n = 0
        for R0 in range(20, 60):
            L = [(x, q) for q in M if R0 > M[q]+3 for x in run(q, e, R0, I) if x[1] >= 0]
            for x, q in sorted(L, reverse=True)[:5]: print("e %d I %d R0 %d q %d: surplus %d visible %d w %d triples %d" % ((e, I, R0, q)+x[:4]), ' '.join('%d^%d' % (j, x[4].count(j)) for j in sorted(set(x[4]))), x[5])
            n += bool(L)
            if n == 2: break
