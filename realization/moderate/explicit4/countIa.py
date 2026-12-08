"""Second parts from several starts, with relations: a stage of order H has u_H - 2u_{H-1} + u_{H-2} parameters (NOTES.md, Section 5); it must have at least one.
surplus = parameters + (chain nodes I) + 2 (d and the scale of the marks) - w - w(w+1)/2, w <= I.   Starts: seeds (q, stages with endpoint), end I alpha (11 stages).
python3 countIa.py : least R0 with surplus >= 0, for each e and start (I = 6, 7, 8 for K = 10, 11, 13)"""
def seed(q, e): return tuple(j if j > q else max(0, 2*j-1-q) for j in range(e+1))
def ialpha(e): return tuple({5: 1, 6: 3, 7: 6}.get(j, j if j > 7 else 0) for j in range(e+1))
def scan(u0, n0, e, I, show=2):
    L = {u0: (0, ())}; out = []
    for n in range(0, 60):
        for u, (f, o) in L.items():
            w = u[e]
            if 1 <= w <= I and not any(u[j] for j in range(e)) and f+I+2-w-w*(w+1)//2 >= 0: out.append((n0+n, -(f+I+2-w-w*(w+1)//2), w, ",".join(map(str, o))))
        if out: return sorted(out)[:show]
        N = {}
        for u, (f, o) in L.items():
            for H in range(2, e+1):
                if u[H] == 0 or (o and H < o[-1]): continue
                p = u[H]-2*u[H-1]+u[H-2]
                if p < 1: continue
                v = tuple(max(0, x-1) if j <= H else x for j, x in enumerate(u))
                if v not in N or N[v][0] < f+p: N[v] = (f+p, o+(H,))
        L = N
        if not L: return []
if __name__ == '__main__':
    for e in (8, 9, 10, 11, 12, 13):
        for I in (5, 6, 7, 8):
            for nm, u, n in [("q%d" % q, seed(q, e), m+1) for q, m in ((6, 7), (8, 11), (10, 15), (12, 19), (14, 25)) if e <= q+2] + [("I alpha", ialpha(e), 11)]:
                if (e, I) in ((8, 5), (8, 6), (9, 6), (10, 6), (11, 6), (11, 7), (12, 7), (12, 8), (13, 8)):
                    r = scan(u, n, e, I, 1)
                    for a in r: print("e %d I %d %-8s R0 %d surplus %d w %d orders %s" % (e, I, nm, a[0], -a[1], a[2], a[3]))
