"""Heuristic counts [H] for one stage fewer at orders 18, 19, 21, 22: surplus of second parts with R0 stages before the chain, also if it is negative. K = 8 has two more parameters (the marks of first8s.py). Rules of countn.py (openings with 15 stages) and, with I alpha, u = 3, 6, 8, 9, 10 after 11 stages.   python3 countb.py"""
import countn
first = dict(countn.FIRST); first[8] = (22, 5, 3)
def ia(e, R0):
    best = {}
    def rec(u, n, s, o):
        if n == 0:
            w, l = u[e], u[e-1]
            if w >= 1 and u[e-2] == 0 and ((w, l) not in best or best[w, l][0] < s): best[w, l] = (s, o)
            return
        for j in range(o[-1] if o else 7, e+1):
            p = u[j]-2*u[j-1]+u[j-2]
            if p < 0 or u[j] == 0: continue
            rec([max(0, x-1) if i <= j else x for i, x in enumerate(u)], n-1, s+p, o+(j,))
    rec([0]*5+[1, 3, 6]+list(range(8, 16)), R0-11, 1, ()); return best          # s = 1: the parameter D
for K, e, R0 in ((7, 8, 16), (8, 8, 16), (9, 9, 19), (10, 8, 16), (10, 9, 19), (9, 10, 23), (8, 9, 20), (8, 9, 19), (9, 9, 20)):
    F, I, mp = first[K]
    for name, f in (("15-stage openings", countn.run), ("I alpha", ia)):
        L = sorted([(s+1+mp+I-1-(w+w*(w+1)//2-l*(l+1)//2), w, l, o) for (w, l), (s, o) in f(e, R0).items() if w <= I], reverse=True)
        print("order %d with %d: K %d e %d R0 %d, %s:" % (K+e+3, F+I+R0, K, e, R0, name), "; ".join("surplus %d w %d l %d orders %s" % x for x in L[:2]) or "no sequence")
