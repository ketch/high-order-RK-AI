"""Counts [H] for second parts after the 15-stage openings of ../explicit20to22 (u_7, u_8, u_9 = 2, 5, 8, u_j = j for j >= 10), K = 10, I = 6, w <= I-1. Every free stage has at least FMIN parameters.
Surplus = unknowns (d, a, x_1..x_6, free stages, stages of order e before the chain) - equations of the chain. python3 count12.py FMIN"""
import sys
fmin = int(sys.argv[1])
def run(e, n):
    best = {}
    def rec(u, n, s, o):
        if n == 0:
            w, l = u[e], u[e-1]
            if 1 <= w <= 5 and u[e-2] == 0 and (w, l) not in best or (w, l) in best and best[w, l][0] < s: best[w, l] = (s, o)
            return
        for j in range(o[-1] if o else 8, e+1):
            p = u[j]-2*u[j-1]+u[j-2]
            if u[j] == 0 or p < (fmin if u[j-1] else 1): continue
            rec([max(0, x-1) if i <= j else x for i, x in enumerate(u)], n-1, s+p, o+(j,))
    rec([0]*7+[2, 5, 8]+list(range(10, 16)), n, 0, ()); return best
for e in (9, 10, 11, 12):
    for R0 in range(17, 37):
        L = sorted([(s+2+6-(w+w*(w+1)//2-l*(l+1)//2), w, l, o) for (w, l), (s, o) in run(e, R0-15).items()], reverse=True); L = [x for x in L if x[0] >= 0 and x[2] <= 1]
        if L: print("order %d: %d stages, e %d R0 %d:" % (13+e, 36+R0, e, R0)); [print("    surplus %d w %d l %d orders %s" % x) for x in L[:4]]
        if len([1 for x in L]) and L[0][0] > 8: break
