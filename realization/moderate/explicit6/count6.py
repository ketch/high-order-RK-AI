"""count5.py with seeds of order 9 and 11 (13 and 17 stages) added; v and the numbers of profiles of these two seeds are ASSUMED (v = 5, one profile each), so the results are only upper estimates of what is possible"""
import count5
count5.SEED[11] = (17, 5, 1, 1); count5.SEED[9] = (13, 4, 1, 1); count5.SEED[8] = (11, 4, 1, 1)
from count5 import *
print("first parts"); 
for K in (8, 9, 10, 11, 12):
    L = []
    for q, (M, v, a, b) in SEED.items():
        if q < K+1: continue
        quad = lambda H: 0 if H < 2*v else a*(a+1)//2 if H == 2*v else a*(a+1)//2+a*b if H == 2*v+1 else 999
        for (n, w, l), (s, o) in sequences(q, K, quad, 16).items():
            if w < 1 or 2*w > K-2 or 2*w > 2*K-q or l > w: continue
            L.append((M+1+n, -(s-(w*(w+1)//2-w-l*(l+1)//2)), q, w, l, short(o)))
    L.sort(); m = min(x[0] for x in L if x[1] <= 0)
    for x in [x for x in L if x[0] in (m-1, m)][:8]: print("  K %d X1 %d surplus %d q %d w %d l %d  %s" % (K, x[0], -x[1], x[2], x[3], x[4], x[5]))
print("second parts (w <= I-1: w = I is excluded by the proposition in NOTES.md, Section 3)")
for e, I in ((9, 6), (10, 6), (11, 6), (11, 7), (12, 7), (12, 8), (13, 8), (14, 8)):
    L = []
    for q, (M, v, a, b) in SEED.items():
        for (n, w, l), (s, o) in sequences(q, e, lambda H: 0, 24).items():
            if w < 1 or w > I-1 or l > w: continue
            L.append((M+1+n, -(s-(w+w*(w+1)//2-l*(l+1)//2)+2+I), q, w, l, short(o)))
    L.sort(); m = min(x[0] for x in L if x[1] <= 0)
    for x in [x for x in L if x[0] == m and x[1] <= 0][:7]: print("  e %d I %d R0 %d surplus %d q %d w %d l %d  %s" % (e, I, x[0], -x[1], x[2], x[3], x[4], x[5]))
