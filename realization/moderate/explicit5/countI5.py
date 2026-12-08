"""Counts [H] as in count5.py for second parts that start with the end I alpha (../explicit17to21/NOTES.md: 11 stages, u_5 = 1, u_6 = 3, u_7 = 6, u_j = j for j >= 8, one parameter D)."""
import count5 as c
c.start = lambda q, k: tuple([0, 0, 0, 0, 0, 1, 3, 6]+list(range(8, k+1)))
for e, I in ((8, 5), (9, 5), (9, 6), (10, 6), (10, 7), (11, 6), (11, 8), (12, 7), (12, 8), (13, 8)):
    L = []
    for (n, w, l), (s, o) in c.sequences(0, e, lambda H: 0, 27).items():
        if w < 1 or w > I or l > w: continue
        t = s+1-(w+w*(w+1)//2-l*(l+1)//2)+2+I
        if t >= 0: L.append((11+n, -t, w, l, c.short(o)))
    L.sort(); print("e %d I %d:" % (e, I), "; ".join("R0 %d w %d l %d surplus %d  %s" % (x[0], x[2], x[3], -x[1], x[4]) for x in L[:3]))
