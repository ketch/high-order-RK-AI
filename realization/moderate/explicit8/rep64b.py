"""Continues rep64.py: at the node p (or w) the first new functional does not cut U(9) and has the part A v (v a fixed direction, A depends on y16..y19). The second one has a component outside v. This component, scaled by the value of the
functional on a fixed element of U(9) = J U(8) after the opening, decides: it would have to vanish. Printed for random y16..y19, hidden parameters and both orders of the nodes. python3 rep64b.py"""
from rep64 import *
from openings import *
mp.mp.dps = 100; R = random.Random(7)
for k, O in enumerate(json.load(open('data/openings.json'))):
    par = OP.root(O['fam'], float(O['par'])); out = {}
    for t in range(6):
        od = (('w', 'p', 'p', 'w'), ('w', 'p', 'w', 'p'))[t % 2]; sw = t >= 4
        while True:
            hid = [mpf(R.randint(100, 900))/1000 for _ in range(5)]; ys = [mpf(R.randint(-300, 1400))/1000 for _ in range(4)]
            try:
                with contextlib.redirect_stdout(io.StringIO()):
                    S, W = OP.build15(O['fam'], par, hid, od, sw, False); OP.row9(S, W)
                    for H, y in zip((8, 9, 9, 10), ys): step(S, H, y)
                break
            except (ValueError, AssertionError, ZeroDivisionError, StopIteration, IndexError): continue
        u, b = W[2], W[4]; assert len(S.U(8)) == 2 and len(S.U(9)) == 5
        for nm, y in (('p', W[5]), ('w', W[6])):
            F = newf(S, 10, y); assert len(F) == 2; F.sort(key=lambda f: cuts(S, 10, f)); assert cuts(S, 10, F[0]) < mpf(10)**-60; z1, z2 = [rest(S, 10, y, f) for f in F]; g = max((J(u), J(b), s_(J(u)), J(J(u)), J(J(b))), key=lambda f: abs(app(F[1], pad(f, 10)))/max(map(abs, f)))
            v = [a/max(z1, key=abs) for a in z1]; c = (z2[0]*v[1]-z2[1]*v[0]) if len(v) == 2 else None; out.setdefault((nm, ''.join(od), sw), []).append((mp.nstr(c/app(F[1], pad(g, 10)), 15), len(S.c), mp.nstr(v[0]/v[1], 8)))
    print("opening", k+1); [print("  ", a, b) for a, b in sorted(out.items())]
