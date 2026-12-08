"""Exact test: the same construction (construct15.py) over F_131.  The 8 numbers of the two solutions are taken from cert15/modp.log as data;
the multipliers are solved here, the 20 equations are tested, the free parameters are chosen at random."""
import random
from fractions import Fraction as Q
from numbers15 import make_field
from zero15 import equations
from construct15 import build, Rec, span
import treetest

p = 131
F = make_field(p)
root = [x for x in range(p) if x * x % p == 21]
rnd = random.Random(5)
c = lambda n, d: F(n) / F(d)


def unknowns(z):
    x = [F(v) for v in z]
    e0 = equations(x + [F(0)] * 12, c)
    cols = []
    for j in range(12):
        e = equations(x + [F(int(i == j)) for i in range(12)], c)
        cols.append([a - b for a, b in zip(e[3:], e0[3:])])
    y = span(cols, [-a for a in e0[3:]], 17, Rec(), F, "multipliers")
    return x + y


def main():
    done = 0
    for sol in ([91, 78, 120, 27, 4, 53, 18, 110], [91, 22, 120, 27, 4, 53, 18, 54]):
        x = unknowns(sol)
        print("solution", sol, "residuals of the 20 equations:", [e.v for e in equations(x, c)])
        why = {}
        for trial in range(4000):
            par = dict(roles=rnd.sample(range(3), 3), s1=rnd.randrange(p), nu=[rnd.randrange(p) for _ in range(4)], X1=rnd.randrange(p),
                       sigma1=rnd.randrange(p), seed=None)
            u, v = rnd.randrange(2, p), rnd.randrange(2, p)
            par["seed"] = (Q(u), Q(v))
            try:
                rows, b, rec, _ = build(F, F(rnd.choice(root)), x, par)
            except (ArithmeticError, ValueError) as e:
                k = str(e).split(":")[0] if "should" not in str(e) else str(e)
                why[k] = why.get(k, 0) + 1
                continue
            A = [[r[j].v if j in r else 0 for j in range(30)] for r in rows]
            bb = [b[j].v if j in b else 0 for j in range(30)]
            res = treetest.modp(A, bb, 15, p)
            print(f"  trial {trial}: {len(rows)} stages, trees {sum(r[0] for r in res.values())}, failing modulo {p}: {sum(r[1] for r in res.values())}")
            A[24][8] += 1; A[24][0] -= 1
            res = treetest.modp(A, bb, 8, p)
            print("   control (one entry changed), failing by order:", [r[1] for r in res.values()])
            done += 1
            break
        print("  rejected parameter choices:", why)
    assert done


if __name__ == "__main__":
    main()
